"""Campaña E-11 (T-06): error de interpolación B-spline sobre speckle sintético trasladado.

Método (``docs/plan_etapa2.md``, T-06; ``docs/validacion_etapa2.md`` §2):

- Referencia ``R`` y trasladada ``D_s`` renderizadas **sin ruido ni cuantización** (irradiancia ``float64``,
  fracción del pozo lleno), así que solo se mide la interpolación. En traslación pura ``D_s(x) = R(x − s)``:
  se compara ``D_s[r, c]`` con el spline de ``R`` evaluado en ``(c − s, r)`` (o ``(c, r − s)``).
- Métrica: RMS de ``f − D_s`` a ≥ ``interior`` px del borde, dividido por el rango de ``R``; también el máximo.
- Control del generador (A-8): un patrón por diámetro con ``supersample`` 15 frente a 5.
- Efecto del borde (D-039): con s = 0,5 px, **exceso de error por el borde en espejo** a una distancia k del
  borde: diferencia entre el spline de ``R`` y el de una imagen ``margen`` px más ancha (o alta) del mismo patrón,
  en la que esas posiciones son interiores. No tiene ruido estadístico; se compara con el RMS del interior.

Uso: ``python validacion/error_interpolacion.py [--size 256] [--patrones 5] [--semilla 2026] [--out salida/t06]``
(``--rapido`` para una prueba corta). Escribe ``resultados.json`` y, si hay matplotlib, ``error_vs_s.png`` y
``borde.png``.
"""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import richelieu_dic
from richelieu_dic import core
from richelieu_dic.dic2d import bspline_prefilter_ref, bspline_value_ref
from richelieu_dic.synthetic import Camera, Translation, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

DIAMETROS = (3.0, 4.0, 5.0)
GRADOS = (3, 5)
EJES = ("x", "y")
INTERIOR = 20  # px: soporte quíntico (3) + traslación (1) con holgura
S_BORDE = 0.5  # traslación del perfil de borde (la de mayor error)
K_BORDE = 40  # distancia máxima del perfil de borde, px
MARGEN = 64  # px añadidos a la imagen ampliada del perfil de borde
SS_CONTROL = 15  # supersample del control del generador
RAIZ = Path(__file__).resolve().parents[1]


# --- Piezas reutilizables (también las usan los tests) -----------------------------------------


class Interpolador:
    """B-spline de una imagen: núcleo C++ si está compilado (o si ``usar_core``), si no la referencia NumPy."""

    def __init__(self, imagen: np.ndarray, grado: int, usar_core: bool | None = None):
        self.grado = grado
        self.usar_core = core.HAVE_CORE if usar_core is None else usar_core
        if self.usar_core:
            self._b = core._core.BSplineImage(imagen, grado)
        else:
            self._c = bspline_prefilter_ref(imagen, grado)

    def valor(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        if self.usar_core:
            return self._b.value(*np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float)))
        return bspline_value_ref(self._c, x, y, self.grado)


def traslacion(s: float, eje: str) -> Translation:
    if eje == "x":
        return Translation(s, 0.0)
    if eje == "y":
        return Translation(0.0, s)
    raise ValueError(f"eje desconocido: {eje!r}")


def mapa_error(interp: Interpolador, trasladada: np.ndarray, s: float, eje: str) -> np.ndarray:
    """``f − D_s`` en cada píxel; NaN donde la posición de consulta sale del dominio del spline."""
    h, w = trasladada.shape
    yy, xx = np.mgrid[0:h, 0:w].astype(np.float64)
    if eje == "x":
        f = interp.valor(xx - s, yy)
    else:
        f = interp.valor(xx, yy - s)
    return f - trasladada


def rms_interior(err: np.ndarray, rango: float, interior: int = INTERIOR) -> tuple[float, float]:
    """(RMS, máximo) del error a ≥ ``interior`` px del borde, relativos a ``rango``."""
    e = err[interior:-interior, interior:-interior]
    return float(np.sqrt(np.mean(e * e)) / rango), float(np.max(np.abs(e)) / rango)


def perfil_exceso(
    interp: Interpolador,
    interp_ampliada: Interpolador,
    shape: tuple[int, int],
    s: float,
    eje: str,
    k_max: int = K_BORDE,
    interior: int = INTERIOR,
) -> np.ndarray:
    """Exceso de error por el borde en espejo, por distancia k = 0…k_max al borde final del eje.

    ``interp`` es el spline de la imagen ``shape``; ``interp_ampliada``, el de la misma escena con más columnas
    (eje x) o filas (eje y) a continuación, así que las posiciones junto al borde final de ``shape`` son allí
    interiores. Se evalúan ambos en las posiciones de consulta de la traslación ``s`` y se devuelve
    ``(Σ (f − f_ampliada)², n)`` por k, sin las filas (o columnas) a menos de ``interior`` px de los otros bordes.
    Por simetría del espejo, el borde inicial se comporta igual (allí no hay imagen ampliada con la que comparar).
    """
    h, w = shape
    n_eje = w if eje == "x" else h
    out = np.zeros((k_max + 1, 2))
    otro = np.arange(interior, (h if eje == "x" else w) - interior, dtype=np.float64)
    for k in range(k_max + 1):
        c = float(n_eje - 1 - k)
        if eje == "x":
            x, y = np.full_like(otro, c - s), otro
        else:
            x, y = otro, np.full_like(otro, c - s)
        e = interp.valor(x, y) - interp_ampliada.valor(x, y)
        ok = np.isfinite(e)
        out[k] = (float(np.sum(e[ok] ** 2)), int(np.count_nonzero(ok)))
    return out


def patron(shape: tuple[int, int], diametro: float, seq: np.random.SeedSequence):
    """Patrón de speckle con el margen por defecto más ``MARGEN`` (para la imagen ampliada del borde).

    La densidad de motas no depende del margen; solo cambia el número total de motas sorteadas.
    """
    margen = 0.25 * max(shape) + 10.0 + MARGEN
    return generate_speckle(shape, diameter=diametro, margin=margen, rng=np.random.default_rng(seq))


def semillas(semilla: int, n_diam: int, patrones: int) -> list[list[np.random.SeedSequence]]:
    return [ss.spawn(patrones) for ss in np.random.SeedSequence(semilla).spawn(n_diam)]


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


# --- Campaña -----------------------------------------------------------------------------------


def campana(
    size: int = 256,
    patrones: int = 5,
    semilla: int = 2026,
    s_valores: np.ndarray | None = None,
    control: bool = True,
    k_max: int = K_BORDE,
    interior: int = INTERIOR,
    diametros: tuple[float, ...] = DIAMETROS,
    usar_core: bool | None = None,
    progreso: bool = False,
) -> dict:
    """Ejecuta la campaña y devuelve un diccionario serializable en JSON con todas las cifras."""
    if s_valores is None:
        s_valores = np.round(np.arange(0.0, 1.0001, 0.05), 2)
    s_valores = np.asarray(s_valores, dtype=np.float64)
    if not np.any(np.isclose(s_valores, S_BORDE)):
        raise ValueError(f"s_valores debe incluir {S_BORDE} (perfil de borde)")
    shape = (size, size)
    cam = Camera()
    seq = semillas(semilla, len(diametros), patrones)
    t0 = time.perf_counter()

    res: dict = {
        "parametros": {
            "size": size,
            "patrones": patrones,
            "semilla": semilla,
            "s": s_valores.tolist(),
            "diametros": list(diametros),
            "grados": list(GRADOS),
            "ejes": list(EJES),
            "interior_px": interior,
            "s_borde": S_BORDE,
            "k_max": k_max,
            "margen_imagen_ampliada": MARGEN,
            "camera": cam.to_dict(),
            "ss_control": SS_CONTROL if control else None,
            "semillas": "SeedSequence(semilla).spawn(n_diametros)[i].spawn(patrones)[j] → generate_speckle(rng=…)",
        },
        "entorno": {
            "richelieu_dic": richelieu_dic.__version__,
            "nucleo_cpp": bool(core.HAVE_CORE if usar_core is None else usar_core),
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "procesador": platform.processor(),
        },
        "diametros": {},
    }

    for i, d in enumerate(diametros):
        rms = np.zeros((len(GRADOS), len(EJES), patrones, s_valores.size))
        mx = np.zeros_like(rms)
        borde = np.zeros((len(GRADOS), k_max + 1, 2))
        interior_borde = np.zeros((len(GRADOS), 2))  # Σ e², n del interior con s = S_BORDE
        rangos = []
        for j in range(patrones):
            pat = patron(shape, d, seq[i][j])
            R = render_irradiance(pat, None, shape, cam)
            rango = float(np.ptp(R))
            rangos.append(rango)
            interps = [Interpolador(R, g, usar_core) for g in GRADOS]
            for a, eje in enumerate(EJES):
                forma_amp = (size, size + MARGEN) if eje == "x" else (size + MARGEN, size)
                R_amp = render_irradiance(pat, None, forma_amp, cam)
                interps_amp = [Interpolador(R_amp, g, usar_core) for g in GRADOS]
                for b, s in enumerate(s_valores):
                    D = render_irradiance(pat, traslacion(float(s), eje), shape, cam)
                    for g, interp in enumerate(interps):
                        err = mapa_error(interp, D, float(s), eje)
                        rms[g, a, j, b], mx[g, a, j, b] = rms_interior(err, rango, interior)
                        if np.isclose(s, S_BORDE):
                            exc = perfil_exceso(interp, interps_amp[g], shape, float(s), eje, k_max, interior)
                            borde[g] += exc / np.array([rango**2, 1.0])
                            e_in = err[interior:-interior, interior:-interior] / rango
                            interior_borde[g] += (float(np.sum(e_in**2)), e_in.size)
            if progreso:
                print(f"  d = {d:g} px, patrón {j + 1}/{patrones}: {time.perf_counter() - t0:.0f} s", flush=True)

        entrada: dict = {"rango_medio": float(np.mean(rangos)), "grados": {}}
        for g, grado in enumerate(GRADOS):
            r = rms[g]  # (ejes, patrones, s)
            rms_cuad = np.sqrt(np.mean(r**2, axis=(0, 1)))  # media cuadrática entre ejes y patrones
            disp = np.std(np.sqrt(np.mean(r**2, axis=0)), axis=0, ddof=1) if patrones > 1 else np.zeros_like(rms_cuad)
            rms_k = np.sqrt(borde[g, :, 0] / np.maximum(borde[g, :, 1], 1))
            rms_k[borde[g, :, 1] == 0] = np.nan
            rms_in = float(np.sqrt(interior_borde[g, 0] / interior_borde[g, 1]))
            razon = rms_k / rms_in
            entrada["grados"][str(grado)] = {
                "rms": rms_cuad.tolist(),
                "rms_dispersion_entre_patrones": disp.tolist(),
                "rms_x": np.sqrt(np.mean(r[0] ** 2, axis=0)).tolist(),
                "rms_y": np.sqrt(np.mean(r[1] ** 2, axis=0)).tolist(),
                "max": np.max(mx[g], axis=(0, 1)).tolist(),
                "borde": {
                    "k": list(range(k_max + 1)),
                    "exceso_rms": [None if not np.isfinite(v) else float(v) for v in rms_k],
                    "rms_interior": rms_in,
                    "razon": [None if not np.isfinite(v) else float(v) for v in razon],
                    "k_razon_0_1": _distancia_umbral(razon, 0.1),
                    "k_razon_0_01": _distancia_umbral(razon, 0.01),
                },
            }
        if control:
            entrada["control_generador"] = _control(diametros, i, d, seq, shape, s_valores, interior, usar_core)
        res["diametros"][f"{d:g}"] = entrada
    res["tiempo_s"] = time.perf_counter() - t0
    return res


def _distancia_umbral(razon: np.ndarray, umbral: float) -> int | None:
    """Menor k tal que la razón es ≤ umbral para todo k' ≥ k (None si no se alcanza)."""
    ok = np.isfinite(razon) & (razon <= umbral)
    for k in range(razon.size):
        if np.all(ok[k:] | ~np.isfinite(razon[k:])) and np.any(ok[k:]):
            return k
    return None


def _control(diametros, i, d, seq, shape, s_valores, interior, usar_core) -> dict:
    """Patrón 0 del diámetro, traslación en x: curvas RMS con supersample 15 frente a 5."""
    pat = patron(shape, d, seq[i][0])
    cams = {5: Camera(), SS_CONTROL: Camera(supersample=SS_CONTROL)}
    R = {k: render_irradiance(pat, None, shape, c) for k, c in cams.items()}
    rango = float(np.ptp(R[5]))
    sl = np.s_[interior:-interior, interior:-interior]
    out = {
        "dif_referencia_max": float(np.max(np.abs(R[SS_CONTROL] - R[5])[sl]) / rango),
        "rms": {str(k): {str(g): [] for g in GRADOS} for k in cams},
        "dif_trasladada_rms": [],
    }
    interps = {k: [Interpolador(R[k], g, usar_core) for g in GRADOS] for k in cams}
    for s in s_valores:
        D = {k: render_irradiance(pat, traslacion(float(s), "x"), shape, c) for k, c in cams.items()}
        e = (D[SS_CONTROL] - D[5])[sl]
        out["dif_trasladada_rms"].append(float(np.sqrt(np.mean(e * e)) / rango))
        for k in cams:
            for g, interp in zip(GRADOS, interps[k]):
                out["rms"][str(k)][str(g)].append(rms_interior(mapa_error(interp, D[k], float(s), "x"), rango, interior)[0])
    return out


# --- Informe -----------------------------------------------------------------------------------


def tabla_markdown(res: dict, s_tabla=(0.1, 0.25, 0.5)) -> str:
    s = np.asarray(res["parametros"]["s"])
    s_tabla = [v for v in s_tabla if np.any(np.isclose(s, v))] or [S_BORDE]
    idx = [int(np.argmin(np.abs(s - v))) for v in s_tabla]
    bits = 4095
    cab = "| Mota [px] | Grado | " + " | ".join(f"s = {v:g} px" for v in s_tabla)
    cab += " | Máximo en s | RMS con s = 0,5 en DN (12 bit) | Borde: k con exceso ≤ 10 % / ≤ 1 % del interior [px] |"
    filas = [cab, "|" + " --- |" * (len(s_tabla) + 5)]
    for d, e in res["diametros"].items():
        for g, v in e["grados"].items():
            r = np.asarray(v["rms"])
            dn = r[idx[-1]] * e["rango_medio"] * bits
            b = v["borde"]
            celdas = " | ".join(f"{r[k]:.2e}" for k in idx)
            filas.append(
                f"| {d} | {g} | {celdas} | {np.max(r):.2e} | {dn:.2f} | {b['k_razon_0_1']} / {b['k_razon_0_01']} |"
            )
    return "\n".join(filas)


def figuras(res: dict, out: Path) -> list[Path]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    s = np.asarray(res["parametros"]["s"])
    estilos = {"3": "-", "5": "--"}
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for d, e in res["diametros"].items():
        for g, v in e["grados"].items():
            r = np.asarray(v["rms"], dtype=float)
            sub = (s > 0) & (s < 1)  # s = 0 y 1 dan ≈ 1e-16: se citan en el título
            ax.semilogy(s[sub], r[sub], estilos[g], marker="o", ms=3, label=f"mota {d} px, grado {g}")
    ax.set_xlabel("traslación s [px]")
    ax.set_ylabel("RMS del error / rango")
    ax.set_title("E-11: error de interpolación B-spline (interior, sin ruido; s = 0 y 1: ≈ 1e-16)", fontsize=10)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    f1 = out / "error_vs_s.png"
    fig.tight_layout()
    fig.savefig(f1, dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    for d, e in res["diametros"].items():
        for g, v in e["grados"].items():
            b = v["borde"]
            razon = np.array([np.nan if x is None else x for x in b["razon"]])
            ax.semilogy(b["k"], razon, estilos[g], marker=".", label=f"mota {d} px, grado {g}")
    ax.axhline(0.1, color="k", lw=0.8, ls=":")
    ax.axhline(0.01, color="k", lw=0.8, ls=":")
    ax.set_xlabel("distancia al borde k [px]")
    ax.set_ylabel("exceso RMS por el borde / RMS del interior")
    ax.set_title(f"E-11: efecto del borde en espejo (s = {S_BORDE} px)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    f2 = out / "borde.png"
    fig.tight_layout()
    fig.savefig(f2, dpi=130)
    plt.close(fig)
    return [f1, f2]


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=256)
    ap.add_argument("--patrones", type=int, default=5)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "t06")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 128 px, 2 patrones, 5 valores de s")
    ap.add_argument("--sin-control", action="store_true", help="sin el control del generador (supersample 15)")
    args = ap.parse_args()

    kw = {"size": args.size, "patrones": args.patrones, "semilla": args.semilla, "control": not args.sin_control}
    if args.rapido:
        kw.update(size=128, patrones=2, s_valores=np.array([0.0, 0.25, 0.5, 0.75, 1.0]), control=False)
    res = campana(progreso=True, **kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla_markdown(res))
    for d, e in res["diametros"].items():
        c = e.get("control_generador")
        if c:
            s = np.asarray(res["parametros"]["s"])
            k = int(np.argmin(np.abs(s - 0.5)))
            r5 = {g: c["rms"]["5"][g][k] for g in ("3", "5")}
            r15 = {g: c["rms"][str(SS_CONTROL)][g][k] for g in ("3", "5")}
            print(
                f"control mota {d} px (s = 0,5): RMS cúbica {r5['3']:.3e} (ss 5) / {r15['3']:.3e} (ss 15); "
                f"quíntica {r5['5']:.3e} / {r15['5']:.3e}; |D15 − D5| RMS máx. en s "
                f"{max(c['dif_trasladada_rms']):.2e}"
            )
    for f in figuras(res, args.out):
        print("figura:", f)
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
