"""Campaña E-10 (T-10): criterio de parada y radio de convergencia del IC-GN.

1. **Estudio de ``tol``.** Pares sintéticos con ruido (speckle de 4 px, cámara por defecto), dos estados
   (traslación subpíxel + afín ≈ 1e-3; traslación + sinusoide suave) y rejilla de POI con paso 8 px. Inicio en la
   verdad redondeada al px (como una estimación entera). Para cada subset, orden y B-spline se compara cada ``tol``
   con ``tol = 1e-8``: efecto sobre σ y sobre el sesgo de ``u`` y ``v``, diferencia por POI (``u``, ``v`` y
   derivadas) e iteraciones.
2. **Radio de convergencia**, con el ``tol`` elegido. Error inicial en traslación (0 a 8 px, dirección al azar por
   POI, estado afín) y en rotación (0 a 10°, imagen girada alrededor del centro, inicio con ``(u, v)`` exactos y
   derivadas nulas; solo POI a ≤ ``size/2 − margen`` del centro, para que el subset girado siga dentro). Un POI
   converge a la verdad si ``status = 0`` y el error de ``(u, v)`` es ≤ 0,1 px; ``status = 0`` más lejos es una
   convergencia falsa.
3. **Reglas de T-10** (criterios fijados antes de ejecutar): ``tol`` = el mayor con efecto ≤ 0,001 px sobre σ y
   sesgo en todas las condiciones; ``max_iter`` = el menor múltiplo de 5 ≥ 2 × percentil 99,9 de iteraciones;
   radio = mayor error inicial con ≥ 99 % de POI convergidos a la verdad.

Necesita la extensión compilada (``_core.icgn_batch``, T-09). Uso::

    python validacion/convergencia.py              # campaña completa (≈ 15–30 min)
    python validacion/convergencia.py --rapido     # prueba corta

Resultados en ``salida/t10/`` (fuera de git): ``resultados.json``, tablas en la consola y figuras si hay
matplotlib.
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from richelieu_dic import core
from richelieu_dic.synthetic import Affine, Camera, Sinusoidal, Translation, generate_speckle, render_image
from richelieu_dic.synthetic.render import ground_truth

RAIZ = Path(__file__).resolve().parents[1]
DIAMETRO = 4.0  # px, configuración de referencia (C-4)
PASO = 8  # px
MARGEN = 64  # px de la rejilla al borde: subset 31 + margen D-041 + error inicial de 8 px, con holgura
TOLS = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
TOL_REF = 1e-8
MAX_ITER_ESTUDIO = 100
SUBSETS = (15, 21, 25, 31)
ORDENES = (1, 2)
GRADOS = (3, 5)
GRADO_RADIO = 3  # interpolante provisional por defecto (lo decide T-19)
ERRORES_T = tuple(float(e) for e in np.arange(0.0, 8.01, 0.5))  # px
ANGULOS = tuple(float(a) for a in range(11))  # grados sexagesimales en las tablas; radianes al calcular
UMBRAL_EFECTO = 1e-3  # px (criterio de T-10)
UMBRAL_GRAD = 1e-5  # aviso: RMS del cambio de las derivadas (5 % de R-E1)
UMBRAL_VERDAD = 0.1  # px: convergido a la verdad
UMBRAL_RADIO = 99.0  # %


# --- Escena ------------------------------------------------------------------------------------


def estados(centro: tuple[float, float]) -> dict:
    """Los dos estados del estudio de ``tol``; el afín sirve también para el radio en traslación."""
    afin = Translation(0.3, -0.6) + Affine.from_strain(exx=1e-3, eyy=-5e-4, exy=3e-4, center=centro)
    sinus = Translation(0.45, 0.2) + Sinusoidal(amplitude=0.5, wavelength=200.0, component="x", along="y")
    return {"afin": afin, "sinusoide": sinus}


def semillas(semilla: int, patrones: int) -> list[np.random.SeedSequence]:
    return np.random.SeedSequence(semilla).spawn(patrones)


def imagen(pattern, deformation, shape, cam, seq: np.random.SeedSequence) -> np.ndarray:
    """Imagen digital con ruido (``render_image``) en ``float64``."""
    return render_image(pattern, deformation, shape, cam, rng=np.random.default_rng(seq)).astype(np.float64)


def rejilla(shape: tuple[int, int], paso: int = PASO, margen: int = MARGEN) -> tuple[np.ndarray, np.ndarray]:
    h, w = shape
    gx = np.arange(margen, w - margen, paso, dtype=np.float64)
    gy = np.arange(margen, h - margen, paso, dtype=np.float64)
    X, Y = np.meshgrid(gx, gy)
    return X.ravel(), Y.ravel()


def verdad(deformation, X, Y) -> np.ndarray:
    """``p`` de primer orden verdadero en los POI: ``(u, v, ux, uy, vx, vy)`` (D-032)."""
    gt = ground_truth(deformation, X, Y)
    g = gt.grad
    return np.column_stack([gt.u, gt.v, g[:, 0, 0], g[:, 0, 1], g[:, 1, 0], g[:, 1, 1]])


def correlar(fa, fb, X, Y, p0, subset, order, tol, max_iter=MAX_ITER_ESTUDIO):
    """``_core.icgn_batch`` con ``p0`` completado con ceros hasta el orden."""
    n = 6 * order
    q = np.zeros((X.size, n))
    m = min(n, p0.shape[1])
    q[:, :m] = p0[:, :m]
    p, znssd, it, st, _ = core._core.icgn_batch(fa, fb, X, Y, q, subset, order, tol, max_iter)
    return p, znssd, it.astype(np.int64), st.astype(np.int64)


def convergido(p: np.ndarray, status: np.ndarray, truth: np.ndarray, umbral: float = UMBRAL_VERDAD):
    """Máscaras (convergido a la verdad, convergencia falsa)."""
    with np.errstate(invalid="ignore"):
        cerca = np.hypot(p[:, 0] - truth[:, 0], p[:, 1] - truth[:, 1]) <= umbral
    ok = status == 0
    return ok & cerca, ok & ~cerca


# --- Reglas de T-10 ----------------------------------------------------------------------------


def elegir_tol(efectos: dict[float, float], umbral: float = UMBRAL_EFECTO) -> float | None:
    """El mayor ``tol`` cuyo efecto máximo (sobre todas las condiciones) es ≤ ``umbral``; ``None`` si ninguno."""
    validos = [t for t, e in efectos.items() if e <= umbral]
    return max(validos) if validos else None


def elegir_max_iter(p999: float) -> int:
    """El menor múltiplo de 5 que sea ≥ 2 × ``p999`` (y al menos 5)."""
    return max(5, 5 * math.ceil(2.0 * p999 / 5.0))


def radio_de(errores, porcentajes, umbral: float = UMBRAL_RADIO) -> float | None:
    """Último error inicial antes del primero con menos de ``umbral`` % convergido (errores crecientes).

    ``None`` si ya el primero no llega. Si nunca baja, el último error probado (es una cota inferior).
    """
    radio = None
    for e, pct in zip(errores, porcentajes, strict=True):
        if pct < umbral:
            break
        radio = float(e)
    return radio


def percentiles(it: np.ndarray) -> dict:
    if it.size == 0:
        return {"n": 0, "p50": None, "p99": None, "p999": None, "max": None}
    return {
        "n": int(it.size),
        "p50": float(np.percentile(it, 50)),
        "p99": float(np.percentile(it, 99)),
        "p999": float(np.percentile(it, 99.9)),
        "max": int(it.max()),
    }


# --- Estudios ----------------------------------------------------------------------------------


def estudio_tol(fa, fb, X, Y, truth, subset, order, tols=TOLS) -> tuple[dict, dict]:
    """Efecto de cada ``tol`` frente a ``TOL_REF``. Devuelve (resultado, iteraciones por ``tol``)."""
    p0 = np.zeros((X.size, 6))
    p0[:, :2] = np.round(truth[:, :2])
    pr, _, itr, sr = correlar(fa, fb, X, Y, p0, subset, order, TOL_REF)
    out = {"n": int(X.size), "ref_convergidos": int(np.count_nonzero(sr == 0)), "ref_it_max": int(itr.max())}
    out["tols"], its = {}, {}
    for tol in tols:
        p, _, it, st = correlar(fa, fb, X, Y, p0, subset, order, tol)
        ok = (st == 0) & (sr == 0)
        e, er, d = p[ok, :2] - truth[ok, :2], pr[ok, :2] - truth[ok, :2], p[ok] - pr[ok]
        out["tols"][f"{tol:g}"] = {
            "n": int(np.count_nonzero(ok)),
            "no_convergidos": int(np.count_nonzero(st != 0)),
            "d_sigma": [float(abs(e[:, k].std() - er[:, k].std())) for k in range(2)],
            "d_sesgo": [float(abs(e[:, k].mean() - er[:, k].mean())) for k in range(2)],
            "sigma_ref": [float(er[:, k].std()) for k in range(2)],
            "sesgo_ref": [float(er[:, k].mean()) for k in range(2)],
            "dif_rms_uv": float(np.sqrt(np.mean(d[:, :2] ** 2))),
            "dif_max_uv": float(np.max(np.abs(d[:, :2]))),
            "dif_rms_grad": float(np.sqrt(np.mean(d[:, 2:6] ** 2))),
            "dif_max_grad": float(np.max(np.abs(d[:, 2:6]))),
            "iter": percentiles(it[st == 0]),
        }
        its[tol] = it[st == 0]
    return out, its


def radio_traslacion(fa, fb, X, Y, truth, subset, order, errores, direcciones, tol):
    """Por error inicial: (convergidos, falsas, iteraciones de los convergidos)."""
    res = []
    for e in errores:
        p0 = np.zeros((X.size, 6))
        p0[:, 0] = truth[:, 0] + e * np.cos(direcciones)
        p0[:, 1] = truth[:, 1] + e * np.sin(direcciones)
        p, _, it, st = correlar(fa, fb, X, Y, p0, subset, order, tol)
        ok, bad = convergido(p, st, truth)
        res.append((int(ok.sum()), int(bad.sum()), it[ok]))
    return res


def radio_rotacion(fa, giradas, X, Y, verdades, subset, order, tol):
    """Por ángulo: (convergidos, falsas, iteraciones). Inicio con ``(u, v)`` exactos y derivadas nulas."""
    res = []
    for fb, truth in zip(giradas, verdades, strict=True):
        p0 = np.zeros((X.size, 6))
        p0[:, :2] = truth[:, :2]
        p, _, it, st = correlar(fa, fb, X, Y, p0, subset, order, tol)
        ok, bad = convergido(p, st, truth)
        res.append((int(ok.sum()), int(bad.sum()), it[ok]))
    return res


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


# --- Campaña -----------------------------------------------------------------------------------


def _clave(subset: int, order: int) -> str:
    return f"s{subset}_o{order}"


def campana(
    size: int = 512,
    patrones: int = 2,
    semilla: int = 2026,
    paso: int = PASO,
    margen: int = MARGEN,
    subsets: tuple[int, ...] = SUBSETS,
    ordenes: tuple[int, ...] = ORDENES,
    grados: tuple[int, ...] = GRADOS,
    tols: tuple[float, ...] = TOLS,
    errores: tuple[float, ...] = ERRORES_T,
    angulos: tuple[float, ...] = ANGULOS,
    tol_fijado: float | None = None,
    progreso: bool = False,
) -> dict:
    """Campaña E-10. ``tol_fijado``: ``tol`` del radio y de ``max_iter`` si no se toma el de la regla (D-045)."""
    if not core.HAVE_CORE:
        raise RuntimeError("la campaña E-10 necesita la extensión compilada (_core.icgn_batch)")
    t0 = time.perf_counter()
    B = core._core.BSplineImage
    shape, cam = (size, size), Camera()
    centro = (0.5 * (size - 1), 0.5 * (size - 1))
    est = estados(centro)
    X, Y = rejilla(shape, paso, margen)
    disco = np.hypot(X - centro[0], Y - centro[1]) <= 0.5 * size - margen
    Xr, Yr = X[disco], Y[disco]
    verdades = {k: verdad(d, X, Y) for k, d in est.items()}
    rot = [Affine.rotation(math.radians(a), center=centro) for a in angulos]
    verdades_rot = [verdad(d, Xr, Yr) for d in rot]

    def log(msg):
        if progreso:
            print(f"[{time.perf_counter() - t0:6.0f} s] {msg}", flush=True)

    escenas = []
    for i, seq in enumerate(semillas(semilla, patrones)):
        s_pat, s_ref, s_dir, *s_img = seq.spawn(3 + len(est) + len(angulos))
        pat = generate_speckle(shape, DIAMETRO, rng=np.random.default_rng(s_pat))
        A = imagen(pat, None, shape, cam, s_ref)
        defs = {
            k: imagen(pat, d, shape, cam, s) for (k, d), s in zip(est.items(), s_img[: len(est)], strict=True)
        }
        gir = [imagen(pat, d, shape, cam, s) for d, s in zip(rot, s_img[len(est) :], strict=True)]
        direc = np.random.default_rng(s_dir).uniform(0.0, 2.0 * np.pi, X.size)
        escenas.append({"A": A, "defs": defs, "giradas": gir, "direcciones": direc})
        log(f"patrón {i}: imágenes generadas")

    # 1. Estudio de tol
    res_tol, its_tol = {}, {t: {o: [] for o in ordenes} for t in tols}
    for i, esc in enumerate(escenas):
        for grado in grados:
            fa = B(esc["A"], grado)
            for k, img in esc["defs"].items():
                fb = B(img, grado)
                for subset in subsets:
                    for order in ordenes:
                        r, its = estudio_tol(fa, fb, X, Y, verdades[k], subset, order, tols)
                        res_tol[f"p{i}_{k}_g{grado}_{_clave(subset, order)}"] = r
                        for t in tols:
                            its_tol[t][order].append(its[t])
            log(f"estudio de tol: patrón {i}, grado {grado}")
    efecto = {
        t: max(max(r["tols"][f"{t:g}"]["d_sigma"] + r["tols"][f"{t:g}"]["d_sesgo"]) for r in res_tol.values())
        for t in tols
    }
    efecto_grad = {t: max(r["tols"][f"{t:g}"]["dif_max_grad"] for r in res_tol.values()) for t in tols}
    efecto_grad_rms = {t: max(r["tols"][f"{t:g}"]["dif_rms_grad"] for r in res_tol.values()) for t in tols}
    tol = elegir_tol(efecto)
    if tol_fijado is not None:
        tol_radio = tol_fijado
    else:
        tol_radio = tol if tol is not None else 1e-4
    iter_tol = {f"{t:g}": {str(o): percentiles(np.concatenate(its_tol[t][o])) for o in ordenes} for t in tols}

    # 2. Radio de convergencia (grado GRADO_RADIO, con el tol elegido)
    radio = {"traslacion": {}, "rotacion": {}}
    its_radio = []
    prefiltradas = [
        (B(e["A"], GRADO_RADIO), B(e["defs"]["afin"], GRADO_RADIO), [B(g, GRADO_RADIO) for g in e["giradas"]])
        for e in escenas
    ]
    for subset in subsets:
        for order in ordenes:
            tr = np.zeros((len(errores), 2), dtype=np.int64)
            ro = np.zeros((len(angulos), 2), dtype=np.int64)
            it_tr = [[] for _ in errores]
            it_ro = [[] for _ in angulos]
            for esc, (fa, fb, fbs) in zip(escenas, prefiltradas, strict=True):
                r_t = radio_traslacion(
                    fa, fb, X, Y, verdades["afin"], subset, order, errores, esc["direcciones"], tol_radio
                )
                for j, (n_ok, n_bad, it) in enumerate(r_t):
                    tr[j] += (n_ok, n_bad)
                    it_tr[j].append(it)
                r_r = radio_rotacion(fa, fbs, Xr, Yr, verdades_rot, subset, order, tol_radio)
                for j, (n_ok, n_bad, it) in enumerate(r_r):
                    ro[j] += (n_ok, n_bad)
                    it_ro[j].append(it)
            n_tr, n_ro = X.size * len(escenas), Xr.size * len(escenas)
            pct_tr, pct_ro = (100.0 * tr[:, 0] / n_tr).tolist(), (100.0 * ro[:, 0] / n_ro).tolist()
            r_tr, r_ro = radio_de(errores, pct_tr), radio_de(angulos, pct_ro)
            M = 0.5 * (subset - 1)
            f_tr, f_ro = (100.0 * tr[:, 1] / n_tr).tolist(), (100.0 * ro[:, 1] / n_ro).tolist()
            radio["traslacion"][_clave(subset, order)] = {
                "convergido_pct": pct_tr,
                "falsas_pct": f_tr,
                "radio_px": r_tr,
                "falsas_dentro_pct": max(
                    [f for e, f in zip(errores, f_tr, strict=True) if r_tr is not None and e <= r_tr],
                    default=None,
                ),
            }
            radio["rotacion"][_clave(subset, order)] = {
                "convergido_pct": pct_ro,
                "falsas_pct": f_ro,
                "radio_grados": r_ro,
                "falsas_dentro_pct": max(
                    [f for a, f in zip(angulos, f_ro, strict=True) if r_ro is not None and a <= r_ro],
                    default=None,
                ),
                "radio_borde_px": None if r_ro is None else M * math.radians(r_ro),
            }
            # iteraciones de los convergidos dentro del radio, para max_iter
            for j, e in enumerate(errores):
                if r_tr is not None and e <= r_tr:
                    its_radio += it_tr[j]
            for j, a in enumerate(angulos):
                if r_ro is not None and a <= r_ro:
                    its_radio += it_ro[j]
            log(f"radio: subset {subset}, orden {order}: {r_tr} px, {r_ro}°")

    it_todas = np.concatenate([np.concatenate(its_tol[tol_radio][o]) for o in ordenes] + its_radio)
    p_it = percentiles(it_todas)
    return {
        "parametros": {
            "size": size,
            "patrones": patrones,
            "semilla": semilla,
            "paso": paso,
            "margen": margen,
            "diametro": DIAMETRO,
            "subsets": list(subsets),
            "ordenes": list(ordenes),
            "grados": list(grados),
            "tols": list(tols),
            "tol_ref": TOL_REF,
            "max_iter_estudio": MAX_ITER_ESTUDIO,
            "errores_px": list(errores),
            "angulos_grados": list(angulos),
            "grado_radio": GRADO_RADIO,
            "umbral_efecto_px": UMBRAL_EFECTO,
            "umbral_verdad_px": UMBRAL_VERDAD,
            "umbral_radio_pct": UMBRAL_RADIO,
            "n_poi": int(X.size),
            "n_poi_rotacion": int(Xr.size),
            "estados": {k: d.describe() for k, d in est.items()},
        },
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version(),
            "maquina": platform.processor() or platform.machine(),
        },
        "estudio_tol": res_tol,
        "efecto_max_px": {f"{t:g}": v for t, v in efecto.items()},
        "efecto_grad_max": {f"{t:g}": v for t, v in efecto_grad.items()},
        "efecto_grad_rms": {f"{t:g}": v for t, v in efecto_grad_rms.items()},
        "aviso_grad": efecto_grad_rms[tol_radio] > UMBRAL_GRAD,  # RMS de las derivadas con el tol usado
        "iteraciones_tol": iter_tol,
        "tol_elegido": tol,
        "tol_usado": tol_radio,
        "radio": radio,
        "iteraciones_elegido": p_it,
        "max_iter_elegido": None if p_it["p999"] is None else elegir_max_iter(p_it["p999"]),
        "tiempo_s": time.perf_counter() - t0,
    }


# --- Informe -----------------------------------------------------------------------------------


def _f(v, fmt=".1e"):
    return "—" if v is None else format(v, fmt)


def tabla_tol(res: dict) -> str:
    ordenes = res["parametros"]["ordenes"]
    cab = (
        "| `tol` | efecto máx. σ, sesgo (px) | dif. máx. `u`, `v` por POI (px) | dif. derivadas (RMS; máx.) |"
    )
    cab += "".join(f" iter. orden {o} (p50 / p99,9 / máx.) |" for o in ordenes)
    lin = [cab, "|" + " --- |" * (4 + len(ordenes))]
    for t in res["parametros"]["tols"]:
        k = f"{t:g}"
        uv = max(r["tols"][k]["dif_max_uv"] for r in res["estudio_tol"].values())
        fila = f"| {k} | {_f(res['efecto_max_px'][k])} | {_f(uv)} | {_f(res['efecto_grad_rms'][k])}; {_f(res['efecto_grad_max'][k])} |"
        for o in ordenes:
            it = res["iteraciones_tol"][k][str(o)]
            fila += f" {it['p50']:.0f} / {it['p999']:.0f} / {it['max']} |"
        lin.append(fila)
    return "\n".join(lin)


def tabla_radio(res: dict) -> str:
    ordenes = res["parametros"]["ordenes"]
    cab = "| Subset (px) |" + "".join(
        f" orden {o}: traslación (px) · rotación (°) [px en el borde] |" for o in ordenes
    )
    lin = [cab, "| --- |" + " --- |" * len(ordenes)]
    for s in res["parametros"]["subsets"]:
        fila = f"| {s} |"
        for o in ordenes:
            t = res["radio"]["traslacion"][_clave(s, o)]
            r = res["radio"]["rotacion"][_clave(s, o)]
            fila += (
                f" {_f(t['radio_px'], '.1f')} · {_f(r['radio_grados'], '.0f')} [{_f(r['radio_borde_px'], '.2f')}]"
                f"; falsas dentro del radio {_f(t['falsas_dentro_pct'], '.1f')} / {_f(r['falsas_dentro_pct'], '.1f')} % |"
            )
        lin.append(fila)
    return "\n".join(lin)


def figuras(res: dict, out: Path) -> list[Path]:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    p = res["parametros"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for s in p["subsets"]:
        for o, ls in zip(p["ordenes"], ("-", "--"), strict=False):
            k = _clave(s, o)
            ax[0].plot(
                p["errores_px"],
                res["radio"]["traslacion"][k]["convergido_pct"],
                ls,
                label=f"{s} px, orden {o}",
            )
            ax[1].plot(p["angulos_grados"], res["radio"]["rotacion"][k]["convergido_pct"], ls)
    ax[0].set(xlabel="error inicial en traslación (px)", ylabel="POI convergidos a la verdad (%)")
    ax[1].set(xlabel="rotación sin estimar (°)")
    for a in ax:
        a.axhline(UMBRAL_RADIO, color="0.5", lw=0.8)
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    f = out / "radio_convergencia.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    return [f]


def sin_tiempos(res: dict) -> dict:
    """Copia sin los campos que cambian entre ejecuciones (para comparar la reproducibilidad)."""
    r = {k: v for k, v in res.items() if k != "tiempo_s"}
    r["entorno"] = {k: v for k, v in res["entorno"].items() if k != "commit"}
    return r


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=512)
    ap.add_argument("--patrones", type=int, default=2)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "t10")
    ap.add_argument("--tol", type=float, default=None, help="tol del radio y de max_iter (D-045)")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 256 px, 1 patrón, subsets 21 y 25")
    args = ap.parse_args()

    kw = {"size": args.size, "patrones": args.patrones, "semilla": args.semilla, "tol_fijado": args.tol}
    if args.rapido:
        kw.update(
            size=256,
            patrones=1,
            margen=48,
            subsets=(21, 25),
            grados=(3,),
            errores=(0.0, 1.0, 2.0, 3.0, 4.0, 5.0),
            angulos=(0.0, 2.0, 4.0, 6.0),
        )
    res = campana(progreso=True, **kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla_tol(res))
    print(
        f"\n`tol` de la regla: {res['tol_elegido']}; usado: {res['tol_usado']}; iteraciones con él {res['iteraciones_elegido']}; "
        f"`max_iter` = {res['max_iter_elegido']}; aviso derivadas: {res['aviso_grad']}\n"
    )
    print(tabla_radio(res))
    for f in figuras(res, args.out):
        print("figura:", f)
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
