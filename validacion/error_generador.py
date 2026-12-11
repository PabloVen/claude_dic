"""Campaña E-14 (T-29, A-8): error del propio generador sintético.

Las sintéticas son la verdad de C-4 y C-5, así que el error del generador debe ser mucho menor que lo que se mide
con ellas: ≤ 0,001 px en desplazamiento (una décima parte de R-U3) y ≤ 10 µε en gradiente.

1. **Cuadratura y desenfoque.** Irradiancias sin ruido ni cuantización (``render_irradiance`` × ``max_dn``, en
   ``float64``) con ``supersample`` 5 (por defecto), 9 y 15; la referencia y la deformada, con la misma cámara.
   Traslaciones ``(s, 0)`` y ``(0, s)`` con ``s = 0…1`` px en pasos de 0,05 y dos afines de E-4 (0,5 % y 2°;
   5 % y 10°, con ``eyy = −0,33·exx``). Se correlaciona con ``dic2d.correlate`` por defecto (subset 25, paso 8,
   orden 1, cúbica) y se mide, sobre los POI con estado 0, el sesgo medio de ``u`` y ``v`` frente a la verdad y el
   del gradiente, tanto el de la función de forma (``p[2:6]``) como el del ajuste de plano (ventana 7, VSG 73 px).
   La diferencia entre las curvas con 5 y con 15 subpíxeles es el error de discretización del generador.
2. **Cuantización a 12 bit sin ruido** (``Camera.digitize(noise=False)``) frente a la irradiancia, con 5
   subpíxeles: cuánto sesgo pone el redondeo por sí solo. Información.
3. La equivalencia de D-014 (deformar la imagen = mover las motas) la comprueba ``src/tests/test_render.py``.
4. **Tiempos** de ``render_image`` (cámara por defecto, con ruido) y pico de memoria (``tracemalloc``) con 512,
   1024 y 2048 px; ajuste lineal con el número de píxeles y extrapolación a 4504 × 4504 px (**extrapolada, no
   medida**: el pico pasa de la memoria libre del PC de desarrollo).

Límite de la comparación: la referencia y la deformada salen de la misma cadena, así que un error de integración que
sea igual en las dos se cancela y no aparece aquí (tampoco en E-1 a E-5, que comparan igual). Los errores de la
deformación misma los vigila el test de D-014.

Uso::

    python validacion/error_generador.py              # campaña completa (≈ 15 min)
    python validacion/error_generador.py --rapido     # prueba corta

Resultados en ``salida/e14/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate
from richelieu_dic.dic2d.strain import plane_fit_gradient_ref
from richelieu_dic.synthetic import Affine, Camera, Translation, generate_speckle
from richelieu_dic.synthetic.render import ground_truth, render_image, render_irradiance

RAIZ = Path(__file__).resolve().parents[1]
DIAMETRO = 4.0
VENTANA = 7  # ajuste de plano: 25/8/7 × 7, VSG 73 px
SUPERSAMPLES = (5, 9, 15)
PASO_S = 0.05
AFINES = ((0.005, 2.0), (0.05, 10.0))  # (exx, rotación en grados), eyy = −0,33·exx (E-4)
LIMITE_PX = 1e-3  # A-8
LIMITE_UE = 10.0  # A-8, µε
TAMANOS_TIEMPO = (512, 1024, 2048)
TAMANO_OBJETIVO = 4504


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


def imagen(pattern, deformation, shape, camera: Camera, cuantizar: bool = False) -> np.ndarray:
    """Irradiancia × ``max_dn`` en ``float64`` o, con ``cuantizar``, la imagen ``uint16`` sin ruido."""
    irr = render_irradiance(pattern, deformation, shape, camera)
    if cuantizar:
        return camera.digitize(irr, noise=False)
    return irr * camera.max_dn


def traslaciones(paso: float = PASO_S) -> list:
    """``(s, 0)`` y luego ``(0, s)`` con ``s = 0…1`` px."""
    s = np.round(np.arange(0.0, 1.0 + paso / 2, paso), 10)
    return [Translation(float(v), 0.0) for v in s] + [Translation(0.0, float(v)) for v in s]


def afines(shape) -> list:
    c = ((shape[1] - 1) / 2.0, (shape[0] - 1) / 2.0)
    return [Affine.from_strain(exx=e, eyy=-0.33 * e, rotation=math.radians(a), center=c) for e, a in AFINES]


def curva(pattern, shape, camera: Camera, deformaciones, cuantizar: bool = False) -> dict:
    """Sesgo de ``correlate`` frente a la verdad del generador, por deformación.

    Devuelve ``sesgo`` ``(n, 2)`` (media de ``u − u_v`` y ``v − v_v`` en px), ``dH_p`` y ``dH_pf`` ``(n, 4)`` (media
    de ``p[2:6] − H`` y del ajuste de plano menos ``H``, en el orden ``∂u/∂X, ∂u/∂Y, ∂v/∂X, ∂v/∂Y``), ``validos``
    ``(n,)`` y, por POI (``NaN`` donde el estado no es 0), ``eu``, ``ev`` ``(n, N)``, ``eH_p`` y ``eH_pf`` ``(n, N, 4)``.
    """
    ref = imagen(pattern, None, shape, camera, cuantizar)
    out = {k: [] for k in ("sesgo", "dH_p", "dH_pf", "validos", "eu", "ev", "eH_p", "eH_pf")}
    for d in deformaciones:
        r = correlate(ref, imagen(pattern, d, shape, camera, cuantizar))
        ok = r.status == 0
        gt = ground_truth(d, r.x, r.y)
        H = gt.grad.reshape(-1, 4)
        eu = np.where(ok, r.u - gt.u, np.nan)
        ev = np.where(ok, r.v - gt.v, np.nan)
        eH_p = np.where(ok[:, None], r.p[:, 2:6] - H, np.nan)
        g = plane_fit_gradient_ref(r, VENTANA)
        eH_pf = np.where(g.valid[:, None], g.H.reshape(-1, 4) - H, np.nan)
        out["sesgo"].append([np.nanmean(eu), np.nanmean(ev)])
        out["dH_p"].append(np.nanmean(eH_p, axis=0))
        out["dH_pf"].append(np.nanmean(eH_pf, axis=0))
        out["validos"].append(ok.mean())
        out["eu"].append(eu)
        out["ev"].append(ev)
        out["eH_p"].append(eH_p)
        out["eH_pf"].append(eH_pf)
    return {k: np.asarray(v, dtype=np.float64) for k, v in out.items()}


def diferencia(a: dict, b: dict) -> dict:
    """Máximos de ``|a − b|``: de las medias (``sesgo_px``, ``H_p_ue``, ``H_pf_ue``) y por POI (``poi_*``)."""

    def mx(x):
        return float(np.nanmax(np.abs(x)))

    return {
        "sesgo_px": mx(a["sesgo"] - b["sesgo"]),
        "H_p_ue": mx(a["dH_p"] - b["dH_p"]) * 1e6,
        "H_pf_ue": mx(a["dH_pf"] - b["dH_pf"]) * 1e6,
        "poi_px": max(mx(a["eu"] - b["eu"]), mx(a["ev"] - b["ev"])),
        "poi_H_p_ue": mx(a["eH_p"] - b["eH_p"]) * 1e6,
        "poi_H_pf_ue": mx(a["eH_pf"] - b["eH_pf"]) * 1e6,
    }


def cumple(dif: dict) -> bool:
    """Criterio de A-8 sobre las medias: ≤ 0,001 px y ≤ 10 µε."""
    return dif["sesgo_px"] <= LIMITE_PX and dif["H_p_ue"] <= LIMITE_UE and dif["H_pf_ue"] <= LIMITE_UE


def _ajuste(n_pix: np.ndarray, y: np.ndarray, objetivo: float) -> dict:
    A = np.column_stack([n_pix, np.ones_like(n_pix)])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    pred = A @ coef
    ss_res = float(np.sum((y - pred) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {
        "pendiente": float(coef[0]),
        "ordenada": float(coef[1]),
        "r2": r2,
        "extrapolado": float(coef[0] * objetivo + coef[1]),
    }


def tiempos(tamanos=TAMANOS_TIEMPO, semilla: int = 0, objetivo: int = TAMANO_OBJETIVO) -> dict:
    """Tiempo (sin ``tracemalloc``) y pico de memoria (otra pasada, con él) de ``render_image``."""
    filas = []
    cam = Camera()
    for n in tamanos:
        pat = generate_speckle((n, n), DIAMETRO, rng=semilla)
        d = Translation(0.3, 0.2)
        t0 = time.perf_counter()
        render_image(pat, d, (n, n), cam, rng=1)
        dt = time.perf_counter() - t0
        tracemalloc.start()
        try:
            render_image(pat, d, (n, n), cam, rng=1)
            pico = tracemalloc.get_traced_memory()[1]
        finally:
            tracemalloc.stop()
        filas.append({"n": n, "motas": len(pat.centers), "s": dt, "pico_gib": pico / 2**30})
    n_pix = np.array([f["n"] ** 2 for f in filas], dtype=np.float64)
    obj = float(objetivo) ** 2
    return {
        "filas": filas,
        "objetivo": objetivo,
        "segundos": _ajuste(n_pix, np.array([f["s"] for f in filas]), obj),
        "pico_gib": _ajuste(n_pix, np.array([f["pico_gib"] for f in filas]), obj),
        "nota": f"{objetivo} px extrapolado, no medido",
    }


def _medias(c: dict) -> dict:
    return {
        "sesgo": c["sesgo"].tolist(),
        "dH_p_ue": (c["dH_p"] * 1e6).tolist(),
        "dH_pf_ue": (c["dH_pf"] * 1e6).tolist(),
        "validos": c["validos"].tolist(),
        "sigma_poi": [
            float(np.nanstd(np.concatenate([u, v]))) for u, v in zip(c["eu"], c["ev"], strict=True)
        ],
    }


def campana(
    size=256,
    patrones=3,
    semilla=2029,
    supersamples=SUPERSAMPLES,
    paso=PASO_S,
    tamanos_tiempo=TAMANOS_TIEMPO,
    progreso=False,
) -> dict:
    t0 = time.perf_counter()
    shape = (size, size)
    tras = traslaciones(paso)
    afs = afines(shape)
    s_vals = [d.ux for d in tras[: len(tras) // 2]]
    base, fino = min(supersamples), max(supersamples)
    por_patron = []
    for i in range(patrones):
        pat = generate_speckle(shape, DIAMETRO, rng=semilla + i)
        ct, ca = {}, {}
        for ss in supersamples:
            cam = Camera(supersample=ss)
            ct[ss] = curva(pat, shape, cam, tras)
            ca[ss] = curva(pat, shape, cam, afs)
            if progreso:
                print(f"patrón {i}, ss {ss}: {time.perf_counter() - t0:.0f} s", flush=True)
        cq = curva(pat, shape, Camera(supersample=base), tras, cuantizar=True)
        por_patron.append(
            {
                "patron": i,
                "traslacion": {str(ss): _medias(ct[ss]) for ss in supersamples},
                "afin": {str(ss): _medias(ca[ss]) for ss in supersamples},
                "dif_traslacion": {
                    str(ss): diferencia(ct[ss], ct[fino]) for ss in supersamples if ss != fino
                },
                "dif_afin": {str(ss): diferencia(ca[ss], ca[fino]) for ss in supersamples if ss != fino},
                "cuantizacion": {"dif": diferencia(cq, ct[base]), "q": _medias(cq)},
            }
        )

    def peor(clave, ss):
        claves = por_patron[0][clave][str(ss)].keys()
        return {k: max(p[clave][str(ss)][k] for p in por_patron) for k in claves}

    resumen = {}
    for ss in supersamples:
        if ss == fino:
            continue
        dt, da = peor("dif_traslacion", ss), peor("dif_afin", ss)
        juntos = {k: max(dt[k], da[k]) for k in dt}
        resumen[f"{ss}-{fino}"] = {"traslacion": dt, "afin": da, "cumple": cumple(juntos)}
    q = [p["cuantizacion"] for p in por_patron]
    resumen["cuantizacion"] = {
        "sesgo_px": max(c["dif"]["sesgo_px"] for c in q),
        "sigma_poi_q": max(max(c["q"]["sigma_poi"]) for c in q),
        "sigma_poi_irr": max(max(p["traslacion"][str(base)]["sigma_poi"]) for p in por_patron),
    }
    resumen["sesgo_max_px"] = max(
        max(abs(b) for f in p["traslacion"][str(base)]["sesgo"] for b in f) for p in por_patron
    )
    resumen["cumple"] = resumen[f"{base}-{fino}"]["cumple"]
    return {
        "campana": "E-14",
        "parametros": {
            "size": size,
            "patrones": patrones,
            "semilla": semilla,
            "diametro": DIAMETRO,
            "supersamples": list(supersamples),
            "base": base,
            "fino": fino,
            "s": s_vals,
            "afines": [{"exx": e, "eyy": -0.33 * e, "rotacion_grados": a} for e, a in AFINES],
            "subset": 25,
            "paso": 8,
            "orden": 1,
            "grado": 3,
            "ventana": VENTANA,
            "limites": {"px": LIMITE_PX, "ue": LIMITE_UE},
        },
        "resumen": resumen,
        "patrones": por_patron,
        "tiempos": tiempos(tamanos_tiempo) if tamanos_tiempo else None,
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version() if core.HAVE_CORE else None,
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def tabla(res: dict) -> str:
    """Curva de sesgo de ``u`` con ``(s, 0)`` (media de los patrones), diferencias y tiempos."""
    p = res["parametros"]
    base, fino = p["base"], p["fino"]
    n = len(p["s"])
    filas = [
        f"| s (px) | sesgo u, ss {base} | sesgo u, ss {fino} | diferencia |",
        "| --- | --- | --- | --- |",
    ]
    for j, s in enumerate(p["s"]):
        b = np.mean([q["traslacion"][str(base)]["sesgo"][j][0] for q in res["patrones"]])
        f = np.mean([q["traslacion"][str(fino)]["sesgo"][j][0] for q in res["patrones"]])
        filas.append(f"| {s:.2f} | {b:+.2e} | {f:+.2e} | {b - f:+.1e} |")
    filas += [
        "",
        f"(con `(0, s)`, filas {n} a {2 * n - 1} del JSON)",
        "",
        "| Comparación | Caso | Medias: px | H (p) µε | H (plano) µε | Por POI: px | H (p) µε | Cumple |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for clave, r in res["resumen"].items():
        if not isinstance(r, dict) or "traslacion" not in r:
            continue
        for caso in ("traslacion", "afin"):
            d = r[caso]
            filas.append(
                f"| ss {clave} | {caso} | {d['sesgo_px']:.1e} | {d['H_p_ue']:.3f} | {d['H_pf_ue']:.4f} | "
                f"{d['poi_px']:.1e} | {d['poi_H_p_ue']:.2f} | {'sí' if r['cumple'] else 'no'} |"
            )
    q = res["resumen"]["cuantizacion"]
    filas += [
        "",
        (
            f"Cuantización a 12 bit sin ruido (ss {base}): cambio del sesgo ≤ {q['sesgo_px']:.1e} px; "
            f"σ entre POI {q['sigma_poi_irr']:.1e} → {q['sigma_poi_q']:.1e} px"
        ),
    ]
    t = res.get("tiempos")
    if t:
        filas += ["", "| Tamaño (px) | Motas | Tiempo (s) | Pico (GiB) |", "| --- | --- | --- | --- |"]
        for f in t["filas"]:
            filas.append(f"| {f['n']} | {f['motas']} | {f['s']:.1f} | {f['pico_gib']:.2f} |")
        filas.append(
            f"| {t['objetivo']} (extrapolado) | — | {t['segundos']['extrapolado']:.0f} | "
            f"{t['pico_gib']['extrapolado']:.1f} |"
        )
        filas.append(
            f"\nR² del ajuste lineal: tiempo {t['segundos']['r2']:.4f}, memoria {t['pico_gib']['r2']:.4f}"
        )
    return "\n".join(filas)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=256)
    ap.add_argument("--patrones", type=int, default=3)
    ap.add_argument("--semilla", type=int, default=2029)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e14")
    ap.add_argument(
        "--rapido", action="store_true", help="prueba corta: 128 px, un patrón, ss 3 y 5, s cada 0,25"
    )
    args = ap.parse_args()
    kw = {"size": args.size, "patrones": args.patrones, "semilla": args.semilla}
    if args.rapido:
        kw.update(size=128, patrones=1, supersamples=(3, 5), paso=0.25, tamanos_tiempo=(128, 256))
    res = campana(progreso=True, **kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    print("\nResumen:", json.dumps(res["resumen"], ensure_ascii=False, indent=1))
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
