"""Campaña E-13 (T-11 y T-12): movimiento rígido con estimación inicial automática y propagación.

Para C-3 de ``docs/plan_etapa2.md``: sin intervención del usuario, traslaciones rígidas de hasta ¼ del campo y
rotaciones de hasta ±10°, solas y combinadas, con 100 % de semillas correctas y ≥ 99,9 % de POI válidos en 50
realizaciones sintéticas. Después, 14 casos extremos fijos (±10° solos, (±¼, ±¼) del lado solos y las 8
combinaciones), porque la muestra al azar no llega a los límites.

Cada realización tiene su patrón (speckle de 4 px), su ruido (cámara por defecto) y su movimiento, derivados de
la semilla con ``SeedSequence``: la realización ``k`` es traslación si ``k % 3 == 0`` (uniforme en ±¼ del lado
por eje), rotación si ``k % 3 == 1`` (uniforme en ±10° alrededor del centro de la imagen) y las dos si
``k % 3 == 2``. Configuración de referencia: subset 25, paso 8, orden 1, B-spline cúbica, ``tol`` y ``max_iter``
de D-045, ZNCC mínimo 0,8. Rejilla de ``make_grid`` sin ROI, semillas de ``auto_seeds`` (T-11) y propagación con
el núcleo C++ (T-12).

Métricas (criterios fijados antes de ejecutar, D-047):

- **Semilla correcta:** su POI termina con estado 0 y a ≤ 0,1 px de la verdad (umbral de E-10).
- **POI observable:** las cuatro esquinas de su subset, deformadas con la verdad, quedan a ≥ el margen de D-041
  del borde de la imagen (exacto en una afín). Los demás no se pueden medir y quedan con estado 3 o 6.
- **POI válido:** estado 0 y a ≤ 0,1 px de la verdad. Se informa el porcentaje sobre los observables (total y
  mínimo por realización) y las convergencias falsas (estado 0 a más de 0,1 px).

El margen del patrón es ½ lado (el por defecto, 25 % + 10 px, no basta con 128 px por eje y 10° a la vez).
Uso::

    python validacion/movimiento_rigido.py              # 50 realizaciones de 512 × 512 px (≈ 5–10 min)
    python validacion/movimiento_rigido.py --rapido     # prueba corta

Resultados en ``salida/e13/resultados.json`` (fuera de git) y resumen en la consola.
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
from richelieu_dic.dic2d import propagation as pr
from richelieu_dic.dic2d.icgn import MARGIN
from richelieu_dic.synthetic import Affine, Camera, generate_speckle, render_image

RAIZ = Path(__file__).resolve().parents[1]
DIAMETRO = 4.0
SUBSET = 25
PASO = 8
ORDEN = 1
GRADO = 3
UMBRAL_VERDAD = 0.1  # px
UMBRAL_VALIDOS = 99.9  # %
TIPOS = ("traslacion", "rotacion", "combinado")
# Casos extremos fijos (grados, tx/q, ty/q) con q = ¼ del lado, tras las realizaciones al azar (D-047).
EXTREMOS = (
    ((10.0, 0, 0), (-10.0, 0, 0))
    + tuple((0.0, sx, sy) for sx in (-1, 1) for sy in (-1, 1))
    + tuple((g, sx, sy) for g in (-10.0, 10.0) for sx in (-1, 1) for sy in (-1, 1))
)


# --- Escena ------------------------------------------------------------------------------------


def movimiento(k: int, rng: np.random.Generator, size: int, fijo=None) -> tuple[str, Affine, dict]:
    """Movimiento rígido de la realización ``k`` (tipo según ``k % 3``) o el caso extremo ``fijo``."""
    q = size / 4
    if fijo is not None:
        tipo, grados, t = "extremo", float(fijo[0]), (fijo[1] * q, fijo[2] * q)
    else:
        tipo = TIPOS[k % 3]
        t = (0.0, 0.0) if tipo == "rotacion" else tuple(float(v) for v in rng.uniform(-q, q, 2))
        grados = 0.0 if tipo == "traslacion" else float(rng.uniform(-10.0, 10.0))
    centro = (0.5 * (size - 1), 0.5 * (size - 1))
    d = Affine.from_strain(rotation=math.radians(grados), center=centro, t=t)
    return tipo, d, {"tipo": tipo, "t": list(t), "grados": grados}


def observables(
    deformation, grid: pr.Grid, shape, subset: int = SUBSET, degree: int = GRADO, holgura: float = 0.0
) -> np.ndarray:
    """POI cuyas cuatro esquinas del subset, deformadas, quedan a ≥ el margen de D-041 (más ``holgura`` px) del
    borde. Con ``holgura`` > 0 se excluyen los POI que un error de medida pequeño sacaría del margen (D-055)."""
    m, mg = subset // 2, MARGIN[degree] + holgura
    h, w = shape
    ok = np.ones(grid.x.size, dtype=bool)
    for cx in (-m, m):
        for cy in (-m, m):
            u, v = deformation.displacement(grid.x + cx, grid.y + cy)
            xx, yy = grid.x + cx + u, grid.y + cy + v
            ok &= (xx >= mg) & (xx <= w - 1 - mg) & (yy >= mg) & (yy <= h - 1 - mg)
    return ok


def errores(res: pr.PropagationResult, deformation, grid: pr.Grid) -> np.ndarray:
    u, v = deformation.displacement(grid.x, grid.y)
    return np.hypot(res.p[:, 0] - u, res.p[:, 1] - v)


def realizacion(k: int, seq: np.random.SeedSequence, size: int, fijo=None) -> dict:
    s_pat, s_mov, s_ref, s_cur = seq.spawn(4)
    shape, cam = (size, size), Camera()
    _, d, desc = movimiento(k, np.random.default_rng(s_mov), size, fijo)
    pattern = generate_speckle(shape, DIAMETRO, margin=size / 2, rng=np.random.default_rng(s_pat))
    ref = render_image(pattern, None, shape, cam, rng=np.random.default_rng(s_ref))
    cur = render_image(pattern, d, shape, cam, rng=np.random.default_rng(s_cur))
    t0 = time.perf_counter()
    grid = pr.make_grid(shape, subset=SUBSET, step=PASO, degree=GRADO)
    seeds, p0, sres = pr.auto_seeds(ref, cur, grid, subset=SUBSET, order=ORDEN, degree=GRADO)
    t1 = time.perf_counter()
    res = pr.propagate(ref, cur, grid, seeds, p0, subset=SUBSET, order=ORDEN, degree=GRADO)
    t2 = time.perf_counter()
    err = errores(res, d, grid)
    with np.errstate(invalid="ignore"):
        cerca = err <= UMBRAL_VERDAD
    ok = res.status == 0
    validos = ok & cerca
    obs = observables(d, grid, shape)
    est, cnt = np.unique(res.status, return_counts=True)
    semillas = []
    for s, r, q in zip(seeds.tolist(), sres, p0, strict=True):
        u, v = d.displacement(grid.x[s], grid.y[s])
        semillas.append(
            {
                "indice": int(s),
                "x": float(grid.x[s]),
                "y": float(grid.y[s]),
                "metodo": r.method,
                "calidad": r.quality,
                "error_p0_px": float(math.hypot(q[0] - u, q[1] - v)),
                "correcta": bool(validos[s]),
            }
        )
    return {
        "k": k,
        **desc,
        "semillas": semillas,
        "poi": int(grid.x.size),
        "observables": int(obs.sum()),
        "validos_observables": int(validos[obs].sum()),
        "validos_fuera": int(validos[~obs].sum()),
        "falsos": int(np.sum(ok & ~cerca)),
        "estados": {int(e): int(c) for e, c in zip(est, cnt, strict=True)},
        "error_rms_px": float(np.sqrt(np.mean(err[validos] ** 2))) if validos.any() else None,
        "error_max_px": float(err[validos].max()) if validos.any() else None,
        "tiempo_semillas_s": t1 - t0,
        "tiempo_propagacion_s": t2 - t1,
    }


# --- Campaña -----------------------------------------------------------------------------------


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


def resumen(reals: list[dict]) -> dict:
    sem = [s for r in reals for s in r["semillas"]]
    obs = sum(r["observables"] for r in reals)
    val = sum(r["validos_observables"] for r in reals)
    por_real = [
        100.0 * r["validos_observables"] / r["observables"] if r["observables"] else 0.0 for r in reals
    ]
    sin_semilla = sum(1 for r in reals if not r["semillas"])
    out = {
        "realizaciones": len(reals),
        "semillas": len(sem),
        "realizaciones_sin_semilla": sin_semilla,
        "semillas_correctas_pct": 100.0 * sum(s["correcta"] for s in sem) / len(sem) if sem else 0.0,
        "metodos": {m: sum(s["metodo"] == m for s in sem) for m in ("fft", "features")},
        "error_p0_max_px": max((s["error_p0_px"] for s in sem), default=None),
        "observables": obs,
        "validos_pct": 100.0 * val / obs if obs else 0.0,
        "validos_pct_min": min(por_real, default=0.0),
        "falsos": sum(r["falsos"] for r in reals),
        "validos_fuera": sum(r["validos_fuera"] for r in reals),
    }
    out["cumple"] = bool(
        sin_semilla == 0 and out["semillas_correctas_pct"] == 100.0 and out["validos_pct"] >= UMBRAL_VALIDOS
    )
    return out


def campana(
    size: int = 512,
    realizaciones: int = 50,
    semilla: int = 2026,
    extremos: bool = True,
    progreso: bool = False,
) -> dict:
    if not core.HAVE_CORE:
        raise RuntimeError("la campaña E-13 necesita la extensión compilada (_core.propagate)")
    t0 = time.perf_counter()
    reals = []
    fijos = [None] * realizaciones + (list(EXTREMOS) if extremos else [])
    for k, (seq, fijo) in enumerate(
        zip(np.random.SeedSequence(semilla).spawn(len(fijos)), fijos, strict=True)
    ):
        r = realizacion(k, seq, size, fijo)
        reals.append(r)
        if progreso:
            pct = 100.0 * r["validos_observables"] / max(r["observables"], 1)
            print(
                f"[{time.perf_counter() - t0:6.0f} s] {k:2d} {r['tipo']:10s} t=({r['t'][0]:7.1f}, {r['t'][1]:7.1f}) "
                f"{r['grados']:6.2f}° semillas {[s['metodo'] for s in r['semillas']]} "
                f"válidos {r['validos_observables']}/{r['observables']} ({pct:.2f} %) falsos {r['falsos']}",
                flush=True,
            )
    return {
        "campana": "E-13",
        "parametros": {
            "size": size,
            "realizaciones": realizaciones,
            "extremos": len(fijos) - realizaciones,
            "semilla": semilla,
            "diametro": DIAMETRO,
            "subset": SUBSET,
            "paso": PASO,
            "orden": ORDEN,
            "grado": GRADO,
            "umbral_verdad_px": UMBRAL_VERDAD,
            "zncc_min": pr.ZNCC_MIN,
            "max_tries": pr.MAX_SEED_TRIES,
            "margen_patron": "size/2",
        },
        "resumen": resumen(reals),
        "realizaciones": reals,
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version(),
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def sin_tiempos(res: dict) -> dict:
    """Copia sin los campos que cambian entre ejecuciones (para comparar la reproducibilidad)."""
    r = json.loads(json.dumps(res))
    r.pop("tiempo_s", None)
    r["entorno"].pop("commit", None)
    for x in r["realizaciones"]:
        x.pop("tiempo_semillas_s", None)
        x.pop("tiempo_propagacion_s", None)
    return r


def tabla(res: dict) -> str:
    filas = ["| Tipo | Realizaciones | Semillas correctas | POI válidos / observables | Mínimo por realización | Falsos |",
             "| --- | --- | --- | --- | --- | --- |"]  # fmt: skip
    for tipo in (*TIPOS, "extremo"):
        rr = [r for r in res["realizaciones"] if r["tipo"] == tipo]
        if not rr:
            continue
        s = resumen(rr)
        filas.append(
            f"| {tipo} | {len(rr)} | {s['semillas_correctas_pct']:.1f} % | "
            f"{sum(r['validos_observables'] for r in rr)} / {s['observables']} ({s['validos_pct']:.3f} %) | "
            f"{s['validos_pct_min']:.3f} % | {s['falsos']} |"
        )
    return "\n".join(filas)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=512)
    ap.add_argument("--realizaciones", type=int, default=50)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e13")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 256 px, 6 realizaciones")
    args = ap.parse_args()
    kw = {"size": args.size, "realizaciones": args.realizaciones, "semilla": args.semilla}
    if args.rapido:
        kw.update(size=256, realizaciones=6)
    res = campana(progreso=True, **kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    print("\nResumen:", json.dumps(res["resumen"], ensure_ascii=False))
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
