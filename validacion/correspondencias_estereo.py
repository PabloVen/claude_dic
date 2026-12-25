"""Viabilidad de emparejar las imágenes izquierda y derecha con ``dic2d.correlate`` (etapa 3, T-14, D-079).

La corrección de extrínsecos con speckle (T-15, C-8) necesita correspondencias entre las dos cámaras. Aquí se mide si
la correlación 2D, sin cambios y con semillas automáticas, las da a 25°.

1. **Sintética**, con el montaje de D-072 y el ruido de las DMK: ventanas en el centro y en la esquina del sensor,
   superficies planas, inclinadas y curvas, y órdenes 1 y 2. Cuentan los POI cuyo subset se ve entero en las dos
   imágenes. Aceptación, en cada caso de orden 2: ≥ 95 % de POI válidos y sesgo del residuo epipolar ≤ 0,01 px,
   contando su incertidumbre (2u). A 52 y 60° de inclinación, solo información.
2. **Real**, solo información: pares de la serie B1 a tamaño completo, a ≈ 21° y sin calibrar. La posición relativa de
   las cámaras se ajusta con los propios puntos y los intrínsecos nominales, así que el residuo suave incluye la
   distorsión y el punto principal, que no se conocen.

Uso::

    python validacion/correspondencias_estereo.py              # campaña completa (≈ 2,5 min)
    python validacion/correspondencias_estereo.py --rapido     # tres casos sintéticos, sin imágenes reales

Resultados en ``salida/t14/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from richelieu_dic.dic2d import correlate
from richelieu_dic.io import load_camera_tiff
from richelieu_dic.stereo import (
    epipolar_residual_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
)
from richelieu_dic.synthetic import SpecklePattern, SurfaceView, generate_speckle, render_image

RAIZ = Path(__file__).resolve().parents[1]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import camara_real
from validacion.error_generador import _git
from validacion.error_generador_placa import DMK, par

VALIDOS_MIN, SESGO_MAX = 0.95, 0.01  # aceptación de la T-14; px
DISTANCIA = 1000.0  # mm
FOCAL, CENTRO = 12774.0, 2251.5  # px, nominales (D-072)
MM_POR_PX = DISTANCIA / FOCAL
MOTA = 4.0  # px
VENTANA, SUBSET, PASO = 500, 25, 8  # px
MARGEN = 7  # px entre el subset y el borde de la segunda imagen (B-spline cúbica, D-041)
SEMILLA = 3514
POSICIONES = {"centro": (2251.0, 2251.0), "esquina": (4000.0, 4000.0)}  # px en la cámara 1
SUPERFICIES = {  # nombre: (inclinación en °, eje, curvaturas en 1/mm)
    "plana a 0°": (0.0, "y", (0.0, 0.0)),
    "plana a +15°": (15.0, "y", (0.0, 0.0)),
    "plana a -15°": (-15.0, "y", (0.0, 0.0)),
    "plana a +30°": (30.0, "y", (0.0, 0.0)),
    "plana a -30°": (-30.0, "y", (0.0, 0.0)),
    "plana a +45°": (45.0, "y", (0.0, 0.0)),
    "plana a 30° en X": (30.0, "x", (0.0, 0.0)),
    "cilindro convexo, 100 mm": (0.0, "y", (0.01, 0.0)),
    "cilindro cóncavo, 100 mm": (0.0, "y", (-0.01, 0.0)),
    "esfera convexa, 150 mm": (0.0, "y", (1 / 150, 1 / 150)),
}
LIMITE = {"plana a +52°": (52.0, "y", (0.0, 0.0)), "plana a +60°": (60.0, "y", (0.0, 0.0))}
PARES_B1 = (0, 12, 24)
PASO_B1, MARGEN_B1 = 32, 20  # px
BASE_B1 = 365.0  # mm, anotada con cinta
RESTO_DEG = 5  # grado del polinomio que separa la parte suave del residuo real


# --------------------------------------------------------------------------- sintéticas
def vistas(superficie, posicion, params, ventana: int = VENTANA) -> tuple[SurfaceView, SurfaceView]:
    """La superficie vista por las dos cámaras, en ventanas centradas en el mismo punto.

    La inclinación es respecto al plano perpendicular a la bisectriz de las cámaras. El origen de cada ventana es un
    píxel entero, así que las coordenadas del sensor son las de la imagen más ``origin``. El punto de la superficie
    que está en su origen de coordenadas cae en ``posicion``, para que la curvatura sea la nominal donde se mide.
    """
    grados, eje, curvatura = superficie
    a = np.deg2rad(grados)
    giro = rotation_matrix_ref([a, 0.0, 0.0] if eje == "x" else [0.0, a, 0.0])
    R1 = rotation_matrix_ref(-0.5 * params[18:21]) @ giro
    rayo = np.array([(posicion[0] - params[2]) / params[0], (posicion[1] - params[3]) / params[1], 1.0])
    T1 = DISTANCIA * rayo
    R12 = rotation_matrix_ref(params[18:21])
    poses = ((params[:9], R1, T1), (params[9:18], R12 @ R1, R12 @ T1 + params[21:]))
    out = []
    for q, R, T in poses:
        rvec = rotation_vector_ref(R)
        x = np.array(SurfaceView(q, rvec, T, MM_POR_PX, curvatura).forward(0.0, 0.0))
        out.append(SurfaceView(q, rvec, T, MM_POR_PX, curvatura, np.round(x) - ventana // 2))
    return out[0], out[1]


def patron(v, ventana: int, rng) -> SpecklePattern:
    """Speckle que cubre lo que ven las dos ventanas, en coordenadas de la superficie."""
    borde = np.linspace(-10.0, ventana + 9.0, 9)
    x, y = np.meshgrid(borde, borde)
    X = np.concatenate([np.stack(f.inverse(x, y), axis=-1).reshape(-1, 2) for f in v])
    lo, hi = np.floor(X.min(axis=0)) - 10.0, np.ceil(X.max(axis=0)) + 10.0
    ancho, alto = (hi - lo).astype(int)
    p = generate_speckle((alto, ancho), diameter=MOTA, margin=0.0, i_white=0.62, i_black=0.1, rng=rng)
    x0, x1, y0, y1 = p.domain
    dx, dy = lo
    return SpecklePattern(
        p.centers + lo, p.sigmas, p.amplitudes, (x0 + dx, x1 + dx, y0 + dy, y1 + dy), p.i_white, p.i_black
    )


def correspondencia(v, x, y) -> tuple[np.ndarray, np.ndarray]:
    """Posición exacta en la segunda ventana de los píxeles ``(x, y)`` de la primera."""
    return v[1].forward(*v[0].inverse(x, y))


def comunes(v, x, y, ventana: int = VENTANA, subset: int = SUBSET) -> np.ndarray:
    """POI cuyo subset cae entero en la segunda imagen, con el margen de la interpolación."""
    m = subset // 2
    dentro = np.ones(np.shape(x), dtype=bool)
    for a in (-m, m):
        for b in (-m, m):
            for c in correspondencia(v, x + a, y + b):
                dentro &= (c >= MARGEN) & (c <= ventana - 1 - MARGEN)
    return dentro


def _media(e, n_eff: float) -> list[float]:
    """Media e incertidumbre típica; ``n_eff``: muestras independientes, porque los subsets se solapan."""
    return [float(e.mean()), float(e.std() / np.sqrt(max(n_eff, 1.0)))]


def caso_sintetico(args) -> list[dict]:
    """Un par de imágenes correlado con los órdenes 1 y 2."""
    nombre, superficie, posicion, indice, ventana, ordenes = args
    params = par()
    v = vistas(superficie, POSICIONES[posicion], params, ventana)
    semillas = np.random.SeedSequence(SEMILLA, spawn_key=(indice,)).spawn(3)
    p = patron(v, ventana, np.random.default_rng(semillas[0]))
    imagenes = [
        render_image(p, f, (ventana, ventana), DMK, rng=np.random.default_rng(s))
        for f, s in zip(v, semillas[1:], strict=True)
    ]
    out = []
    for orden in ordenes:
        r = correlate(*imagenes, subset=SUBSET, step=PASO, order=orden)
        c = comunes(v, r.x, r.y, ventana)
        ok = c & (r.status == 0)
        fila = {
            "superficie": nombre,
            "posicion": posicion,
            "orden": orden,
            "poi": int(c.sum()),
            "validos": float(ok.sum() / c.sum()),
            "semillas": [s["method"] for s in r.parameters["auto_seeds"]],
        }
        if ok.any():
            x1 = np.stack([r.x, r.y], axis=-1)[ok]
            x2 = x1 + np.stack([r.u, r.v], axis=-1)[ok]
            e = x2 - np.stack(correspondencia(v, *x1.T), axis=-1)
            epi = epipolar_residual_ref(x1 + v[0].origin, x2 + v[1].origin, params)
            n_eff = ok.sum() * (PASO / SUBSET) ** 2
            fila |= {
                "sesgo_epipolar": _media(epi, n_eff),
                "sd_epipolar": float(epi.std()),
                "sesgo_u": _media(e[:, 0], n_eff),
                "sesgo_v": _media(e[:, 1], n_eff),
                "sd_uv": e.std(axis=0).tolist(),
            }
        out.append(fila)
    return out


def cumple(fila: dict) -> bool:
    if fila["validos"] < VALIDOS_MIN:
        return False
    media, u = fila["sesgo_epipolar"]
    return abs(media) + 2.0 * u <= SESGO_MAX


# --------------------------------------------------------------------------- pares reales
def roi_b1(forma) -> np.ndarray:
    """Las tres zonas de speckle de la hoja en la cámara 1."""
    roi = np.zeros(forma, dtype=bool)
    for x0, x1, y0, y1 in camara_real.ZONAS[1].values():
        roi[y0 + MARGEN_B1 : y1 - MARGEN_B1, x0 + MARGEN_B1 : x1 - MARGEN_B1] = True
    return roi


def _params_nominales(q) -> np.ndarray:
    """Los 24 con intrínsecos nominales, giro ``q[:3]`` y dirección de la base ``(−1, q[3], q[4])``."""
    cam = np.r_[FOCAL, FOCAL, CENTRO, CENTRO, np.zeros(5)]
    t = np.array([-1.0, q[3], q[4]])
    return np.r_[cam, cam, q[:3], BASE_B1 * t / np.linalg.norm(t)]


def ajustar_pose(x1, x2, angulo: float = 0.37) -> np.ndarray:
    """Los 24 parámetros nominales con el giro y la dirección de la base que mejor explican los puntos.

    Es solo para ver el residuo: no usa información previa ni sustituye a la corrección de la T-15.
    """
    inicio = np.array([0.0, angulo, 0.0, 0.0, np.tan(angulo / 2.0)])
    s = least_squares(
        lambda q: epipolar_residual_ref(x1, x2, _params_nominales(q)),
        inicio,
        x_scale=1e-3,
        loss="soft_l1",
        f_scale=0.02,
    )
    return _params_nominales(s.x)


def _parte_suave(x1, e) -> np.ndarray:
    x, y = ((x1 - CENTRO) / CENTRO).T
    Q = np.stack([x**i * y**j for i in range(RESTO_DEG + 1) for j in range(RESTO_DEG + 1 - i)], axis=-1)
    return Q @ np.linalg.lstsq(Q, e, rcond=None)[0]


def mapa(x1, e, columnas: int = 5) -> dict:
    """Media del residuo en cada zona de la hoja (filas), por columnas."""
    out = {}
    for zona, (x0, x1_, y0, y1) in camara_real.ZONAS[1].items():
        en_zona = (x1[:, 1] >= y0) & (x1[:, 1] < y1)
        col = np.floor((x1[:, 0] - x0) / (x1_ - x0) * columnas).astype(int)
        out[zona] = [float(e[en_zona & (col == k)].mean()) for k in range(columnas)]
    return out


def caso_real(args) -> dict:
    indice, orden = args
    base = camara_real.carpeta()
    imagenes = [load_camera_tiff(camara_real.ficheros(base, k, "B1")[indice])[0] for k in (1, 2)]
    roi = roi_b1(imagenes[0].shape)
    t0 = time.perf_counter()
    r = correlate(*imagenes, roi, subset=SUBSET, step=PASO_B1, order=orden)
    dt = time.perf_counter() - t0
    dentro = roi[r.y.astype(int), r.x.astype(int)]
    ok = dentro & (r.status == 0)
    x1 = np.stack([r.x, r.y], axis=-1)[ok]
    x2 = x1 + np.stack([r.u, r.v], axis=-1)[ok]
    params = ajustar_pose(x1, x2)
    e = epipolar_residual_ref(x1, x2, params)
    suave = _parte_suave(x1, e)
    Z = triangulate_ref(x1, x2, params).X[:, 2]
    return {
        "par": indice,
        "orden": orden,
        "poi": int(dentro.sum()),
        "validos": float(ok.sum() / dentro.sum()),
        "zncc_mediana": float(np.median(1.0 - r.znssd[ok] / 2.0)),
        "disparidad_u": [float(r.u[ok].min()), float(r.u[ok].max())],
        "angulo_grados": float(np.degrees(np.linalg.norm(params[18:21]))),
        "profundidad_mm": [float(Z.min()), float(Z.max())],
        "residuo_suave": {"rms": float(suave.std()), "max": float(np.abs(suave).max())},
        "residuo_resto": float((e - suave).std()),
        "mapa": mapa(x1, e),
        "tiempo_s": dt,
    }


# --------------------------------------------------------------------------- campaña
def _mapa(f, lista, procesos: int) -> list:
    if procesos <= 1:
        return [f(a) for a in lista]
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # lo heredan los procesos
    with ProcessPoolExecutor(procesos) as ex:
        return list(ex.map(f, lista))


def campana(
    superficies=SUPERFICIES,
    limite=LIMITE,
    posiciones=tuple(POSICIONES),
    ventana: int = VENTANA,
    ordenes=(1, 2),
    reales=PARES_B1,
    procesos: int = 6,
) -> dict:
    t0 = time.perf_counter()
    todas = [*SUPERFICIES, *LIMITE]  # la semilla de un caso no depende de cuáles se piden
    lista = [
        (n, s, p, 10 * todas.index(n) + list(POSICIONES).index(p), ventana, ordenes)
        for n, s in superficies.items()
        for p in posiciones
    ]
    extra = [(n, s, "centro", 10 * todas.index(n), ventana, ordenes) for n, s in limite.items()]
    filas = [f for par_ in _mapa(caso_sintetico, lista + extra, procesos) for f in par_]
    exigidas = [f for f in filas if f["superficie"] in superficies]
    con_criterio = [f for f in exigidas if f["orden"] == 2]
    pares = [(i, o) for i in reales for o in ordenes] if (camara_real.carpeta() / "B1").is_dir() else []
    return {
        "campana": "T-14",
        "parametros": {
            "ventana": ventana,
            "subset": SUBSET,
            "paso": PASO,
            "mota_px": MOTA,
            "camara": DMK.to_dict(),
            "semilla": SEMILLA,
            "limites": {"validos": VALIDOS_MIN, "sesgo_px": SESGO_MAX},
        },
        "sinteticas": exigidas,
        "limite_de_angulo": [f for f in filas if f["superficie"] in limite],
        "reales": _mapa(caso_real, pares, min(procesos, 3)),  # memoria: ≈ 1 GB por proceso
        "cumple": all(cumple(f) for f in con_criterio) if con_criterio else None,
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def tabla(res: dict) -> str:
    filas = [
        "| Superficie | Posición | Orden | Válidos (%) | Sesgo epipolar ± 2u (px) | σ epipolar (px) | Sesgo u (px) | Semilla |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for f in res["sinteticas"] + res["limite_de_angulo"]:
        medido = "— | — | —"
        if "sesgo_epipolar" in f:
            m, u = f["sesgo_epipolar"]
            medido = f"{m:+.4f} ± {2 * u:.4f} | {f['sd_epipolar']:.4f} | {f['sesgo_u'][0]:+.4f}"
        filas.append(
            f"| {f['superficie']} | {f['posicion']} | {f['orden']} | {100 * f['validos']:.1f} | {medido} "
            f"| {', '.join(f['semillas']) or 'ninguna'} |"
        )
    filas.append(f"\nCumple (orden 2, ≥ {VALIDOS_MIN:.0%} y ≤ {SESGO_MAX} px): {res['cumple']}")
    if res["reales"]:
        filas += [
            "",
            "| Par B1 | Orden | POI | Válidos (%) | Ángulo (°) | Residuo suave, RMS y máx. (px) | Resto (px) | Tiempo (s) |",
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
    for f in res["reales"]:
        s = f["residuo_suave"]
        filas.append(
            f"| {f['par']} | {f['orden']} | {f['poi']} | {100 * f['validos']:.2f} | {f['angulo_grados']:.2f} "
            f"| {s['rms']:.4f} y {s['max']:.3f} | {f['residuo_resto']:.4f} | {f['tiempo_s']:.0f} |"
        )
    return "\n".join(filas)


def main(argv=None) -> int:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "t14")
    ap.add_argument("--procesos", type=int, default=6)
    ap.add_argument(
        "--rapido", action="store_true", help="tres superficies en el centro, sin imágenes reales"
    )
    args = ap.parse_args(argv)
    kw = {"procesos": args.procesos}
    if args.rapido:
        nombres = ("plana a 0°", "plana a +45°", "cilindro convexo, 100 mm")
        kw |= {"superficies": {n: SUPERFICIES[n] for n in nombres}, "limite": {}, "posiciones": ("centro",)}
        kw |= {"ventana": 300, "reales": ()}
    res = campana(**kw)
    args.out.mkdir(parents=True, exist_ok=True)
    texto = json.dumps(res, indent=1, ensure_ascii=False)
    (args.out / "resultados.json").write_text(texto, encoding="utf-8")
    print(f"Tiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    return int(res["cumple"] is False)


if __name__ == "__main__":
    raise SystemExit(main())
