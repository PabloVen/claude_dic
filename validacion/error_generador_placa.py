"""Campaña E-17 (etapa 3, T-07): error del generador de la placa de círculos.

Con estas imágenes se aceptan el detector (C-3, sesgo ≤ 0,01 px) y el ajuste (C-4), así que el error del
generador debe ser ≤ 0,002 px en el centro de cada círculo. Se mide en las dos cámaras, con inclinaciones de
0, ±15 y ±30°, tres profundidades y distorsión nula y de cinco coeficientes.

1. **Frente a la verdad analítica**, en los 357 círculos: centroide de la oscuridad del círculo renderizado
   menos el ``centroids`` de ``project_plate``. El desenfoque y el píxel son simétricos, así que no lo mueven.
2. **Frente a una malla de subpíxeles independiente**, en cuatro círculos. El generador proyecta el contorno,
   de la placa a la imagen; la malla lleva cada subpíxel de la imagen al plano de la placa, con
   ``undistort_ref``, y lo desenfoca según su propia profundidad. La diferencia se expresa como el
   desplazamiento equivalente (mínimos cuadrados con el gradiente de la imagen), que es lo que vería cualquier
   detector. Con 3, 9 y 27 subpíxeles por lado, para ver que baja al afinar la malla.
3. **Información, sin límite:** lo que mueve a un círculo que el desenfoque varíe dentro de él (el generador
   lo incluye; se mide en uno de cada cinco); la excentricidad (centro de la elipse menos proyección del
   centro del círculo); y la diferencia entre el centroide y el centro de la elipse ajustada al contorno,
   que con distorsión no es una elipse exacta.
4. **Tiempo y pico de memoria** de una imagen de 4504 × 4504 px con ruido.

Uso::

    python validacion/error_generador_placa.py              # campaña completa (≈ 1,5 min)
    python validacion/error_generador_placa.py --rapido     # prueba corta

Resultados en ``salida/e17/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import pairwise
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander

from richelieu_dic.stereo import rotation_matrix_ref, rotation_vector_ref, undistort_ref
from richelieu_dic.synthetic import Camera, Lens, Plate, project_plate, render_plate_pair
from richelieu_dic.synthetic import plate as gen

RAIZ = Path(__file__).resolve().parents[1]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion.error_generador import _git

LIMITE_PX = 2e-3
SHAPE = (4504, 4504)
MALLAS = (3, 9, 27)
CIRCULOS = (0, 20, 178, 340)  # tres esquinas y la marca O
CENTRO = np.array([120.0, 96.0, 0.0])
INCLINACIONES = (0.0, 15.0, -15.0, 30.0, -30.0)
PROFUNDIDADES = (900.0, 1000.0, 1100.0)
DISTORSIONES = {"nula": (0.0,) * 5, "cinco": (-0.1, 0.05, 1e-4, -1e-4, 0.02)}
DMK = Camera(full_well=4095 / 0.4178, read_noise=2.13, black_level=240)  # D-065, cámara 1


def par(distorsion=DISTORSIONES["cinco"], base_grados: float = 25.0, distancia: float = 1000.0) -> np.ndarray:
    """Los 24 parámetros del montaje de D-072."""
    b = np.deg2rad(base_grados)
    rvec = np.array([0.0, b, 0.0])  # la cámara 2, a la derecha, mira hacia la placa
    C2 = distancia * np.array([np.sin(b), 0.0, 1.0 - np.cos(b)])
    cam = np.r_[12774.0, 12774.0, 2251.5, 2251.5, distorsion]
    return np.r_[cam, cam, rvec, -rotation_matrix_ref(rvec) @ C2]


def pose(inclinacion: float, distancia: float = 1000.0, giro: float = 0.1, eje: float = 45.0):
    """Placa centrada en el eje de la cámara 1 e inclinada (grados) alrededor de un eje del plano imagen."""
    a, e = np.deg2rad(inclinacion), np.deg2rad(eje)
    R = rotation_matrix_ref([a * np.cos(e), a * np.sin(e), 0.0]) @ rotation_matrix_ref([0.0, 0.0, giro])
    return rotation_vector_ref(R), np.array([0.0, 0.0, distancia]) - R @ CENTRO


def imagen_a_placa(x, intrinsics, rvec, T, z: float) -> np.ndarray:
    """Punto ``(..., 2)`` del plano ``Z = z`` de la placa que se ve en ``x``: el camino inverso."""
    n = undistort_ref(x, intrinsics)
    R = rotation_matrix_ref(rvec)
    rayo = np.concatenate([n, np.ones(n.shape[:-1] + (1,))], axis=-1) @ R
    origen = -R.T @ np.ravel(T)
    return origen[:2] + ((z - origen[2]) / rayo[..., 2])[..., None] * rayo[..., :2]


def _subpixeles(primero: int, n: int, ss: int) -> np.ndarray:
    return primero - 0.5 + (np.arange(n * ss) + 0.5) / ss


def cobertura(punto, radio, cam, r0: int, c0: int, forma, ss: int, grado: int = 7) -> np.ndarray:
    """Cobertura de cada subpíxel, con el borde suavizado a primer orden.

    El mapa imagen → placa se calcula en nodos de Chebyshev y se interpola con un polinomio.
    """
    y, x = _subpixeles(r0, forma[0], ss), _subpixeles(c0, forma[1], ss)
    t = np.cos(np.pi * (np.arange(grado + 1) + 0.5) / (grado + 1))
    inv = np.linalg.inv(chebvander(t, grado))
    ejes, nodos = [], []
    for v in (y, x):
        m, s = 0.5 * (v[0] + v[-1]), 0.5 * (v[-1] - v[0])
        ejes.append(chebvander((v - m) / s, grado) @ inv)
        nodos.append(m + s * t)
    g = imagen_a_placa(np.stack(np.meshgrid(nodos[1], nodos[0]), axis=-1), *cam, punto[2])
    rho = np.hypot(*(ejes[0] @ g[..., k] @ ejes[1].T - punto[k] for k in (0, 1)))
    gy, gx = np.gradient(rho)  # por subpíxel
    return np.clip(0.5 - (rho - radio) / (np.abs(gx) + np.abs(gy)).clip(1e-12), 0.0, 1.0)


def _a_pixeles(m, sigma: float, ss: int) -> np.ndarray:
    """Desenfoque con una gaussiana muestreada en la malla y normalizada, y media por píxel."""

    def matriz(n: int, usados) -> np.ndarray:
        g = np.exp(-0.5 * (np.arange(-n * ss, (n + 1) * ss) / (sigma * ss)) ** 2)
        h = np.convolve(g / g.sum(), np.full(ss, 1.0 / ss), mode="valid")  # media por píxel
        return h[ss * np.arange(n)[:, None] - usados + n * ss]

    f, c = (np.flatnonzero(m.any(axis=e)) for e in (1, 0))  # fuera de aquí, todo es cero
    return matriz(m.shape[0] // ss, f) @ m[np.ix_(f, c)] @ matriz(m.shape[1] // ss, c).T


def malla_desenfocada(
    punto, radio, cam, camara, optica, r0, c0, forma, ss: int, capas: int = 5
) -> np.ndarray:
    """Oscuridad del círculo con la malla: cada subpíxel, con el desenfoque de su profundidad.

    ``σ²`` se reparte en ``capas`` valores, con interpolación lineal entre ellos.
    """
    m = cobertura(punto, radio, cam, r0, c0, forma, ss)
    y, x = _subpixeles(r0, forma[0], ss), _subpixeles(c0, forma[1], ss)
    esquinas = np.array([[x[0], y[0]], [x[-1], y[0]], [x[0], y[-1]]])
    XY = imagen_a_placa(esquinas, *cam, punto[2])
    # la inversa de la profundidad de un plano es lineal en la imagen (sin contar la distorsión)
    iz = 1.0 / (np.c_[XY, np.full(3, punto[2])] @ rotation_matrix_ref(cam[1])[2] + np.ravel(cam[2])[2])
    zx, zy = (x - x[0]) / (x[-1] - x[0]), (y - y[0]) / (y[-1] - y[0])
    Z = 1.0 / (iz[0] + (iz[1] - iz[0]) * zx[None, :] + (iz[2] - iz[0]) * zy[:, None])
    v = camara.psf_sigma**2 + (optica.blur_diameter(Z) / 4.0) ** 2
    v1, v2 = v[m > 0].min(), v[m > 0].max()
    if v2 - v1 < 1e-9:
        return _a_pixeles(m, np.sqrt(v1), ss)
    pos = np.clip((v - v1) / (v2 - v1), 0.0, 1.0) * (capas - 1)
    niveles = v1 + (v2 - v1) * np.arange(capas) / (capas - 1)
    return sum(
        _a_pixeles(m * np.clip(1.0 - np.abs(pos - k), 0.0, 1.0), np.sqrt(s2), ss)
        for k, s2 in enumerate(niveles)
    )


def desplazamiento(a, b) -> float:
    """Desplazamiento de ``b`` respecto a ``a``, en px, por mínimos cuadrados con el gradiente de ``a``."""
    gy, gx = np.gradient(a)
    d, *_ = np.linalg.lstsq(np.c_[gx.ravel(), gy.ravel()], (a - b).ravel(), rcond=None)
    return float(np.hypot(*d))


def _constante(valor, Z) -> np.ndarray:
    return np.full(len(Z), valor)


def _ventana_comun(a, b) -> list:
    """Recorta dos ventanas ``(fila, columna, D)`` a la zona que comparten."""
    r, c = max(a[0], b[0]), max(a[1], b[1])
    r1 = min(v[0] + v[2].shape[0] for v in (a, b))
    c1 = min(v[1] + v[2].shape[1] for v in (a, b))
    return [D[r - f : r1 - f, c - g : c1 - g] for f, g, D in (a, b)]


def centroide(r0: int, c0: int, D) -> np.ndarray:
    f, c = np.indices(D.shape)
    return np.array([c0 + (c * D).sum() / D.sum(), r0 + (f * D).sum() / D.sum()])


def _centro_elipse(x) -> np.ndarray:
    """Centro de la cónica ajustada por mínimos cuadrados a los puntos ``(n, 2)``."""
    m, s = x.mean(axis=0), x.std()
    u, v = ((x - m) / s).T
    a, b, c, d, e = np.linalg.lstsq(np.c_[u * u, u * v, v * v, u, v], np.ones(len(x)), rcond=None)[0]
    return m + s * np.linalg.solve([[2 * a, b], [b, 2 * c]], [-d, -e])


def caso(distorsion: str, inclinacion: float, profundidad: float, camara: int, mallas=MALLAS) -> dict:
    """Errores, en px, de una vista."""
    placa, optica = Plate.from_pattern(), Lens()
    cam = gen._pose_in_camera(par(DISTORSIONES[distorsion]), pose(inclinacion, profundidad), camara)
    vista = project_plate(placa, *cam, SHAPE)
    varianza = partial(gen._variance, DMK, optica)
    analitico, elipse, variable = [], [], []
    malla = {ss: [] for ss in mallas}
    for i, (p, d) in enumerate(zip(placa.points, placa.diameters, strict=True)):
        r0, c0, D = gen._circle_darkness(p, d / 2, *cam, varianza)
        analitico.append(np.hypot(*(centroide(r0, c0, D) - vista.centroids[i])))
        x, _ = gen._contour(p, d / 2, *cam, gen.CONTOUR_POINTS)
        elipse.append(np.hypot(*(_centro_elipse(x) - vista.centroids[i])))
        if i % 5 == 0:
            uniforme = gen._circle_darkness(p, d / 2, *cam, partial(_constante, varianza(vista.depth[i])))
            variable.append(desplazamiento(*_ventana_comun(uniforme, (r0, c0, D))))
        if i in CIRCULOS:
            for ss in mallas:
                M = malla_desenfocada(p, d / 2, cam, DMK, optica, r0, c0, D.shape, ss)
                malla[ss].append(desplazamiento(D, M))
    return {
        "distorsion": distorsion,
        "inclinacion": inclinacion,
        "profundidad": profundidad,
        "camara": camara,
        "sigma_max": float(np.sqrt(varianza(vista.depth).max())),
        "analitico": float(max(analitico)),
        "malla": {str(ss): float(max(v)) for ss, v in malla.items()},
        "desenfoque_variable": float(max(variable)),
        "excentricidad": float(np.hypot(*(vista.centroids - vista.centers).T).max()),
        "elipse": float(max(elipse)),
    }


def coste(shape=SHAPE, placa: Plate | None = None) -> dict:
    """Tiempo por imagen (sin ``tracemalloc``) y pico de memoria, en otra pasada, de un par con ruido."""
    args = (placa or Plate.from_pattern(), par(), pose(20.0), shape, DMK, Lens())
    t0 = time.perf_counter()
    render_plate_pair(*args, seed=1)
    dt = (time.perf_counter() - t0) / 2
    tracemalloc.start()
    try:
        render_plate_pair(*args, seed=1)
        pico = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    return {"shape": list(shape), "s_por_imagen": dt, "pico_mb_par": pico / 1e6}


def _caso(args) -> dict:
    return caso(*args)


def campana(
    distorsiones=tuple(DISTORSIONES),
    inclinaciones=INCLINACIONES,
    profundidades=PROFUNDIDADES,
    mallas=MALLAS,
    procesos: int = 6,
    shape_coste=SHAPE,
) -> dict:
    t0 = time.perf_counter()
    lista = [
        (d, i, z, k, mallas)
        for d in distorsiones
        for i in inclinaciones
        for z in profundidades
        for k in (1, 2)
    ]
    if procesos > 1:
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # lo heredan los procesos: un hilo cada uno
        with ProcessPoolExecutor(procesos) as ex:
            casos = list(ex.map(_caso, lista))
    else:
        casos = [_caso(a) for a in lista]

    def peor(clave, filtro=lambda c: True):
        return max(c[clave] for c in casos if filtro(c))

    malla = {str(ss): max(c["malla"][str(ss)] for c in casos) for ss in mallas}
    por_inclinacion = {
        str(a): {
            k: peor(k, lambda c, a=a: abs(c["inclinacion"]) == a)
            for k in ("sigma_max", "excentricidad", "desenfoque_variable")
        }
        for a in sorted({abs(i) for i in inclinaciones})
    }
    v = list(malla.values())
    return {
        "campana": "E-17",
        "parametros": {
            "distorsiones": {k: list(DISTORSIONES[k]) for k in distorsiones},
            "inclinaciones": list(inclinaciones),
            "profundidades": list(profundidades),
            "mallas": list(mallas),
            "circulos_malla": list(CIRCULOS),
            "camara": DMK.to_dict(),
            "limite_px": LIMITE_PX,
        },
        "resumen": {
            "analitico": peor("analitico"),
            "malla": malla,
            "elipse": peor("elipse"),
            "por_inclinacion": por_inclinacion,
            "converge": all(b <= 0.5 * a for a, b in pairwise(v)),
            "cumple": max(peor("analitico"), v[-1]) <= LIMITE_PX,
        },
        "casos": casos,
        "coste": coste(shape_coste) if shape_coste else None,
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def tabla(res: dict) -> str:
    r = res["resumen"]
    filas = ["| Error del centro, peor caso | px |", "| --- | --- |"]
    filas.append(f"| Frente al centroide analítico | {r['analitico']:.1e} |")
    filas += [f"| Frente a la malla de {ss} × {ss} | {e:.1e} |" for ss, e in r["malla"].items()]
    filas += [
        f"| Centroide frente a la elipse ajustada (información) | {r['elipse']:.1e} |",
        "",
        "| Inclinación (°) | σ máx. (px) | Excentricidad (px) | Desenfoque variable (px) |",
        "| --- | --- | --- | --- |",
    ]
    for a, f in r["por_inclinacion"].items():
        filas.append(
            f"| {a} | {f['sigma_max']:.2f} | {f['excentricidad']:.4f} | {f['desenfoque_variable']:.1e} |"
        )
    if c := res["coste"]:
        filas.append(
            f"\n{c['shape'][0]} × {c['shape'][1]} px con ruido: {c['s_por_imagen']:.1f} s por imagen, "
            f"pico de {c['pico_mb_par']:.0f} MB por par"
        )
    filas.append(f"\nConverge: {r['converge']} · Cumple (≤ {LIMITE_PX} px): {r['cumple']}")
    return "\n".join(filas)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e17")
    ap.add_argument("--procesos", type=int, default=6)
    ap.add_argument(
        "--rapido", action="store_true", help="prueba corta: 0 y 30°, 1000 mm, mallas de 3 y 9 subpíxeles"
    )
    args = ap.parse_args()
    kw = {"procesos": args.procesos}
    if args.rapido:
        kw.update(inclinaciones=(0.0, 30.0), profundidades=(1000.0,), mallas=(3, 9))
    res = campana(**kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"Tiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    print("\nresultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
