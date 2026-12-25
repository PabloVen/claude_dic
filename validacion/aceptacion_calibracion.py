"""Conjuntos de aceptación de la calibración con círculos y su evaluador (etapa 3, T-08, D-078).

El detector y el ajuste están en richelieu_calibration (T-09 a T-12). Aquí se generan los datos con verdad
conocida y se juzga el ``.npz`` que devuelva (C-4).

1. ``generar``: cuatro conjuntos de 25 pares de imágenes (placa nominal o «real», con distorsión nula o de cinco
   coeficientes) y uno de 50 realizaciones de centros con ruido, sin imágenes. Las imágenes tienen el formato de
   las DMK y los nombres que empareja richelieu_calibration (``camera1image0.tiff``).
2. ``evaluar``: error de longitud en 250 mm en todo el volumen, error de los parámetros, error normalizado con su
   covarianza y comprobación de la numeración.
3. ``efectos``: qué cuesta inclinar la placa con el desenfoque real (A-3) y no corregir la excentricidad (A-4).
   Es un cálculo lineal, sin imágenes ni detector.

**Escala conocida.** El ajuste da a la placa estimada el tamaño de la nominal. El evaluador busca el factor que la
lleva a la verdadera, por mínimos cuadrados, y lo aplica a ``T``: así el error de longitud no incluye el tamaño de
la placa, que aquí se conoce y en la calibración real lo fija D-068.

**Lo que no ve.** Medio píxel en el punto principal apenas cambia las longitudes: solo lo detecta el error
normalizado, que necesita la covarianza (formato 2). Y una numeración reflejada sobre una placa perfectamente
nominal da las mismas cámaras y la misma placa: solo se detecta con la placa «real» o en las imágenes (E-18).

Uso::

    python validacion/aceptacion_calibracion.py generar                 # ≈ 5,4 GB, unos minutos
    python validacion/aceptacion_calibracion.py generar --comprobar     # relee y compara las huellas
    python validacion/aceptacion_calibracion.py evaluar cal.npz --verdad <conjunto>/verdad.json
    python validacion/aceptacion_calibracion.py efectos                 # ≈ 1 min

Los conjuntos van a ``datasets/aceptacion_calibracion/`` (fuera de git) y sus huellas, a
``validacion/inventario_aceptacion_calibracion.json``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import tifffile
from scipy.stats import chi2

from richelieu_dic.io import image_sha256, load_camera_tiff
from richelieu_dic.stereo import (
    CAMERA_PARAM_NAMES,
    CirclePattern,
    load_calibration,
    project_jac_ref,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
    triangulation_jac_ref,
    unpack_camera_params,
)
from richelieu_dic.synthetic import Lens, Plate, plate_series_truth, project_plate, render_plate_pair
from richelieu_dic.synthetic import plate as gen

RAIZ = Path(__file__).resolve().parents[1]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion.error_generador import _git
from validacion.error_generador_placa import (
    CENTRO,
    DISTORSIONES,
    DMK,
    SHAPE,
    _constante,
    _ventana_comun,
    par,
)

LIMITE_PPM = 30.0  # C-4 (p)
CONFIANZA = 0.95
LONGITUD = 250.0  # mm
VOLUMEN = (340.0, 340.0, 60.0)  # mm, R-C4
SIGMA_PX = 0.02  # C-3 (p)
REALIZACIONES = 50
VISTAS = 25
INCLINACION = 30.0
SEMILLA = 3508
PLACA_MIN_MM = 1e-3  # por debajo, la placa encaja y no se busca otra numeración
PATRON = CirclePattern()
USADOS = PATRON.used
DATOS = RAIZ / "datasets" / "aceptacion_calibracion"
INVENTARIO = RAIZ / "validacion" / "inventario_aceptacion_calibracion.json"
CONJUNTOS = {  # nombre: (placa, distorsión)
    "nominal_sin_distorsion": ("nominal", "nula"),
    "nominal_con_distorsion": ("nominal", "cinco"),
    "real_sin_distorsion": ("real", "nula"),
    "real_con_distorsion": ("real", "cinco"),
}
CENTROS = "centros_real_con_distorsion"
# índice de cada círculo en las numeraciones equivocadas que siguen siendo una rejilla de 21 × 17
_REJILLA = np.arange(len(PATRON)).reshape(PATRON.rows, PATRON.columns)
NUMERACIONES = {
    "correcta": _REJILLA.ravel(),
    "reflejada en X": _REJILLA[:, ::-1].ravel(),
    "reflejada en Y": _REJILLA[::-1].ravel(),
    "girada 180°": _REJILLA[::-1, ::-1].ravel(),
}


# --------------------------------------------------------------------------- escena
def placa(tipo: str) -> Plate:
    """``nominal`` o ``real``: con flecha, anisotropía y error de posición (valores supuestos)."""
    if tipo == "nominal":
        return Plate.from_pattern()
    return Plate.from_pattern(scale=(3e-4, -2e-4), arrow=0.3, position_sigma=0.02, rng=SEMILLA)


def _bisectriz(params) -> np.ndarray:
    """Giro del marco del volumen, con Z en la bisectriz de las dos cámaras, a la cámara 1."""
    return rotation_matrix_ref(-0.5 * np.asarray(params)[18:21])


def vistas(params, inclinacion: float = INCLINACION, n: int = VISTAS, distancia: float = 1000.0) -> list:
    """``n`` poses ``(rvec, t)`` en la cámara 1, siempre las mismas; ``inclinacion``, la máxima en grados.

    De frente al centro y a las cuatro esquinas del campo; inclinada en ocho direcciones, entera y a la mitad; y
    cortada por los cuatro lados. Tres profundidades y cuatro giros en el plano.
    """
    casos = [(0.0, 0.0, 0.0, 0.0)]  # inclinación relativa, dirección (°), desplazamiento en X e Y (mm)
    casos += [(0.0, 0.0, 65.0 * x, 65.0 * y) for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    casos += [(-1.0, 45.0 * k, 0.0, 0.0) for k in range(4)] + [(1.0, 45.0 * k, 0.0, 0.0) for k in range(4)]
    casos += [
        (0.5, 90.0 * k, 105.0 * x, 105.0 * y) for k, (x, y) in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1)))
    ]
    casos += [(0.5, 45.0 * k, 45.0 * np.cos(np.pi * k / 4), 45.0 * np.sin(np.pi * k / 4)) for k in range(8)]
    if not 3 <= n <= len(casos):
        raise ValueError(f"n debe estar entre 3 y {len(casos)}; es {n}")
    Rb, poses = _bisectriz(params), []
    for i, (rel, direccion, x, y) in enumerate(casos[:n]):
        a, d = np.deg2rad(inclinacion * rel), np.deg2rad(direccion)
        giro = rotation_matrix_ref([0.0, 0.0, np.deg2rad(90.0 * (i % 4) + 5.0)])
        R = Rb @ rotation_matrix_ref([a * np.cos(d), a * np.sin(d), 0.0]) @ giro
        centro = np.array([0.0, 0.0, distancia]) + Rb @ [x, y, 30.0 * (i % 3 - 1)]
        poses.append((rotation_vector_ref(R), centro - R @ CENTRO))
    return poses


def longitudes(
    params, longitud: float = LONGITUD, distancia: float = 1000.0
) -> tuple[np.ndarray, np.ndarray]:
    """Extremos ``(n, 3)`` y ``(n, 3)``, en la cámara 1, de segmentos repartidos por el volumen.

    Horizontales, verticales y en las dos diagonales, a tres profundidades y también de la cara cercana a la
    lejana. Solo los que ven enteros las dos cámaras.
    """
    params = np.asarray(params, dtype=np.float64)
    mx, my, mz = (v / 2.0 for v in VOLUMEN)
    A, B = [], []
    for z0, z1 in ((-mz, -mz), (0.0, 0.0), (mz, mz), (-mz, mz), (mz, -mz)):
        s = np.sqrt(longitud**2 - (z1 - z0) ** 2)
        for u, v in ((1.0, 0.0), (0.0, 1.0), (np.sqrt(0.5), np.sqrt(0.5)), (np.sqrt(0.5), -np.sqrt(0.5))):
            dx, dy = s * u, s * v
            for x in np.linspace(-mx, mx - dx, 3):
                for y in np.linspace(-my + max(0.0, -dy), my - max(0.0, dy), 3):
                    A.append((x, y, z0))
                    B.append((x + dx, y + dy, z1))
    Rb = _bisectriz(params)
    A, B = (np.array(P) @ Rb.T + [0.0, 0.0, distancia] for P in (A, B))
    limite = np.array(SHAPE[::-1]) - 0.5

    def visto(X):
        return np.all([np.all((x >= -0.5) & (x <= limite), axis=-1) for x in _proyecta(X, params)], axis=0)

    ok = visto(A) & visto(B)
    return A[ok], B[ok]


def _proyecta(X, params) -> tuple[np.ndarray, np.ndarray]:
    return project_ref(X, params[:9]), project_ref(X, params[9:18], params[18:21], params[21:])


# --------------------------------------------------------------------------- evaluador
def semejanza(origen, destino) -> tuple[float, np.ndarray, np.ndarray]:
    """``(s, R, t)`` con ``destino ≈ s·R·origen + t`` por mínimos cuadrados y ``det R = +1``."""
    A, B = np.asarray(origen, dtype=np.float64), np.asarray(destino, dtype=np.float64)
    ca, cb = A.mean(axis=0), B.mean(axis=0)
    U, S, Vt = np.linalg.svd((A - ca).T @ (B - cb))
    d = np.array([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = (Vt.T * d) @ U.T
    s = float((S * d).sum() / ((A - ca) ** 2).sum())
    return s, R, cb - s * R @ ca


def _numeracion(estimada, verdadera, usados) -> dict[str, float]:
    """RMS (mm) entre la placa estimada y la verdadera con cada numeración posible."""
    rms = {}
    for nombre, indice in NUMERACIONES.items():
        ok = usados & usados[indice]
        A, B = estimada[ok], verdadera[indice][ok]
        s, R, t = semejanza(A, B)
        rms[nombre] = float(np.sqrt((((s * A @ R.T + t) - B) ** 2).sum(axis=1).mean()))
    return rms


def _intervalo(gl: int) -> list[float]:
    return [float(v) for v in chi2.ppf([(1 - CONFIANZA) / 2, (1 + CONFIANZA) / 2], gl)]


def _error_normalizado(e, cov) -> float:
    """``eᵀ·cov⁻¹·e``, sobre la correlación: las varianzas van de 1e-12 a 1e-2."""
    sd = np.sqrt(np.diag(cov))
    z = e / sd
    return float(z @ np.linalg.solve(cov / sd / sd[:, None], z))


def evaluar(cal, verdad: dict) -> dict:
    """Juzga una calibración (``StereoCalibration``) frente a la verdad de su conjunto (C-4).

    Sin covarianza (formato 1) no hay error normalizado y la calibración no cumple.
    """
    ciertos = np.array(verdad["camera_params"], dtype=np.float64)
    placa_cierta = np.array(verdad["plate"]["points"], dtype=np.float64)
    if tuple(verdad["image_shape"]) != cal.image_size[::-1]:
        raise ValueError(f"image_size {cal.image_size} no es el del conjunto, {verdad['image_shape'][::-1]}")
    if "board_points" not in cal.data or cal.data["board_points"].shape != placa_cierta.shape:
        raise ValueError("la calibración no tiene board_points (357, 3): no se puede conocer su escala")
    estimada = cal.data["board_points"].astype(np.float64)
    usados = cal.data["pattern_used"] if cal.format_version == 2 else USADOS
    factor = semejanza(estimada[usados], placa_cierta[usados])[0]
    p = cal.original_params
    p[21:] *= factor

    A, B = longitudes(ciertos)
    a, b = (triangulate_ref(*_proyecta(X, ciertos), p).X for X in (A, B))
    ppm = 1e6 * (np.linalg.norm(b - a, axis=1) / np.linalg.norm(B - A, axis=1) - 1.0)
    longitud = float(np.abs(ppm).max()) if np.all(np.isfinite(ppm)) else float("inf")

    rms = _numeracion(estimada, placa_cierta, usados)
    mejor = min(rms, key=rms.get)
    otra = rms["correcta"] > PLACA_MIN_MM and rms[mejor] < 0.5 * rms["correcta"]
    numeracion = mejor if otra else "correcta"

    e = p - ciertos
    res = {
        "factor_escala": factor,
        "longitud_max_ppm": longitud,
        "longitud_rms_ppm": float(np.sqrt((ppm**2).mean())),
        "longitudes": len(ppm),
        "placa_rms_mm": rms["correcta"],
        "numeracion": numeracion,
        "error": dict(zip(CAMERA_PARAM_NAMES, e.tolist(), strict=True)),
        "u": None,
        "fijados_con_error": [],
        "normalizado": None,
        "gl": 0,
        "intervalo": None,
    }
    motivos = []
    if not longitud <= LIMITE_PPM:
        motivos.append(f"error de longitud de {longitud:.1f} ppm, mayor que {LIMITE_PPM:.0f}")
    if numeracion != "correcta":
        motivos.append(f"la placa encaja mejor {numeracion}")
    if cal.format_version == 2:
        libres = cal.data["camera_params_free"]
        cov = cal.original_cov  # sin la incertidumbre de la escala, que aquí se conoce
        cov[21:, :] *= factor
        cov[:, 21:] *= factor
        gl = int(libres.sum())
        res["u"] = dict(zip(CAMERA_PARAM_NAMES, np.sqrt(np.diag(cov)).tolist(), strict=True))
        res["fijados_con_error"] = [
            n for n, f, d in zip(CAMERA_PARAM_NAMES, libres, e, strict=True) if not f and d
        ]
        res["normalizado"] = _error_normalizado(e[libres], cov[np.ix_(libres, libres)]) if gl else 0.0
        res["gl"], res["intervalo"] = gl, _intervalo(gl) if gl else None
    res["motivos"], res["cumple_longitud_y_placa"] = motivos, not motivos
    return res


def evaluar_serie(resultados: list[dict]) -> dict:
    """Junta las evaluaciones de una o varias realizaciones de un conjunto.

    La suma de los errores normalizados se compara con el intervalo χ² de la suma de grados de libertad. Un error
    normalizado suelto fuera de su intervalo no es un fallo: le pasa al 5 % de las calibraciones correctas.
    """
    if not resultados:
        raise ValueError("no hay ninguna calibración que evaluar")
    motivos = [f"calibración {i}: {m}" for i, r in enumerate(resultados) for m in r["motivos"]]
    n, gl = len(resultados), sum(r["gl"] for r in resultados)
    suma = intervalo = None
    if any(r["normalizado"] is None for r in resultados):
        motivos.append("hay calibraciones sin covarianza: el error normalizado no se puede evaluar")
    elif gl:
        suma, intervalo = sum(r["normalizado"] for r in resultados), _intervalo(gl)
        if not intervalo[0] <= suma <= intervalo[1]:
            motivos.append(
                f"error normalizado de {suma:.0f}, fuera de [{intervalo[0]:.0f}; {intervalo[1]:.0f}]"
            )
    return {
        "calibraciones": n,
        "suficientes_para_c4": n >= REALIZACIONES,
        "longitud_max_ppm": max(r["longitud_max_ppm"] for r in resultados),
        "normalizado": suma,
        "gl": gl,
        "intervalo": intervalo,
        "error_medio": {k: float(np.mean([r["error"][k] for r in resultados])) for k in CAMERA_PARAM_NAMES},
        "motivos": motivos,
        "cumple": not motivos,
    }


# --------------------------------------------------------------------------- ajuste lineal de referencia
class AjusteLineal:
    """Ajuste con la geometría de la placa libre, linealizado en la verdad: covarianza y efecto de un error.

    Parámetros: los 24 de las cámaras, una pose por vista y los centros usados de la placa, sin su semejanza (siete
    restricciones). No es un sustituto del ajuste de richelieu_calibration: sirve para prever sus incertidumbres y
    para probar el evaluador.
    """

    def __init__(self, placa: Plate, params, poses, *, sigma=SIGMA_PX, visibles=None, libres=None):
        """``sigma``: escalar o ``(vistas, 2, n)``, en px; ``visibles``: ``(vistas, 2, n)`` bool; ``n`` usados."""
        P = placa.points[USADOS]
        n, V = len(P), len(poses)
        params = np.asarray(params, dtype=np.float64)
        self.libres = np.ones(24, dtype=bool) if libres is None else np.asarray(libres, dtype=bool)
        w = np.broadcast_to(1.0 / np.asarray(sigma, dtype=np.float64), (V, 2, n)).copy()
        if visibles is not None:
            w[~np.asarray(visibles)] = 0.0
        self.placa, self.params, self.w, self.m = placa, params, w, 24 + 6 * V
        self.gl = int(2 * np.count_nonzero(w)) - (int(self.libres.sum()) + 6 * V + 3 * n - 7)
        self._filas = [
            (v, k, *self._derivadas(P, pose, params, k)) for v, pose in enumerate(poses) for k in (0, 1)
        ]
        m, N = self.m, self.m + 3 * n + 7
        M = np.zeros((N, N))
        diagonal = m + np.arange(3 * n).reshape(n, 3)
        for v, k, Jc, Jp, Jb in self._filas:
            cols = np.r_[0:24, 24 + 6 * v : 30 + 6 * v]
            J, B = (np.concatenate([Jc, Jp], axis=-1) * w[v, k, :, None, None], Jb * w[v, k, :, None, None])
            M[np.ix_(cols, cols)] += np.einsum("nij,nik->jk", J, J)
            M[m : m + 3 * n, cols] += np.einsum("nij,nik->njk", B, J).reshape(3 * n, -1)
            M[diagonal[:, :, None], diagonal[:, None, :]] += np.einsum("nij,nik->njk", B, B)
        # la semejanza de la placa no se puede estimar: traslación, giro y tamaño fijos
        Q = P - P.mean(axis=0)
        G = np.concatenate(
            [np.broadcast_to(np.eye(3)[:, None], (3, n, 3)), np.cross(np.eye(3)[:, None], Q[None]), Q[None]]
        )
        G = G / np.sqrt((G**2).sum(axis=(1, 2), keepdims=True))
        M[m + 3 * n :, m : m + 3 * n] = G.reshape(7, -1)
        M = np.tril(M) + np.tril(M, -1).T
        self._quedan = np.r_[self.libres, np.ones(N - 24, dtype=bool)]
        M = M[np.ix_(self._quedan, self._quedan)]
        d = np.sqrt(np.abs(np.diag(M)))
        d[d == 0] = 1.0
        self._inversa = np.linalg.inv(M / d / d[:, None]) / d / d[:, None]
        nl = int(self.libres.sum())
        self.cov = np.zeros((24, 24))
        C = self._inversa[:nl, :nl]
        self.cov[np.ix_(self.libres, self.libres)] = 0.5 * (C + C.T)

    @staticmethod
    def _derivadas(P, pose, params, k: int):
        """Derivadas de la proyección respecto a los 24, a la pose (giro a la izquierda y traslación) y a la placa."""
        R = rotation_matrix_ref(pose[0])
        RP = P @ R.T
        X = RP + np.ravel(pose[1])
        Jc = np.zeros((len(P), 2, 24))
        if k == 0:
            _, dX, Jc[..., :9], _ = project_jac_ref(X, params[:9])
        else:
            _, dX, Jc[..., 9:18], Jc[..., 18:] = project_jac_ref(X, params[9:18], params[18:21], params[21:])
        giro = np.cross(np.eye(3)[None], RP[:, None]).swapaxes(-1, -2)  # ∂(ω × RP)/∂ω
        return Jc, np.concatenate([dX @ giro, dX], axis=-1), dX @ R

    def respuesta(self, dx) -> tuple[np.ndarray, np.ndarray]:
        """Cambio de los 24 parámetros y de los centros usados con un error ``dx`` ``(vistas, 2, n, 2)`` en px."""
        n = self.w.shape[2]
        b = np.zeros(self.m + 3 * n + 7)
        for v, k, Jc, Jp, Jb in self._filas:
            w = self.w[v, k]
            y = np.where(w[:, None] > 0, dx[v][k], 0.0) * (w**2)[:, None]
            b[:24] += np.einsum("nij,ni->j", Jc, y)
            b[24 + 6 * v : 30 + 6 * v] += np.einsum("nij,ni->j", Jp, y)
            b[self.m : self.m + 3 * n] += np.einsum("nij,ni->nj", Jb, y).ravel()
        s = np.zeros(len(b))
        s[self._quedan] = self._inversa @ b[self._quedan]
        return s[:24], s[self.m : self.m + 3 * n].reshape(n, 3)

    def calibracion(self, dx) -> dict:
        """Claves del ``.npz`` de formato 2 que daría el ajuste, con la placa llevada al tamaño nominal."""
        dp, dP = self.respuesta(dx)
        estimada = self.placa.points.copy()
        estimada[USADOS] += dP
        s, R, t = semejanza(estimada[USADOS], PATRON.points[USADOS])
        params, cov = self.params + dp, self.cov.copy()
        params[21:] *= s
        cov[21:, :] *= s
        cov[:, 21:] *= s
        puntos = PATRON.points
        puntos[USADOS] = (s * estimada @ R.T + t)[USADOS]
        return claves_npz(params, cov, self.libres, puntos, self.gl)


def claves_npz(params, cov, libres, puntos, gl: int) -> dict:
    """Contenido de un ``.npz`` de formato 2 (``docs/api.md`` §5.2) con el modelo de distorsión completo."""
    nombres = ("mtx1", "dist1", "mtx2", "dist2", "R", "T")
    return dict(zip(nombres, unpack_camera_params(params), strict=True)) | {
        "image_size": np.array(SHAPE[::-1], dtype=np.int32),
        "format_version": np.asarray(2, dtype=np.int32),
        "image_set_sha256": np.asarray(hashlib.sha256(b"ajuste lineal de referencia").hexdigest()),
        "richelieu_version": np.asarray("ajuste lineal de richelieu_dic"),
        "camera_param_names": np.array(CAMERA_PARAM_NAMES),
        "camera_params": np.asarray(params, dtype=np.float64),
        "camera_cov": np.asarray(cov, dtype=np.float64),
        "camera_params_free": np.asarray(libres, dtype=bool),
        "camera_cov_dof": np.asarray(gl, dtype=np.int32),
        "scale_source": np.asarray("nominal_pattern"),
        "scale_u_rel": np.asarray(0.0),
        "distortion_model": np.asarray("k1k2p1p2k3"),
        "pattern_type": np.asarray("circles"),
        "pattern_size": np.array([PATRON.columns, PATRON.rows], dtype=np.int32),
        "pattern_used": USADOS,
        "board_nominal": PATRON.points.astype(np.float32),
        "board_points": np.asarray(puntos, dtype=np.float64),
        "eccentricity_corrected": np.asarray(True),
        "camera_model": np.asarray("DMK 38UX541"),
        "lens_model": np.asarray("35 mm"),
    }


# --------------------------------------------------------------------------- conjuntos
def _proyecciones(placa: Plate, params, poses, shape=SHAPE) -> list[list]:
    """``PlateView`` de cada vista y cámara."""
    return [[project_plate(placa, *gen._pose_in_camera(params, p, k), shape) for k in (1, 2)] for p in poses]


def verdad_de(placa: Plate, params, poses, semilla: int) -> dict:
    return plate_series_truth(placa, params, poses, SHAPE, DMK, Lens(), seed=semilla)


def centros_con_ruido(verdad: dict, n: int = REALIZACIONES, sigma: float = SIGMA_PX) -> np.ndarray:
    """``(n, vistas, 2, 357, 2)`` px: centroides más ruido gaussiano; ``NaN`` en los círculos no vistos enteros.

    Cada realización tiene su propia semilla: no cambia al pedir más.
    """
    camaras = [[v[f"camera{k}"] for k in (1, 2)] for v in verdad["views"]]
    x = np.array([[c["centroids"] for c in v] for v in camaras])
    x[~np.array([[c["visible"] for c in v] for v in camaras])] = np.nan
    semillas = [np.random.SeedSequence(verdad["seed"], spawn_key=(i,)) for i in range(n)]
    return np.stack([x + np.random.default_rng(s).normal(0.0, sigma, x.shape) for s in semillas])


def escribir_tiff(ruta: Path, imagen) -> None:
    """Como las DMK: Mono16, LZW, big-endian y los 12 bit en los bits altos (D-064)."""
    tifffile.imwrite(ruta, np.asarray(imagen) << 4, byteorder=">", compression="lzw", metadata=None)


def _escribir_par(carpeta: Path, placa: Plate, params, pose, semilla: int, vista: int, shape=SHAPE) -> dict:
    """Escribe el par ``vista`` y devuelve la huella de cada imagen (de sus píxeles, no del fichero)."""
    huellas = {}
    pares = render_plate_pair(placa, params, pose, shape, DMK, Lens(), seed=semilla, view=vista)
    for k, im in enumerate(pares, 1):
        ruta = carpeta / f"camera{k}image{vista}.tiff"
        escribir_tiff(ruta, im)
        huellas[ruta.name] = image_sha256(im)
    return huellas


def _tarea(args) -> tuple[str, dict]:
    nombre, *resto = args
    return nombre, _escribir_par(*resto)


def _huella(ruta: Path) -> str:
    return image_sha256(load_camera_tiff(ruta)[0])


def generar(salida: Path = DATOS, conjuntos=tuple(CONJUNTOS), procesos: int = 4) -> dict:
    """Escribe los conjuntos y devuelve su inventario."""
    tareas, inventario = [], {"semilla": SEMILLA, "conjuntos": {}}
    for i, (nombre, (tipo, distorsion)) in enumerate(CONJUNTOS.items()):
        semilla = SEMILLA + i  # la de cada conjunto no depende de cuáles se piden
        P, params = placa(tipo), par(DISTORSIONES[distorsion])
        poses = vistas(params)
        if nombre in conjuntos:
            carpeta = salida / nombre
            carpeta.mkdir(parents=True, exist_ok=True)
            _escribir_json(carpeta / "verdad.json", verdad_de(P, params, poses, semilla))
            inventario["conjuntos"][nombre] = {}
            tareas += [(nombre, carpeta, P, params, p, semilla, v) for v, p in enumerate(poses)]
    with ProcessPoolExecutor(procesos) as ex:
        for nombre, huellas in ex.map(_tarea, tareas):
            inventario["conjuntos"][nombre] |= huellas

    params = par(DISTORSIONES["cinco"])
    verdad = verdad_de(placa("real"), params, vistas(params), SEMILLA + len(CONJUNTOS))
    carpeta = salida / CENTROS
    carpeta.mkdir(parents=True, exist_ok=True)
    _escribir_json(carpeta / "verdad.json", verdad)
    x = centros_con_ruido(verdad)
    np.savez(
        carpeta / "centros.npz",
        centers=x,
        sigma=SIGMA_PX,
        board_nominal=PATRON.points,
        diameters=PATRON.diameters,
        pattern_used=USADOS,
        image_size=np.array(SHAPE[::-1], dtype=np.int32),
    )
    inventario["conjuntos"][CENTROS] = {"centros.npz": _huella_centros(x)}
    return inventario


def _huella_centros(x) -> str:
    return hashlib.sha256(np.ascontiguousarray(x, dtype="<f8").tobytes()).hexdigest()


def comprobar(salida: Path, inventario: dict, procesos: int = 4) -> list[str]:
    """Relee los ficheros y devuelve los que faltan o no coinciden con el inventario."""
    malos, rutas, huellas = [], [], []
    for nombre, ficheros in inventario["conjuntos"].items():
        for fichero, huella in ficheros.items():
            ruta = salida / nombre / fichero
            if not ruta.is_file():
                malos.append(f"{nombre}/{fichero}: falta")
            elif fichero.endswith(".npz"):
                with np.load(ruta) as d:
                    if _huella_centros(d["centers"]) != huella:
                        malos.append(f"{nombre}/{fichero}: distinto")
            else:
                rutas.append(ruta)
                huellas.append(huella)
    if procesos > 1:
        with ProcessPoolExecutor(procesos) as ex:
            leidas = list(ex.map(_huella, rutas))
    else:
        leidas = [_huella(r) for r in rutas]
    for ruta, leida, huella in zip(rutas, leidas, huellas, strict=True):
        if leida != huella:
            malos.append(f"{ruta.parent.name}/{ruta.name}: distinto")
    return malos


def _escribir_json(ruta: Path, datos: dict) -> None:
    ruta.write_text(json.dumps(datos, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")


# --------------------------------------------------------------------------- A-3 y A-4
def _ajuste_en_la_placa(puntos, indices, valores) -> np.ndarray:
    """Valores suaves en la placa, medidos en ``indices``, en todos los círculos: polinomio de grado 2."""
    x, y = (puntos[:, :2] / CENTRO[:2] - 1.0).T
    Q = np.c_[np.ones(len(x)), x, y, x * x, x * y, y * y]
    if len(indices) < 3 * Q.shape[1]:
        raise ValueError(f"hacen falta al menos {3 * Q.shape[1]} círculos; hay {len(indices)}")
    valores = np.array(valores)
    ajuste = Q @ np.linalg.lstsq(Q[indices], valores, rcond=None)[0]
    return np.clip(ajuste, valores.min(axis=0), valores.max(axis=0))


def _desenfoque(placa: Plate, cam, optica: Lens, i: int) -> tuple[float, np.ndarray]:
    """En un círculo: menor σ posible de su centro con el ruido de la cámara (límite de información), y cuánto lo
    mueve que el desenfoque varíe dentro de él. En px."""
    varianza = partial(gen._variance, DMK, optica)
    p, radio = placa.points[i], placa.diameters[i] / 2.0
    ventana = gen._circle_darkness(p, radio, *cam, varianza)
    contraste = gen.WHITE - gen.BLACK
    gy, gx = np.gradient(ventana[2] * contraste)
    var = (DMK.noise_std_dn(np.clip(gen.WHITE - contraste * ventana[2], 0.0, None)) / 4095.0) ** 2
    F = np.array(
        [[(gx * gx / var).sum(), (gx * gy / var).sum()], [(gx * gy / var).sum(), (gy * gy / var).sum()]]
    )
    Z = p @ rotation_matrix_ref(cam[1])[2] + np.ravel(cam[2])[2]
    a, b = _ventana_comun(gen._circle_darkness(p, radio, *cam, partial(_constante, varianza(Z))), ventana)
    hy, hx = np.gradient(a)
    d = np.linalg.lstsq(np.c_[hx.ravel(), hy.ravel()], (a - b).ravel(), rcond=None)[0]
    return float(np.sqrt(np.trace(np.linalg.inv(F)) / 2.0)), d


def efecto(inclinacion: float, muestreo: int = 8, n: int = VISTAS) -> dict:
    """Incertidumbres y sesgos previstos con ``n`` vistas y una inclinación máxima, con la placa nominal."""
    P, params, optica = Plate.from_pattern(), par(), Lens()
    poses = vistas(params, inclinacion, n)
    vistas_ = _proyecciones(P, params, poses)
    visibles = np.array([[v.visible[USADOS] for v in par_] for par_ in vistas_])
    excentricidad = np.array([[(v.centroids - v.centers)[USADOS] for v in par_] for par_ in vistas_])
    indices = np.flatnonzero(USADOS)[::muestreo]
    limite, movido = np.empty(visibles.shape), np.empty(excentricidad.shape)
    for v, pose in enumerate(poses):
        for k in (0, 1):
            cam = gen._pose_in_camera(params, pose, k + 1)
            s, d = zip(*(_desenfoque(P, cam, optica, i) for i in indices), strict=True)
            limite[v, k] = _ajuste_en_la_placa(P.points, indices, s)[USADOS]
            movido[v, k] = _ajuste_en_la_placa(P.points, indices, d)[USADOS]
    # σ del detector: 0,02 px en el círculo más nítido y mayor en los demás, en proporción a su límite
    sigma = SIGMA_PX * limite / limite[visibles].min()
    igual = AjusteLineal(P, params, poses, visibles=visibles)
    segun = AjusteLineal(P, params, poses, visibles=visibles, sigma=sigma)

    A, B = longitudes(params)
    e = (B - A) / np.linalg.norm(B - A, axis=1)[:, None] ** 2
    dif = triangulation_jac_ref(B, params)[1] - triangulation_jac_ref(A, params)[1]
    J = 1e6 * np.einsum("ni,nij->nj", e, dif)
    dp = igual.respuesta(excentricidad)[0]
    profundidad = np.concatenate([v.depth[v.visible] for par_ in vistas_ for v in par_])
    return {
        "inclinacion": inclinacion,
        "circulos_vistos": float(visibles.mean()),
        "desenfoque_px": float(optica.blur_diameter(profundidad).max()),
        "limite_centro_px": [float(limite[visibles].min()), float(limite[visibles].max())],
        "u_focal_px": [float(np.sqrt(a.cov[0, 0])) for a in (igual, segun)],
        "u_longitud_ppm": [
            float(np.sqrt(np.einsum("ni,ij,nj->n", J, a.cov, J)).max()) for a in (igual, segun)
        ],
        "excentricidad_px": float(np.hypot(*excentricidad[visibles].T).max()),
        "sesgo_excentricidad_ppm": float(np.abs(J @ dp).max()),
        "sesgo_excentricidad_u": float(np.abs(dp / np.sqrt(np.diag(igual.cov))).max()),
        "movido_desenfoque_px": float(np.hypot(*movido[visibles].T).max()),
        "sesgo_desenfoque_ppm": float(np.abs(J @ igual.respuesta(movido)[0]).max()),
    }


def efectos(inclinaciones=(10.0, 15.0, 20.0, 30.0), procesos: int = 4) -> dict:
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")  # lo heredan los procesos
    with ProcessPoolExecutor(procesos) as ex:
        casos = list(ex.map(efecto, inclinaciones))
    return {"campana": "T-08: A-3 y A-4", "sigma_px": SIGMA_PX, "commit": _git(), "casos": casos}


# --------------------------------------------------------------------------- consola
def tabla_efectos(res: dict) -> str:
    filas = [
        "| Inclinación (°) | Desenfoque (px) | u(f) (px) | u(L) (ppm) | Excentricidad (px) | Sesgo (ppm) | Sesgo (u) |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for c in res["casos"]:
        filas.append(
            f"| {c['inclinacion']:.0f} | {c['desenfoque_px']:.1f} | {c['u_focal_px'][1]:.3f} "
            f"| {c['u_longitud_ppm'][1]:.1f} | {c['excentricidad_px']:.4f} | {c['sesgo_excentricidad_ppm']:.1f} "
            f"| {c['sesgo_excentricidad_u']:.1f} |"
        )
    return "\n".join(filas)


def tabla_evaluacion(serie: dict, resultados: list[dict]) -> str:
    filas = [f"Calibraciones: {serie['calibraciones']}"]
    if not serie["suficientes_para_c4"]:
        filas[0] += f" (C-4 pide ≥ {REALIZACIONES} para la covarianza)"
    filas.append(f"Error de longitud máximo: {serie['longitud_max_ppm']:.1f} ppm (límite, {LIMITE_PPM:.0f})")
    if serie["normalizado"] is not None:
        a, b = serie["intervalo"]
        filas.append(
            f"Error normalizado: {serie['normalizado']:.1f}, con intervalo del 95 % [{a:.1f}; {b:.1f}]"
        )
    fijados = sorted({n for r in resultados for n in r["fijados_con_error"]})
    if fijados:
        filas.append(f"Parámetros fijados que no son los verdaderos: {', '.join(fijados)}")
    if len(resultados) == 1:
        r = resultados[0]
        filas += ["", "| Parámetro | Error | u (1σ) |", "| --- | --- | --- |"]
        filas += [
            f"| {n} | {r['error'][n]:.3g} | {'—' if r['u'] is None else format(r['u'][n], '.3g')} |"
            for n in CAMERA_PARAM_NAMES
        ]
    return "\n".join([*filas, "", *serie["motivos"], f"Cumple: {'sí' if serie['cumple'] else 'NO'}"])


def main(argv=None) -> int:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ordenes = ap.add_subparsers(dest="orden", required=True)
    g = ordenes.add_parser("generar", help="escribe los conjuntos")
    g.add_argument("--out", type=Path, default=DATOS)
    g.add_argument(
        "--conjunto", choices=tuple(CONJUNTOS), action="append", help="solo este; se puede repetir"
    )
    g.add_argument(
        "--inventario", type=Path, help="por defecto, el de git si se comprueba y <out>/ si se genera"
    )
    g.add_argument("--comprobar", action="store_true", help="no genera: relee y compara las huellas")
    g.add_argument("--procesos", type=int, default=4)
    e = ordenes.add_parser("evaluar", help="juzga una o varias calibraciones")
    e.add_argument("npz", type=Path, nargs="+", help="ficheros .npz, o carpetas que los contienen")
    e.add_argument("--verdad", type=Path, required=True)
    e.add_argument("--json", type=Path, help="guarda aquí el resultado completo")
    f = ordenes.add_parser("efectos", help="A-3 y A-4")
    f.add_argument("--out", type=Path, default=RAIZ / "salida" / "t08")
    args = ap.parse_args(argv)
    t0 = time.perf_counter()

    if args.orden == "generar":
        if args.comprobar:
            inventario = json.loads((args.inventario or INVENTARIO).read_text(encoding="utf-8"))
            malos = comprobar(args.out, inventario, args.procesos)
            print("\n".join(malos) or "Todos los ficheros coinciden con el inventario")
            print(f"Tiempo: {time.perf_counter() - t0:.0f} s")
            return int(bool(malos))
        inventario = generar(args.out, args.conjunto or tuple(CONJUNTOS), args.procesos)
        destino = args.inventario or args.out / "inventario.json"
        _escribir_json(destino, inventario)
        print(f"Conjuntos en {args.out}; huellas en {destino} ({time.perf_counter() - t0:.0f} s)")
        return 0

    if args.orden == "evaluar":
        verdad = json.loads(args.verdad.read_text(encoding="utf-8"))
        rutas = [r for p in args.npz for r in (sorted(p.glob("*.npz")) if p.is_dir() else [p])]
        resultados = [evaluar(load_calibration(r), verdad) for r in rutas]
        serie = evaluar_serie(resultados)
        print(tabla_evaluacion(serie, resultados))
        if args.json:
            _escribir_json(
                args.json, {"serie": serie, "ficheros": [str(r) for r in rutas], "casos": resultados}
            )
        return int(not serie["cumple"])

    res = efectos()
    args.out.mkdir(parents=True, exist_ok=True)
    _escribir_json(args.out / "efectos.json", res)
    print(f"Tiempo: {time.perf_counter() - t0:.0f} s · commit {res['commit']}\n")
    print(tabla_efectos(res))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
