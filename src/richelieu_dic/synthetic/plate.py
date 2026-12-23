"""Imágenes sintéticas de la placa de círculos vista por las dos cámaras (etapa 3, T-07, D-077).

Cada círculo se integra por su contorno, sin malla de subpíxeles. Con ``k`` = área del píxel ⊗ desenfoque
gaussiano, que es separable, y ``K`` su primitiva, la oscuridad del píxel ``(px, py)`` es (Green)::

    D = ∬ k(x − px)·k(y − py) dx dy = ∮ K(x − px)·k(y − py) dy

El contorno se proyecta con el modelo de cámara completo. La suma sobre puntos equiespaciados de una curva
cerrada y suave converge exponencialmente: con el paso elegido, el error es el de redondeo.

En una placa inclinada, el desenfoque cambia también dentro de cada círculo: ``σ²(x) = σ² + f(x)``, con ``f``
lineal. Como ``∂k/∂σ² = ½∇²k`` y ``∇²f = 0``, su efecto a primer orden es otra integral de contorno::

    ½ ∬ f ∇²k dx dy = ½ ∮ (f ∇k − k ∇f)·n ds

Simplificaciones: desenfoque gaussiano, luz uniforme, fondo blanco sin fin (sin bordes de la placa, flecha ni
texto) y cámara lineal.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from functools import partial

import numpy as np
from scipy.special import ndtr

from ..stereo.geometry import (
    CAMERA_PARAM_NAMES,
    project_jac_ref,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
)
from ..stereo.pattern import CirclePattern
from .camera import Camera

CONTOUR_POINTS = 64  # por círculo, para la verdad; mínimo para el render
STEP_PER_SIGMA = 0.6  # paso del contorno / σ del desenfoque: error relativo ≈ exp(−2π²/0,6²)
TAIL_SIGMAS = 6.0  # alcance del desenfoque
NOISE_ROWS = 256  # filas por bloque al añadir el ruido: limita la memoria
WHITE, BLACK = 0.58, 0.07  # fracción del pozo lleno: ≈ 2615 y 527 DN con las DMK (D-065, D-072)


@dataclass(frozen=True)
class Lens:
    """Óptica, para el desenfoque según la profundidad; por defecto, el montaje de D-072. Longitudes en mm."""

    focal_length: float = 35.0
    f_number: float = 8.0
    focus_distance: float = 1000.0
    pixel_size: float = 0.00274

    def __post_init__(self):
        if not all(np.isfinite(v) and v > 0 for v in asdict(self).values()):
            raise ValueError("los datos de la óptica deben ser finitos y positivos")
        if self.focus_distance <= self.focal_length:
            raise ValueError("focus_distance debe ser mayor que focal_length")

    def blur_diameter(self, depth) -> np.ndarray:
        """Diámetro del círculo de confusión, en px, a la profundidad ``depth`` (mm)."""
        Z = np.asarray(depth, dtype=np.float64)
        f, s = self.focal_length, self.focus_distance
        return f / self.f_number * f / (s - f) * np.abs(Z - s) / Z / self.pixel_size


@dataclass(frozen=True, eq=False)
class Plate:
    """Placa real: centros ``(n, 3)`` en el marco del patrón y diámetros ``(n,)``, en mm.

    Cada círculo está en su propio plano paralelo a ``Z = 0``.
    """

    points: np.ndarray
    diameters: np.ndarray

    def __post_init__(self):
        points = np.array(self.points, dtype=np.float64)
        diameters = np.array(self.diameters, dtype=np.float64)
        if points.ndim != 2 or points.shape[1] != 3 or diameters.shape != (len(points),) or not len(points):
            raise ValueError(
                f"points debe ser (n, 3) y diameters (n,); son {points.shape} y {diameters.shape}"
            )
        if not (np.all(np.isfinite(points)) and np.all(np.isfinite(diameters)) and np.all(diameters > 0)):
            raise ValueError("points debe ser finito y diameters, finito y positivo")
        for name, a in (("points", points), ("diameters", diameters)):
            a.setflags(write=False)
            object.__setattr__(self, name, a)

    @classmethod
    def from_pattern(
        cls,
        pattern: CirclePattern | None = None,
        *,
        scale=(0.0, 0.0),
        arrow: float = 0.0,
        position_sigma: float = 0.0,
        rng=None,
    ) -> Plate:
        """Placa nominal con errores de fabricación.

        ``scale``: alargamiento relativo en X y en Y. ``arrow``: flecha, en mm; el centro queda a
        ``Z = arrow`` y las esquinas a 0, con forma de paraboloide. ``position_sigma``: σ del error de
        posición en X y en Y, en mm; pide ``rng`` (semilla o generador).
        """
        pattern = pattern or CirclePattern()
        X = pattern.points
        half = X[:, :2].max(axis=0) / 2.0
        r2 = ((X[:, :2] - half) ** 2).sum(axis=1) / (half @ half)
        X[:, :2] *= 1.0 + np.asarray(scale, dtype=np.float64)
        X[:, 2] = arrow * (1.0 - r2)
        if position_sigma:
            if rng is None:
                raise ValueError("position_sigma necesita rng: una semilla o un generador")
            X[:, :2] += np.random.default_rng(rng).normal(0.0, position_sigma, (len(X), 2))
        return cls(X, pattern.diameters)


@dataclass(frozen=True, eq=False)
class PlateView:
    """Verdad de una vista. Los puntos de imagen, en px, con distorsión (D-016)."""

    centers: np.ndarray  # (n, 2): proyección del centro de cada círculo
    centroids: np.ndarray  # (n, 2): centroide de su imagen, que es lo que ve un detector
    depth: np.ndarray  # (n,): Z en la cámara, mm
    visible: np.ndarray  # (n,) bool: el círculo entero cae en la imagen


def _contour(point, radius, intrinsics, rvec, T, n: int) -> tuple[np.ndarray, np.ndarray]:
    """``n`` puntos ``(n, 2)`` del contorno proyectado y su derivada por el paso, ``dx = x'(θ)·2π/n``."""
    a = 2.0 * np.pi * np.arange(n) / n
    c, s = radius * np.cos(a), radius * np.sin(a)
    X = np.stack([point[0] + c, point[1] + s, np.full(n, point[2])], axis=-1)
    x, dx_dX, _, _ = project_jac_ref(X, intrinsics, rvec, T)
    if not np.all(np.isfinite(x)):
        raise ValueError(
            "un círculo no se puede proyectar: está detrás de la cámara o fuera del modelo de distorsión"
        )
    dx = (-s[:, None] * dx_dX[..., 0] + c[:, None] * dx_dX[..., 1]) * (2.0 * np.pi / n)
    if x[:, 0] @ dx[:, 1] - x[:, 0].mean() * dx[:, 1].sum() <= 0:
        raise ValueError("la placa se ve por detrás")
    return x, dx


def _centroid(x, dx) -> np.ndarray:
    """Centroide del interior de un contorno cerrado (Green)."""
    m = x.mean(axis=0)
    u, v = (x - m).T
    area = 0.5 * (u @ dx[:, 1] - v @ dx[:, 0])
    return m + np.array([(u * u) @ dx[:, 1], -(v * v) @ dx[:, 0]]) / (2.0 * area)


def project_plate(plate: Plate, intrinsics, rvec, T, shape: tuple[int, int]) -> PlateView:
    """Verdad de la placa vista por una cámara; ``shape`` = ``(alto, ancho)``. Pose: ``X_c = R(rvec)·X + T``.

    ``ValueError`` si la placa se ve por detrás o algún círculo no se puede proyectar, aunque quede fuera
    de la imagen.
    """
    h, w = shape
    n = len(plate.points)
    centroids, visible = np.empty((n, 2)), np.empty(n, dtype=bool)
    for i, (p, d) in enumerate(zip(plate.points, plate.diameters, strict=True)):
        x, dx = _contour(p, d / 2.0, intrinsics, rvec, T, CONTOUR_POINTS)
        centroids[i] = _centroid(x, dx)
        visible[i] = np.all(x >= -0.5) and np.all(x <= [w - 0.5, h - 0.5])
    depth = plate.points @ rotation_matrix_ref(rvec)[2] + np.ravel(T)[2]
    return PlateView(project_ref(plate.points, intrinsics, rvec, T), centroids, depth, visible)


def _pixel_kernel(t, sigma) -> np.ndarray:
    """``k(t)``: caja de 1 px ⊗ gaussiana de ``sigma``."""
    return ndtr((t + 0.5) / sigma) - ndtr((t - 0.5) / sigma)


def _pixel_primitive(t, sigma) -> np.ndarray:
    """``K(t) = ∫ k``, de −∞ a ``t``."""

    def g(z):  # primitiva de ndtr
        return z * ndtr(z) + np.exp(-0.5 * z * z) / np.sqrt(2.0 * np.pi)

    return sigma * (g((t + 0.5) / sigma) - g((t - 0.5) / sigma))


def _pixel_slope(t, sigma) -> np.ndarray:
    """``k'(t)``."""
    a, b = (t + 0.5) / sigma, (t - 0.5) / sigma
    return (np.exp(-0.5 * a * a) - np.exp(-0.5 * b * b)) / (np.sqrt(2.0 * np.pi) * sigma)


def _circle_darkness(point, radius, intrinsics, rvec, T, variance) -> tuple[int, int, np.ndarray]:
    """Ventana ``(fila, columna, D)`` con la fracción de cada píxel que cubre un círculo, ya desenfocada.

    ``variance``: función que da ``σ²`` (px²) a partir de la profundidad (mm).
    """
    R3, Tz = rotation_matrix_ref(rvec)[2], np.ravel(T)[2]
    x, _ = _contour(point, radius, intrinsics, rvec, T, CONTOUR_POINTS)
    a = 2.0 * np.pi * np.arange(CONTOUR_POINTS) / CONTOUR_POINTS
    depth = R3 @ point + Tz + radius * (R3[0] * np.cos(a) + R3[1] * np.sin(a))
    m = x.mean(axis=0)
    # σ² en el contorno, ajustada con un plano en la imagen
    v0, gx, gy = np.linalg.lstsq(np.c_[np.ones(len(x)), x - m], variance(depth), rcond=None)[0]
    sigma = np.sqrt(v0)

    length = np.linalg.norm(np.diff(x, axis=0, append=x[:1]), axis=1)
    n = max(CONTOUR_POINTS, int(np.ceil(CONTOUR_POINTS * length.max() / (STEP_PER_SIGMA * sigma))))
    x, dx = _contour(point, radius, intrinsics, rvec, T, n)
    pad = int(np.ceil(TAIL_SIGMAS * sigma)) + 1
    c0, r0 = np.floor(x.min(axis=0)).astype(int) - pad
    c1, r1 = np.ceil(x.max(axis=0)).astype(int) + pad
    tx, ty = x[:, 0] - np.arange(c0, c1 + 1)[:, None], x[:, 1] - np.arange(r0, r1 + 1)[:, None]
    kx, ky = _pixel_kernel(tx, sigma), _pixel_kernel(ty, sigma)
    dX, dY = dx.T  # n ds = (dY, −dX)
    f = (x - m) @ [gx, gy]
    along_x = _pixel_primitive(tx, sigma) * dY
    along_x += 0.5 * (_pixel_slope(tx, sigma) * (f * dY) - kx * (gx * dY - gy * dX))
    along_y = kx * (0.5 * f * dX)
    # einsum y no ``@``: BLAS cambia el último bit con el número de hilos
    D = np.einsum("ik,jk->ij", ky, along_x) - np.einsum("ik,jk->ij", _pixel_slope(ty, sigma), along_y)
    return r0, c0, D


def render_plate_irradiance(
    plate: Plate,
    intrinsics,
    rvec,
    T,
    shape: tuple[int, int],
    camera: Camera,
    lens: Lens | None = None,
    i_white: float = WHITE,
    i_black: float = BLACK,
) -> np.ndarray:
    """Imagen ideal sin ruido (fracción del pozo lleno, ``float64``) de una cámara.

    ``shape`` = ``(alto, ancho)``. El desenfoque es una gaussiana de ``σ² = psf_sigma² + (diámetro/4)²``: el
    segundo término es la varianza del círculo de confusión de ``lens`` a la profundidad de cada punto. Sin
    ``lens``, solo ``psf_sigma``. ``camera.supersample`` no se usa.
    """
    if not camera.psf_sigma > 0:
        raise ValueError("camera.psf_sigma debe ser positivo")
    h, w = shape
    depth = plate.points @ rotation_matrix_ref(rvec)[2] + np.ravel(T)[2]
    if np.any(depth <= 0):
        raise ValueError("la placa está detrás de la cámara")
    out = np.zeros((h, w))
    for p, d in zip(plate.points, plate.diameters, strict=True):
        r0, c0, D = _circle_darkness(p, d / 2.0, intrinsics, rvec, T, partial(_variance, camera, lens))
        top, left = max(-r0, 0), max(-c0, 0)
        D = D[top : max(h - r0, 0), left : max(w - c0, 0)]
        if D.size:
            r, c = r0 + top, c0 + left
            out[r : r + D.shape[0], c : c + D.shape[1]] += D
    out *= i_black - i_white
    out += i_white
    return out


def _variance(camera: Camera, lens: Lens | None, depth) -> np.ndarray:
    """``σ²`` del desenfoque, en px², a la profundidad ``depth``."""
    blur = lens.blur_diameter(depth) if lens is not None else np.zeros(np.shape(depth))
    return camera.psf_sigma**2 + (blur / 4.0) ** 2


def _pose_in_camera(params, pose, camera_index: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Intrínsecos y pose de la placa en la cámara 1 o 2, a partir de su pose ``(rvec, t)`` en la 1."""
    params = np.asarray(params, dtype=np.float64)
    if params.shape != (24,):
        raise ValueError(f"params debe tener forma (24,); tiene {params.shape}")
    rvec, t = (np.asarray(v, dtype=np.float64).ravel() for v in pose)
    if camera_index == 1:
        return params[:9], rvec, t
    R = rotation_matrix_ref(params[18:21])
    return params[9:18], rotation_vector_ref(R @ rotation_matrix_ref(rvec)), R @ t + params[21:]


def render_plate_pair(
    plate: Plate,
    params,
    pose,
    shape: tuple[int, int],
    camera: Camera,
    lens: Lens | None = None,
    *,
    seed: int,
    view: int = 0,
    noise: bool = True,
    i_white: float = WHITE,
    i_black: float = BLACK,
) -> tuple[np.ndarray, np.ndarray]:
    """Imágenes ``uint16`` de las cámaras 1 y 2.

    ``params`` ``(24,)``: el par, en el orden de ``CAMERA_PARAM_NAMES``. ``pose`` = ``(rvec, t)`` de la
    placa en la cámara 1. El ruido depende solo de ``seed``, de ``view`` y de la cámara: una vista no cambia
    si se alarga la serie.
    """
    images = []
    for k in (1, 2):
        ideal = render_plate_irradiance(
            plate, *_pose_in_camera(params, pose, k), shape, camera, lens, i_white, i_black
        )
        rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(view, k)))
        image = np.empty(ideal.shape, dtype=np.uint16)
        for r in range(0, len(ideal), NOISE_ROWS):
            image[r : r + NOISE_ROWS] = camera.digitize(ideal[r : r + NOISE_ROWS], rng=rng, noise=noise)
        images.append(image)
    return images[0], images[1]


def plate_series_truth(
    plate: Plate,
    params,
    poses,
    shape: tuple[int, int],
    camera: Camera,
    lens: Lens | None = None,
    *,
    seed: int,
    i_white: float = WHITE,
    i_black: float = BLACK,
) -> dict:
    """Verdad de una serie, en tipos de JSON: todo lo que hace falta para repetirla con ``render_plate_pair``.

    ``views[k]`` lleva la pose de la vista ``k`` y, en ``camera1`` y ``camera2``, los campos de ``PlateView``.
    """
    views = []
    for pose in poses:
        rvec, t = (np.asarray(v, dtype=np.float64).ravel() for v in pose)
        entry = {"rvec": rvec.tolist(), "t": t.tolist()}
        for k in (1, 2):
            v = project_plate(plate, *_pose_in_camera(params, pose, k), shape)
            entry[f"camera{k}"] = {name: a.tolist() for name, a in vars(v).items()}
        views.append(entry)
    return {
        "camera_param_names": list(CAMERA_PARAM_NAMES),
        "camera_params": np.asarray(params, dtype=np.float64).tolist(),
        "plate": {"points": plate.points.tolist(), "diameters": plate.diameters.tolist()},
        "image_shape": [int(n) for n in shape],
        "camera": camera.to_dict(),
        "lens": asdict(lens) if lens is not None else None,
        "i_white": float(i_white),
        "i_black": float(i_black),
        "seed": int(seed),
        "views": views,
    }
