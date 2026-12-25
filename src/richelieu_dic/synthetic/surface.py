"""Superficie con speckle vista por una cámara (etapa 3, T-14, D-079).

La vista es una ``Deformation``: lleva las coordenadas de la superficie a los píxeles de la imagen. Así, el speckle
se define una vez sobre la superficie, ``render_image`` da la imagen de cada cámara sin interpolar, y la
correspondencia exacta entre dos imágenes es ``vista2.forward(*vista1.inverse(x, y))``.

No incluye desenfoque por profundidad, brillos ni sombras: la intensidad de cada punto es la misma en las dos cámaras.
"""

from __future__ import annotations

import numpy as np

from ..stereo.geometry import project_jac_ref, project_ref, rotation_matrix_ref, undistort_ref
from .deformation import Deformation


class SurfaceView(Deformation):
    """Superficie ``Z = ½·(κx·X² + κy·Y²)``, en mm y en su propio marco, vista por una cámara.

    Coordenadas de referencia: ``(X, Y)/scale``, para que el speckle se defina en unidades de ≈ 1 px. Coordenadas
    deformadas: píxeles de la imagen, con distorsión, menos ``origin``.

    ``intrinsics``: los 9 de una cámara, en el orden de ``stereo.project_ref``. Pose: ``X_c = R(rvec)·X + T``, con Z de la
    superficie alejándose de la cámara. ``scale``: mm por unidad de referencia. ``curvature``: ``(κx, κy)`` en 1/mm;
    con valores positivos la superficie es convexa hacia la cámara y en el origen su radio es ``1/κ``. ``origin``:
    píxel del sensor que es el (0, 0) de la imagen, para generar solo una ventana.

    ``ValueError`` si un punto está detrás de la cámara, si la superficie se ve por detrás o si un píxel no la ve.
    """

    def __init__(self, intrinsics, rvec, T, scale: float, curvature=(0.0, 0.0), origin=(0.0, 0.0)):
        shapes = {"intrinsics": 9, "rvec": 3, "T": 3, "curvature": 2, "origin": 2}
        values = (intrinsics, rvec, T, curvature, origin)
        for (name, n), value in zip(shapes.items(), values, strict=True):
            a = np.array(value, dtype=np.float64).ravel()
            if a.shape != (n,) or not np.all(np.isfinite(a)):
                raise ValueError(f"{name} debe tener {n} valores finitos")
            a.setflags(write=False)
            setattr(self, name, a)
        self.scale = float(scale)
        if not (np.isfinite(self.scale) and self.scale > 0):
            raise ValueError(f"scale debe ser finito y positivo; es {scale}")
        self._R = rotation_matrix_ref(self.rvec)
        self._camera = -self._R.T @ self.T  # centro de la cámara en el marco de la superficie

    def points(self, X, Y) -> np.ndarray:
        """Puntos ``(..., 3)`` de la superficie, en mm y en su marco."""
        a, b = np.broadcast_arrays(np.asarray(X, dtype=np.float64), np.asarray(Y, dtype=np.float64))
        a, b = a * self.scale, b * self.scale
        return np.stack([a, b, 0.5 * (self.curvature[0] * a * a + self.curvature[1] * b * b)], axis=-1)

    def camera_points(self, X, Y) -> np.ndarray:
        """Puntos ``(..., 3)`` de la superficie, en mm y en el marco de la cámara."""
        return self.points(X, Y) @ self._R.T + self.T

    def _check_facing(self, P) -> None:
        normal = np.stack([self.curvature[0] * P[..., 0], self.curvature[1] * P[..., 1]], axis=-1)
        to_camera = self._camera - P
        facing = (normal * to_camera[..., :2]).sum(axis=-1) - to_camera[..., 2]
        if not np.all(facing > 0):
            raise ValueError("la superficie se ve por detrás en algún punto")

    def forward(self, X, Y) -> tuple[np.ndarray, np.ndarray]:
        P = self.points(X, Y)
        self._check_facing(P)
        x = project_ref(P, self.intrinsics, self.rvec, self.T) - self.origin
        if not np.all(np.isfinite(x)):
            raise ValueError("un punto está detrás de la cámara o fuera del modelo de distorsión")
        return x[..., 0], x[..., 1]

    def displacement(self, X, Y) -> tuple[np.ndarray, np.ndarray]:
        x, y = self.forward(X, Y)
        return x - X, y - Y

    def grad(self, X, Y) -> np.ndarray:
        P = self.points(X, Y)
        self._check_facing(P)
        dx = project_jac_ref(P, self.intrinsics, self.rvec, self.T)[1]
        slope = dx[..., 2:] * (self.curvature * P[..., :2])[..., None, :]
        return self.scale * (dx[..., :2] + slope) - np.eye(2)

    def inverse(self, x, y, tol: float = 1e-10, max_iter: int = 50) -> tuple[np.ndarray, np.ndarray]:
        """Corte del rayo de cada píxel con la superficie. Es exacto: ``tol`` y ``max_iter`` no se usan."""
        x, y = np.broadcast_arrays(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))
        n = undistort_ref(np.stack([x, y], axis=-1) + self.origin, self.intrinsics)
        d = np.concatenate([n, np.ones(n.shape[:-1] + (1,))], axis=-1) @ self._R
        o, k = self._camera, self.curvature
        # ½κ·(o + λd)² − (o + λd)_z = a·λ² + b·λ + c; la cara vista es la raíz con derivada negativa
        a = 0.5 * (k[0] * d[..., 0] ** 2 + k[1] * d[..., 1] ** 2)
        b = k[0] * o[0] * d[..., 0] + k[1] * o[1] * d[..., 1] - d[..., 2]
        c = 0.5 * (k[0] * o[0] ** 2 + k[1] * o[1] ** 2) - o[2]
        with np.errstate(invalid="ignore", divide="ignore"):
            lam = 2.0 * c / (np.sqrt(b * b - 4.0 * a * c) - b)
        if not np.all(np.isfinite(lam) & (lam > 0)):
            raise ValueError("un píxel no ve la cara de delante de la superficie")
        return (o[0] + lam * d[..., 0]) / self.scale, (o[1] + lam * d[..., 1]) / self.scale

    def max_stretch(self, domain=None) -> float:
        """Mayor estiramiento en una malla de ``domain``, con un 2 % de holgura."""
        if domain is None:
            raise ValueError("SurfaceView necesita domain para acotar el estiramiento")
        X, Y = np.meshgrid(np.linspace(*domain[:2], 17), np.linspace(*domain[2:], 17))
        return float(1.02 * np.linalg.svd(self.grad(X, Y) + np.eye(2), compute_uv=False).max())

    def describe(self) -> dict:
        arrays = {k: getattr(self, k).tolist() for k in ("intrinsics", "rvec", "T", "curvature", "origin")}
        return {"type": "SurfaceView", "scale": self.scale, **arrays}
