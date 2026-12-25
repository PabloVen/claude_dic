"""Campos de desplazamiento analíticos con su gradiente exacto.

Convenciones
------------
* Coordenadas en píxeles: ``x`` = columna, ``y`` = fila; el centro del píxel (fila r, columna c)
  está en (x=c, y=r).
* Descripción lagrangiana: ``u(X)`` es el desplazamiento del punto material que en la imagen
  de referencia está en ``X``. La posición deformada es ``x = X + u(X)``.
* ``grad(X)`` devuelve el gradiente de desplazamiento H = du/dX con forma (..., 2, 2):
  H[..., 0, 0] = dux/dX, H[..., 0, 1] = dux/dY, H[..., 1, 0] = duy/dX, H[..., 1, 1] = duy/dY.
  El gradiente de deformación es F = I + H.
* ``hess(X)`` devuelve las segundas derivadas con forma (..., 2, 2, 2):
  S[..., i, j, k] = d²u_i/(dX_j dX_k), simétrica en (j, k). La usa ``dic2d.params_from_deformation``
  para la verdad de referencia de segundo orden (D-032).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np


class Deformation:
    """Clase base. Las subclases implementan ``displacement`` y ``grad``."""

    def displacement(self, X: np.ndarray, Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        raise NotImplementedError

    def grad(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def hess(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        """Segundas derivadas del desplazamiento, forma (..., 2, 2, 2)."""
        raise NotImplementedError

    def describe(self) -> dict:
        """Descripción serializable (JSON) para guardar con la verdad de referencia."""
        raise NotImplementedError

    def max_stretch(self, domain=None) -> float:
        """Cota superior del estiramiento local (para dimensionar ventanas de render).

        ``domain = (x0, x1, y0, y1)``: rectángulo de referencia en el que vale la cota. Las clases con una cota
        global lo ignoran; ``Quadratic`` lo necesita (D-048).
        """
        return 1.0

    # -- utilidades -----------------------------------------------------------------
    def forward(self, X: np.ndarray, Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        ux, uy = self.displacement(X, Y)
        return X + ux, Y + uy

    def inverse(
        self, x: np.ndarray, y: np.ndarray, tol: float = 1e-10, max_iter: int = 50
    ) -> tuple[np.ndarray, np.ndarray]:
        """Resuelve X + u(X) = x por Newton. Lanza RuntimeError si no converge."""
        x = np.asarray(x, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        ux, uy = self.displacement(x, y)
        X, Y = x - ux, y - uy  # estimación inicial (exacta para traslación)
        for _ in range(max_iter):
            ux, uy = self.displacement(X, Y)
            rx, ry = X + ux - x, Y + uy - y
            if max(np.max(np.abs(rx), initial=0.0), np.max(np.abs(ry), initial=0.0)) < tol:
                return X, Y
            H = self.grad(X, Y)
            a = 1.0 + H[..., 0, 0]
            b = H[..., 0, 1]
            c = H[..., 1, 0]
            d = 1.0 + H[..., 1, 1]
            det = a * d - b * c
            if np.any(det <= 0.0):
                raise RuntimeError("deformación no invertible (det F <= 0)")
            X = X - (d * rx - b * ry) / det
            Y = Y - (-c * rx + a * ry) / det
        raise RuntimeError(f"la inversión de la deformación no converge (tol={tol})")

    def __add__(self, other: Deformation) -> Superposition:
        return Superposition([self, other])


# ---------------------------------------------------------------------------------------
@dataclass
class Translation(Deformation):
    """Traslación rígida u = (ux, uy) en píxeles."""

    ux: float = 0.0
    uy: float = 0.0

    def displacement(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.full_like(X, self.ux), np.full_like(X, self.uy)

    def grad(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.zeros(X.shape + (2, 2))

    def hess(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.zeros(X.shape + (2, 2, 2))

    def describe(self):
        return {"type": "Translation", "ux": self.ux, "uy": self.uy}


@dataclass
class Affine(Deformation):
    """Transformación homogénea: x = c + F (X - c) + t.

    Cubre deformación homogénea, rotación rígida y sus combinaciones.
    """

    F: np.ndarray = field(default_factory=lambda: np.eye(2))
    center: Sequence[float] = (0.0, 0.0)
    t: Sequence[float] = (0.0, 0.0)

    def __post_init__(self):
        self.F = np.asarray(self.F, dtype=np.float64).reshape(2, 2)
        if np.linalg.det(self.F) <= 0:
            raise ValueError("det F debe ser positivo")

    @classmethod
    def from_strain(
        cls,
        exx: float = 0.0,
        eyy: float = 0.0,
        exy: float = 0.0,
        rotation: float = 0.0,
        center=(0.0, 0.0),
        t=(0.0, 0.0),
    ) -> Affine:
        """F = R U, con U = I + eps (deformación ingenieril simétrica, exy = gamma/2).

        ``rotation`` en radianes (D-018); positivo gira de +x hacia +y (horario en pantalla).
        """
        U = np.array([[1.0 + exx, exy], [exy, 1.0 + eyy]])
        th = float(rotation)
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        return cls(F=R @ U, center=center, t=t)

    @classmethod
    def rotation(cls, angle: float, center=(0.0, 0.0)) -> Affine:
        """Rotación rígida de ``angle`` radianes alrededor de ``center``."""
        return cls.from_strain(rotation=angle, center=center)

    def displacement(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        Y = np.asarray(Y, dtype=np.float64)
        cx, cy = self.center
        dX, dY = X - cx, Y - cy
        H = self.F - np.eye(2)
        ux = H[0, 0] * dX + H[0, 1] * dY + self.t[0]
        uy = H[1, 0] * dX + H[1, 1] * dY + self.t[1]
        return ux, uy

    def grad(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.broadcast_to(self.F - np.eye(2), X.shape + (2, 2)).copy()

    def hess(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.zeros(X.shape + (2, 2, 2))

    def inverse(self, x, y, tol: float = 1e-10, max_iter: int = 50):
        x = np.asarray(x, dtype=np.float64)
        y = np.asarray(y, dtype=np.float64)
        Finv = np.linalg.inv(self.F)
        cx, cy = self.center
        dx, dy = x - cx - self.t[0], y - cy - self.t[1]
        return cx + Finv[0, 0] * dx + Finv[0, 1] * dy, cy + Finv[1, 0] * dx + Finv[1, 1] * dy

    def max_stretch(self, domain=None):
        return float(np.linalg.svd(self.F, compute_uv=False).max())

    def describe(self):
        return {
            "type": "Affine",
            "F": self.F.tolist(),
            "center": list(map(float, self.center)),
            "t": list(map(float, self.t)),
        }


@dataclass
class Sinusoidal(Deformation):
    """u_c = A sin(2 pi s / lambda + phi), con c la componente y s la coordenada de variación.

    Útil para medir la resolución espacial (función de transferencia) del DIC.
    """

    amplitude: float = 0.1
    wavelength: float = 50.0
    component: str = "x"  # componente desplazada: "x" o "y"
    along: str = "x"  # coordenada a lo largo de la que varía: "x" o "y"
    phase: float = 0.0

    def __post_init__(self):
        if self.component not in ("x", "y") or self.along not in ("x", "y"):
            raise ValueError("component y along deben ser 'x' o 'y'")
        if self.wavelength <= 0:
            raise ValueError("wavelength debe ser positiva")

    def _s(self, X, Y):
        return np.asarray(X if self.along == "x" else Y, dtype=np.float64)

    def displacement(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        k = 2.0 * np.pi / self.wavelength
        val = self.amplitude * np.sin(k * self._s(X, Y) + self.phase)
        zero = np.zeros_like(X)
        return (val, zero) if self.component == "x" else (zero, val)

    def grad(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        k = 2.0 * np.pi / self.wavelength
        dval = self.amplitude * k * np.cos(k * self._s(X, Y) + self.phase)
        H = np.zeros(X.shape + (2, 2))
        H[..., 0 if self.component == "x" else 1, 0 if self.along == "x" else 1] = dval
        return H

    def hess(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        k = 2.0 * np.pi / self.wavelength
        d2 = -self.amplitude * k * k * np.sin(k * self._s(X, Y) + self.phase)
        S = np.zeros(X.shape + (2, 2, 2))
        j = 0 if self.along == "x" else 1
        S[..., 0 if self.component == "x" else 1, j, j] = d2
        return S

    def max_stretch(self, domain=None):
        return 1.0 + abs(self.amplitude) * 2.0 * np.pi / self.wavelength

    def describe(self):
        return {
            "type": "Sinusoidal",
            "amplitude": self.amplitude,
            "wavelength": self.wavelength,
            "component": self.component,
            "along": self.along,
            "phase": self.phase,
        }


@dataclass
class Superposition(Deformation):
    """Suma de campos de desplazamiento: u = sum_i u_i(X) (todos evaluados en X)."""

    parts: list = field(default_factory=list)

    def displacement(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        ux = np.zeros_like(X)
        uy = np.zeros_like(X)
        for p in self.parts:
            a, b = p.displacement(X, Y)
            ux = ux + a
            uy = uy + b
        return ux, uy

    def grad(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        H = np.zeros(X.shape + (2, 2))
        for p in self.parts:
            H = H + p.grad(X, Y)
        return H

    def hess(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        S = np.zeros(X.shape + (2, 2, 2))
        for p in self.parts:
            S = S + p.hess(X, Y)
        return S

    def max_stretch(self, domain=None):
        return 1.0 + sum(max(p.max_stretch(domain) - 1.0, 0.0) for p in self.parts)

    def describe(self):
        return {"type": "Superposition", "parts": [p.describe() for p in self.parts]}

    def __add__(self, other):
        return Superposition(self.parts + [other])


@dataclass
class Quadratic(Deformation):
    """Desplazamiento polinómico de segundo orden alrededor de ``center`` (D-048).

    ``p`` son los 12 coeficientes en el orden de DE-3 (D-032), ``(u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy,
    vxy)``: el valor y las derivadas verdaderas en ``center``. Con ``Δ = X − center``::

        u(X) = u + ux ΔX + uy ΔY + ½ uxx ΔX² + ½ uyy ΔY² + uxy ΔX ΔY    (y lo mismo con v)

    ``inverse`` es el Newton de la clase base. ``max_stretch`` necesita el dominio: fuera de una región acotada
    el estiramiento no tiene cota.
    """

    p: Sequence[float] = field(default_factory=lambda: np.zeros(12))
    center: Sequence[float] = (0.0, 0.0)

    def __post_init__(self):
        p = np.array(self.p, dtype=np.float64).ravel()
        if p.size != 12 or not np.all(np.isfinite(p)):
            raise ValueError("p debe tener 12 coeficientes finitos (orden de DE-3)")
        c = np.array(self.center, dtype=np.float64).ravel()
        if c.size != 2 or not np.all(np.isfinite(c)):
            raise ValueError("center debe ser un par de valores finitos")
        if (1.0 + p[2]) * (1.0 + p[5]) - p[3] * p[4] <= 0.0:
            raise ValueError("det F debe ser positivo en center")
        self.p = p
        self.center = (float(c[0]), float(c[1]))

    def _delta(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        Y = np.asarray(Y, dtype=np.float64)
        return X - self.center[0], Y - self.center[1]

    def displacement(self, X, Y):
        dX, dY = self._delta(X, Y)
        p = self.p
        ux = p[0] + p[2] * dX + p[3] * dY + 0.5 * p[6] * dX * dX + 0.5 * p[7] * dY * dY + p[10] * dX * dY
        uy = p[1] + p[4] * dX + p[5] * dY + 0.5 * p[8] * dX * dX + 0.5 * p[9] * dY * dY + p[11] * dX * dY
        return ux, uy

    def grad(self, X, Y):
        dX, dY = np.broadcast_arrays(*self._delta(X, Y))
        p = self.p
        H = np.empty(dX.shape + (2, 2))
        H[..., 0, 0] = p[2] + p[6] * dX + p[10] * dY
        H[..., 0, 1] = p[3] + p[7] * dY + p[10] * dX
        H[..., 1, 0] = p[4] + p[8] * dX + p[11] * dY
        H[..., 1, 1] = p[5] + p[9] * dY + p[11] * dX
        return H

    def hess(self, X, Y):
        shape = np.broadcast(*self._delta(X, Y)).shape
        p = self.p
        S = np.array([[[p[6], p[10]], [p[10], p[7]]], [[p[8], p[11]], [p[11], p[9]]]])
        return np.broadcast_to(S, shape + (2, 2, 2)).copy()

    def max_stretch(self, domain=None):
        """Máximo exacto de σ_max(I + H) en el rectángulo ``domain`` (en una esquina: σ_max es convexa en X)."""
        if domain is None:
            raise ValueError("Quadratic.max_stretch necesita el dominio (x0, x1, y0, y1)")
        x0, x1, y0, y1 = map(float, domain)
        X = np.array([x0, x1, x0, x1])
        Y = np.array([y0, y0, y1, y1])
        F = np.eye(2) + self.grad(X, Y)
        return float(np.linalg.svd(F, compute_uv=False).max())

    def describe(self):
        return {"type": "Quadratic", "p": self.p.tolist(), "center": list(self.center)}


# ---------------------------------------------------------------------------------------
def deformation_from_dict(d: dict) -> Deformation:
    """Reconstruye una deformación a partir de ``describe()``."""
    t = d["type"]
    if t == "Translation":
        return Translation(d["ux"], d["uy"])
    if t == "Affine":
        return Affine(F=np.array(d["F"]), center=d["center"], t=d["t"])
    if t == "Quadratic":
        return Quadratic(p=d["p"], center=d["center"])
    if t == "Sinusoidal":
        return Sinusoidal(**{k: v for k, v in d.items() if k != "type"})
    if t == "Superposition":
        return Superposition([deformation_from_dict(p) for p in d["parts"]])
    if t == "SurfaceView":
        from .surface import SurfaceView  # surface importa este módulo

        return SurfaceView(**{k: v for k, v in d.items() if k != "type"})
    raise ValueError(f"tipo de deformación desconocido: {t}")


def strain_tensors(H: np.ndarray) -> dict[str, np.ndarray]:
    """Tensores de deformación 2D a partir del gradiente de desplazamiento H (..., 2, 2).

    Devuelve ``green_lagrange`` E = (F^T F - I)/2, ``hencky`` = ln(U) = ln(F^T F)/2 y
    ``engineering`` eps = (H + H^T)/2 (pequeñas deformaciones). Forma (..., 2, 2).
    """
    H = np.asarray(H, dtype=np.float64)
    F = H + np.eye(2)
    C = np.einsum("...ki,...kj->...ij", F, F)
    E = 0.5 * (C - np.eye(2))
    w, V = np.linalg.eigh(C)
    hencky = np.einsum("...ik,...k,...jk->...ij", V, 0.5 * np.log(w), V)
    eng = 0.5 * (H + np.swapaxes(H, -1, -2))
    return {"green_lagrange": E, "hencky": hencky, "engineering": eng}
