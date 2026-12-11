"""Gradiente de desplazamiento por ajuste de plano en ventanas de POI (T-16, D-051).

No es API (no se exporta desde ``dic2d``): la API de deformaciones es de la etapa 5, que puede usar esta función
como referencia ``_ref``. Sirve para medir el ruido y el sesgo de deformación de la etapa 2 (C-5).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from ..synthetic.deformation import strain_tensors
from .correlation import Dic2DResult, vsg


@dataclass
class PlaneFitGradient:
    """Gradiente ``H = ∂u/∂X`` por ajuste de plano, en el orden de la rejilla del resultado.

    ``H`` ``(N, 2, 2)`` = ``[[∂u/∂X, ∂u/∂Y], [∂v/∂X, ∂v/∂Y]]`` (adimensional), ``NaN`` donde la ventana no está
    completa; ``valid`` ``(N,)``. ``vsg_px = (window − 1)·step + subset``; ``vsg_mm`` con la escala dada o ``None``.
    """

    x: np.ndarray
    y: np.ndarray
    H: np.ndarray
    valid: np.ndarray
    grid_shape: tuple[int, int]
    window: int
    step: int
    subset: int
    vsg_px: int
    vsg_mm: float | None

    def tensors(self) -> dict[str, np.ndarray]:
        """``synthetic.strain_tensors(H)`` en los POI válidos; ``NaN`` en los demás. Forma ``(N, 2, 2)``."""
        out = {}
        sub = strain_tensors(self.H[self.valid])
        for k, t in sub.items():
            full = np.full(self.H.shape, np.nan)
            full[self.valid] = t
            out[k] = full
        return out


def _check(result, n_w, scale):
    if not isinstance(result, Dic2DResult):
        raise TypeError("result debe ser un Dic2DResult (dic2d.correlate)")
    if isinstance(n_w, bool) or not isinstance(n_w, (int, np.integer)) or n_w < 3 or n_w % 2 == 0:
        raise ValueError(f"n_w debe ser un entero impar ≥ 3; es {n_w!r}")
    if scale is not None and (isinstance(scale, bool) or not np.isfinite(scale) or scale <= 0):
        raise ValueError(f"scale (mm/px) debe ser finita y > 0; es {scale!r}")
    ny, nx = (int(v) for v in result.grid_shape)
    if n_w > min(ny, nx):
        raise ValueError(f"la ventana ({n_w}) es mayor que la rejilla ({ny} × {nx})")
    step = int(result.parameters["step"])
    x = np.asarray(result.x, dtype=np.float64)
    y = np.asarray(result.y, dtype=np.float64)
    if x.shape != (ny * nx,) or y.shape != (ny * nx,):
        raise ValueError("x e y no corresponden a grid_shape")
    X, Y = x.reshape(ny, nx), y.reshape(ny, nx)
    Xe = np.broadcast_to(X[0, 0] + step * np.arange(nx)[None, :], X.shape)
    Ye = np.broadcast_to(Y[0, 0] + step * np.arange(ny)[:, None], Y.shape)
    if not (np.array_equal(X, Xe) and np.array_equal(Y, Ye)):
        raise ValueError(f"la rejilla no es regular con paso {step} (x = x₀ + j·step, y = y₀ + i·step)")
    return int(n_w), (ny, nx), step


def plane_fit_gradient_ref(result: Dic2DResult, n_w: int, *, scale: float | None = None) -> PlaneFitGradient:
    """Gradiente por ajuste de plano a ``u`` y ``v`` en ventanas de ``n_w × n_w`` POI centradas en cada POI.

    Mínimos cuadrados de ``u ≈ a + b·(X − X_c) + c·(Y − Y_c)`` (y lo mismo con ``v``) con pesos uniformes. Un
    POI sin ventana completa (borde de ``(n_w − 1)/2`` POI, o algún POI de la ventana con ``status ≠ 0``) da
    ``NaN``. ``scale`` (mm/px) solo sirve para informar el VSG en mm. Ver D-051.
    """
    n, (ny, nx), step = _check(result, n_w, scale)
    c = n // 2
    d = (np.arange(n) - c) * float(step)
    DX, DY = np.meshgrid(d, d)
    A = np.column_stack([np.ones(n * n), DX.ravel(), DY.ravel()])
    P = np.linalg.pinv(A)  # (3, n²): la misma para todas las ventanas (rejilla regular)
    bad = np.asarray(result.status) != 0
    H = np.full((ny, nx, 2, 2), np.nan)
    for k, comp in enumerate((result.p[:, 0], result.p[:, 1])):
        g = np.where(bad, np.nan, np.asarray(comp, dtype=np.float64)).reshape(ny, nx)
        w = sliding_window_view(g, (n, n)).reshape(ny - n + 1, nx - n + 1, n * n)
        coef = w @ P.T  # (…, 3): a, ∂/∂X, ∂/∂Y
        H[c : ny - c, c : nx - c, k, 0] = coef[..., 1]
        H[c : ny - c, c : nx - c, k, 1] = coef[..., 2]
    H = H.reshape(ny * nx, 2, 2)
    valid = np.all(np.isfinite(H), axis=(1, 2))
    H[~valid] = np.nan
    subset = int(result.parameters["subset"])
    v = vsg(subset, step, n)
    return PlaneFitGradient(
        x=np.asarray(result.x, dtype=np.float64).copy(),
        y=np.asarray(result.y, dtype=np.float64).copy(),
        H=H,
        valid=valid,
        grid_shape=(ny, nx),
        window=n,
        step=step,
        subset=subset,
        vsg_px=v,
        vsg_mm=None if scale is None else v * float(scale),
    )
