"""Calidad del speckle: gradiente medio de intensidad (MIG; T-17, R-S5, D-052).

Definición de Pan, Lu y Xie, *Opt. Lasers Eng.* 48 (2010) 469–477, ec. 5: ``δ_f = Σ|∇f| / (W·H)``, con
``|∇f| = √(f_x² + f_y²)``; derivadas por diferencias centrales, uno de los dos operadores que nombra el artículo.
"""

from __future__ import annotations

import numpy as np

IMAGE_DTYPES = (np.uint8, np.uint16, np.float32, np.float64)


def mig(image, roi=None) -> float:
    """Gradiente medio de intensidad de ``image``, en DN/px (D-052).

    ``f_x = (f[i, j+1] − f[i, j−1])/2`` y ``f_y = (f[i+1, j] − f[i−1, j])/2``; media de ``√(f_x² + f_y²)`` sobre los
    píxeles interiores (sin el borde de 1 px). Con ``roi`` (máscara ``bool`` de la forma de la imagen) solo cuentan
    los píxeles que están dentro con sus cuatro vecinos, para que el borde de la ROI con el fondo no infle el valor.
    Imágenes ``uint8``, ``uint16``, ``float32`` o ``float64`` (a ``float64`` sin reescalar).
    """
    a = np.asarray(image)
    if a.dtype.type not in IMAGE_DTYPES:
        raise TypeError(f"image debe ser uint8, uint16, float32 o float64; es {a.dtype}")
    if a.ndim != 2:
        raise ValueError(f"image debe ser 2D; tiene {a.ndim} dimensiones")
    if a.shape[0] < 3 or a.shape[1] < 3:
        raise ValueError(f"image debe medir al menos 3 × 3 px; mide {a.shape}")
    f = a.astype(np.float64)
    if not np.all(np.isfinite(f)):
        raise ValueError("image tiene valores no finitos")
    fx = (f[1:-1, 2:] - f[1:-1, :-2]) / 2.0
    fy = (f[2:, 1:-1] - f[:-2, 1:-1]) / 2.0
    g = np.hypot(fx, fy)
    if roi is None:
        return float(g.mean())
    m = np.asarray(roi)
    if m.dtype != np.bool_ or m.shape != f.shape:
        raise ValueError(f"roi debe ser una máscara booleana de forma {f.shape}")
    dentro = m[1:-1, 1:-1] & m[1:-1, 2:] & m[1:-1, :-2] & m[2:, 1:-1] & m[:-2, 1:-1]
    if not dentro.any():
        raise ValueError("la ROI no tiene ningún píxel con sus cuatro vecinos dentro")
    return float(g[dentro].mean())


def mig_12bit(value: float, bit_depth: int) -> float:
    """MIG de una imagen de ``bit_depth`` bit expresado en DN de 12 bit: ``value·4095/(2^bit_depth − 1)``."""
    if (
        isinstance(bit_depth, bool)
        or not isinstance(bit_depth, (int, np.integer))
        or not 1 <= bit_depth <= 16
    ):
        raise ValueError(f"bit_depth debe ser un entero en [1, 16]; es {bit_depth!r}")
    return float(value) * 4095.0 / (2 ** int(bit_depth) - 1)
