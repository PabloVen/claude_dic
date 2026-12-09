"""Interpolación B-spline cúbica y quíntica con prefiltrado (referencia NumPy).

Especificación de la versión C++ (T-05): el núcleo se valida contra estas funciones (D-002).
Diseño en el Anexo A.2 de ``docs/plan_etapa2.md``, D-038 y D-039.

- Coeficientes por prefiltrado recursivo separable (causal y anticausal), primero a lo largo de
  las filas de la matriz (eje 0, ``y``) y después de las columnas (eje 1, ``x``).
- Borde en espejo de muestra entera (``d c b | a b c d | c b a``), como ``mode="mirror"`` de SciPy.
- Inicialización causal: suma truncada de ``K = ceil(ln(1e-16) / ln|z|)`` términos si la señal
  tiene más de ``K`` muestras; si no, la fórmula exacta del espejo (D-039).
- Coordenadas (D-016): ``x`` = columna, ``y`` = fila; el centro del píxel ``(r, c)`` está en
  ``(x = c, y = r)``. Dominio de evaluación ``0 <= x <= W - 1``, ``0 <= y <= H - 1``; fuera de él,
  o con coordenadas no finitas, el resultado es ``NaN`` (no se extrapola).
"""

from __future__ import annotations

import math

import numpy as np

__all__ = ["bspline_prefilter_ref", "bspline_value_grad_ref", "bspline_value_ref"]

DEGREES = (3, 5)

# Polos del prefiltro (Unser, 1999). Forma cerrada para tener precisión completa en float64.
_POLES = {
    3: (math.sqrt(3.0) - 2.0,),
    5: (
        math.sqrt(135.0 / 2.0 - math.sqrt(17745.0 / 4.0)) + math.sqrt(105.0 / 4.0) - 13.0 / 2.0,
        math.sqrt(135.0 / 2.0 + math.sqrt(17745.0 / 4.0)) - math.sqrt(105.0 / 4.0) - 13.0 / 2.0,
    ),
}

_TOLERANCE = 1e-16  # horizonte de la inicialización causal truncada

# Número de puntos evaluados por bloque (limita la memoria de la evaluación vectorizada).
_CHUNK = 1 << 16


def _horizon(z: float) -> int:
    """Número de términos de la inicialización causal truncada."""
    return math.ceil(math.log(_TOLERANCE) / math.log(abs(z)))


def _check_degree(degree: int) -> int:
    if isinstance(degree, bool) or degree not in DEGREES:
        raise ValueError(f"grado no admitido: {degree!r} (solo {DEGREES})")
    return int(degree)


def _check_shape(shape: tuple[int, ...], degree: int, what: str) -> None:
    if len(shape) != 2:
        raise ValueError(f"{what} debe ser 2D; tiene forma {shape}")
    if min(shape) < degree + 1:
        raise ValueError(
            f"{what} de forma {shape} es menor que el soporte del spline de grado {degree} "
            f"({degree + 1} muestras por eje)"
        )


def _filter_axis0(c: np.ndarray, z: float) -> None:
    """Filtro recursivo de un polo a lo largo del eje 0, en el sitio (``c`` en float64)."""
    n = c.shape[0]
    k_max = _horizon(z)
    # Inicialización causal en espejo.
    if n > k_max:
        acc = c[0].copy()
        zk = z
        for k in range(1, k_max):
            acc += zk * c[k]
            zk *= z
    else:
        zn1 = z ** (n - 1)
        acc = c[0] + zn1 * c[n - 1]
        zi = z
        for i in range(1, n - 1):
            acc += zi * (c[i] + zn1 * c[n - 1 - i])
            zi *= z
        acc /= 1.0 - zn1 * zn1
    c[0] = acc
    # Recursión causal.
    for k in range(1, n):
        c[k] += z * c[k - 1]
    # Inicialización y recursión anticausal en espejo.
    c[n - 1] = (z / (z * z - 1.0)) * (c[n - 1] + z * c[n - 2])
    for k in range(n - 2, -1, -1):
        c[k] = z * (c[k + 1] - c[k])


def _prefilter_axis0(c: np.ndarray, degree: int) -> None:
    poles = _POLES[degree]
    gain = 1.0
    for z in poles:
        gain *= (1.0 - z) * (1.0 - 1.0 / z)
    c *= gain
    for z in poles:
        _filter_axis0(c, z)


def bspline_prefilter_ref(image: np.ndarray, degree: int = 3) -> np.ndarray:
    """Coeficientes B-spline de una imagen 2D (referencia NumPy).

    ``image``: array 2D de cualquier tipo numérico real; se convierte a ``float64`` sin reescalar.
    Devuelve un array ``float64`` de la misma forma. ``ValueError`` si el grado no es 3 o 5, si la
    imagen no es 2D, tiene valores no finitos o algún lado menor que ``degree + 1``.
    """
    degree = _check_degree(degree)
    img = np.asarray(image)
    if img.dtype.kind not in "biuf":
        raise ValueError(f"tipo de imagen no admitido: {img.dtype}")
    _check_shape(img.shape, degree, "la imagen")
    c = np.array(img, dtype=np.float64, order="C", copy=True)
    if not np.all(np.isfinite(c)):
        raise ValueError("la imagen tiene valores no finitos (NaN o inf)")
    _prefilter_axis0(c, degree)  # a lo largo de y
    ct = np.ascontiguousarray(c.T)
    _prefilter_axis0(ct, degree)  # a lo largo de x
    return np.ascontiguousarray(ct.T)


def _beta(t: np.ndarray, degree: int) -> np.ndarray:
    """B-spline centrada de grado 3 o 5."""
    a = np.abs(t)
    if degree == 3:
        return np.where(a < 1.0, 2.0 / 3.0 - a * a + 0.5 * a**3, np.where(a < 2.0, (2.0 - a) ** 3 / 6.0, 0.0))
    p1 = 11.0 / 20.0 - a**2 / 2.0 + a**4 / 4.0 - a**5 / 12.0
    p2 = 17.0 / 40.0 + 5.0 * a / 8.0 - 7.0 * a**2 / 4.0 + 5.0 * a**3 / 4.0 - 3.0 * a**4 / 8.0 + a**5 / 24.0
    p3 = (3.0 - a) ** 5 / 120.0
    return np.where(a < 1.0, p1, np.where(a < 2.0, p2, np.where(a < 3.0, p3, 0.0)))


def _dbeta(t: np.ndarray, degree: int) -> np.ndarray:
    """Derivada de la B-spline centrada de grado 3 o 5."""
    a = np.abs(t)
    s = np.sign(t)
    if degree == 3:
        d = np.where(a < 1.0, -2.0 * a + 1.5 * a * a, np.where(a < 2.0, -0.5 * (2.0 - a) ** 2, 0.0))
        return s * d
    p1 = -a + a**3 - 5.0 * a**4 / 12.0
    p2 = 5.0 / 8.0 - 7.0 * a / 2.0 + 15.0 * a**2 / 4.0 - 3.0 * a**3 / 2.0 + 5.0 * a**4 / 24.0
    p3 = -((3.0 - a) ** 4) / 24.0
    return s * np.where(a < 1.0, p1, np.where(a < 2.0, p2, np.where(a < 3.0, p3, 0.0)))


def _mirror_index(j: np.ndarray, n: int) -> np.ndarray:
    """Índice reflejado en espejo de muestra entera (periodo ``2n - 2``)."""
    period = 2 * n - 2
    m = np.abs(j) % period
    return np.where(m >= n, period - m, m)


def _evaluate(coeffs, x, y, degree: int, grad: bool):
    degree = _check_degree(degree)
    c = np.asarray(coeffs, dtype=np.float64)
    _check_shape(c.shape, degree, "la matriz de coeficientes")
    h, w = c.shape
    xb, yb = np.broadcast_arrays(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))
    shape = xb.shape
    xf = xb.ravel()
    yf = yb.ravel()
    with np.errstate(invalid="ignore"):
        valid = np.isfinite(xf) & np.isfinite(yf) & (xf >= 0) & (xf <= w - 1) & (yf >= 0) & (yf <= h - 1)

    f = np.full(xf.shape, np.nan)
    fx = np.full(xf.shape, np.nan) if grad else None
    fy = np.full(xf.shape, np.nan) if grad else None

    idx = np.flatnonzero(valid)
    offsets = np.arange(degree + 1)
    half = (degree - 1) // 2
    for start in range(0, idx.size, _CHUNK):
        sel = idx[start : start + _CHUNK]
        xs = xf[sel]
        ys = yf[sel]
        jx = (np.floor(xs).astype(np.int64) - half)[:, None] + offsets  # (P, n+1) nodos en x
        jy = (np.floor(ys).astype(np.int64) - half)[:, None] + offsets  # (P, n+1) nodos en y
        tx = xs[:, None] - jx
        ty = ys[:, None] - jy
        vals = c[_mirror_index(jy, h)[:, :, None], _mirror_index(jx, w)[:, None, :]]  # (P, fila, columna)
        bx = _beta(tx, degree)
        by = _beta(ty, degree)
        f[sel] = np.einsum("pa,pab,pb->p", by, vals, bx)
        if grad:
            fx[sel] = np.einsum("pa,pab,pb->p", by, vals, _dbeta(tx, degree))
            fy[sel] = np.einsum("pa,pab,pb->p", _dbeta(ty, degree), vals, bx)

    if grad:
        return f.reshape(shape), fx.reshape(shape), fy.reshape(shape)
    return f.reshape(shape)


def bspline_value_ref(coeffs: np.ndarray, x, y, degree: int = 3) -> np.ndarray:
    """Valor del spline en ``(x, y)`` (referencia NumPy).

    ``coeffs``: salida de :func:`bspline_prefilter_ref` con el mismo ``degree``. ``x`` (columna) e
    ``y`` (fila) se difunden entre sí; el resultado tiene la forma difundida. Fuera del dominio
    ``[0, W-1] × [0, H-1]`` o con coordenadas no finitas devuelve ``NaN``.
    """
    return _evaluate(coeffs, x, y, degree, grad=False)


def bspline_value_grad_ref(
    coeffs: np.ndarray, x, y, degree: int = 3
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Valor y gradiente ``(f, ∂f/∂x, ∂f/∂y)`` del spline en ``(x, y)`` (referencia NumPy).

    Mismas reglas que :func:`bspline_value_ref`; el gradiente está en DN/px.
    """
    return _evaluate(coeffs, x, y, degree, grad=True)
