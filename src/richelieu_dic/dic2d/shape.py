"""Funciones de forma del subset: referencia NumPy (T-07; D-032, Anexo A.1 y A.4 de ``plan_etapa2.md``).

Vector de parámetros (D-032), en px, px/px y px/px²::

    p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)

con ``Δ = X − X_c`` medido en la referencia desde el centro del subset y

    d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy      (d_y igual con v)

La posición deformada es ``x = X_c + Δ + d(Δ; p)``. El primer orden usa los 6 primeros elementos.

Composición (A.4): el warp se representa por una matriz que actúa sobre los monomios de Δ: ``(Δx, Δy, 1)`` en
primer orden (3 × 3, exacta) y ``(Δx², Δx·Δy, Δy², Δx, Δy, 1)`` en segundo (6 × 6). La de segundo orden **trunca**
los productos en grado 2: la composición exacta de dos warps cuadráticos es de grado 4. La actualización compuesta
inversa ``W(p) ∘ W(dp)⁻¹`` es ``M(p)·M(dp)⁻¹``. Su error (D-042) es proporcional al producto de las partes
cuadráticas de ``p`` y ``dp``: nulo si ``dp`` es de primer orden y nulo con ``dp = 0``, así que no cambia el punto
fijo del IC-GN.
"""

from __future__ import annotations

import numpy as np

ORDERS = (1, 2)
_N = {1: 6, 2: 12}
DET_MIN = 1e-12  # |det(I + ∇d)| mínimo para invertir M(dp)


def n_params(order: int) -> int:
    """Número de parámetros: 6 (primer orden) o 12 (segundo)."""
    return _N[_check_order(order)]


def _check_order(order) -> int:
    if isinstance(order, bool) or order not in ORDERS:
        raise ValueError(f"orden no admitido: {order!r} (solo {ORDERS})")
    return int(order)


def _params(p, order: int | None) -> tuple[np.ndarray, int]:
    """Valida ``p`` (último eje = parámetros) y devuelve ``(p, orden)``; el orden se deduce de la longitud."""
    p = np.asarray(p, dtype=np.float64)
    if p.ndim == 0:
        raise ValueError("p debe ser un vector de 6 o 12 parámetros")
    n = p.shape[-1]
    if order is None:
        order = {6: 1, 12: 2}.get(n)
        if order is None:
            raise ValueError(f"p debe tener 6 o 12 parámetros; tiene {n}")
    order = _check_order(order)
    if n != _N[order]:
        raise ValueError(f"orden {order} necesita {_N[order]} parámetros; p tiene {n}")
    return p, order


def displacement_ref(p, dx, dy, order: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Desplazamiento ``(d_x, d_y)`` del punto ``Δ = (dx, dy)`` del subset con los parámetros ``p`` (1D)."""
    p, order = _params(p, order)
    if p.ndim != 1:
        raise ValueError("p debe ser un vector 1D")
    dx = np.asarray(dx, dtype=np.float64)
    dy = np.asarray(dy, dtype=np.float64)
    u, v, ux, uy, vx, vy = p[:6]
    d_x = u + ux * dx + uy * dy
    d_y = v + vx * dx + vy * dy
    if order == 2:
        uxx, uyy, vxx, vyy, uxy, vxy = p[6:]
        dx2, dy2, dxy = dx * dx, dy * dy, dx * dy
        d_x = d_x + 0.5 * uxx * dx2 + 0.5 * uyy * dy2 + uxy * dxy
        d_y = d_y + 0.5 * vxx * dx2 + 0.5 * vyy * dy2 + vxy * dxy
    return d_x, d_y


def _rows(p: np.ndarray, order: int) -> tuple[np.ndarray, np.ndarray]:
    """Coeficientes de ``x' = Δx + d_x`` y ``y' = Δy + d_y`` sobre la base de monomios del orden."""
    u, v, ux, uy, vx, vy = p[:6]
    if order == 1:  # base (Δx, Δy, 1)
        return np.array([1.0 + ux, uy, u]), np.array([vx, 1.0 + vy, v])
    uxx, uyy, vxx, vyy, uxy, vxy = p[6:]
    # base (Δx², Δx·Δy, Δy², Δx, Δy, 1)
    a = np.array([0.5 * uxx, uxy, 0.5 * uyy, 1.0 + ux, uy, u])
    b = np.array([0.5 * vxx, vxy, 0.5 * vyy, vx, 1.0 + vy, v])
    return a, b


def _product2(c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Producto de dos polinomios de grado 2 en la base (Δx², Δx·Δy, Δy², Δx, Δy, 1), truncado en grado 2."""
    c20, c11, c02, c10, c01, c00 = c
    d20, d11, d02, d10, d01, d00 = d
    return np.array(
        [
            c10 * d10 + c20 * d00 + d20 * c00,
            c10 * d01 + c01 * d10 + c11 * d00 + d11 * c00,
            c01 * d01 + c02 * d00 + d02 * c00,
            c10 * d00 + d10 * c00,
            c01 * d00 + d01 * c00,
            c00 * d00,
        ]
    )


def warp_matrix_ref(p, order: int | None = None) -> np.ndarray:
    """Matriz del warp: 3 × 3 (primer orden, exacta) o 6 × 6 (segundo orden, truncada en grado 2).

    Fila ``k``: coeficientes del monomio ``k`` de la posición deformada ``(x', y') = Δ + d(Δ; p)`` sobre los
    monomios de Δ, en el orden ``(Δx, Δy, 1)`` o ``(Δx², Δx·Δy, Δy², Δx, Δy, 1)``.
    """
    p, order = _params(p, order)
    if p.ndim != 1:
        raise ValueError("p debe ser un vector 1D")
    a, b = _rows(p, order)
    if order == 1:
        return np.array([a, b, [0.0, 0.0, 1.0]])
    one = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    return np.array([_product2(a, a), _product2(a, b), _product2(b, b), a, b, one])


def params_from_matrix_ref(M, order: int) -> np.ndarray:
    """Parámetros a partir de la matriz del warp (filas de ``x'`` e ``y'``); inversa de ``warp_matrix_ref``."""
    order = _check_order(order)
    M = np.asarray(M, dtype=np.float64)
    size = 3 if order == 1 else 6
    if M.shape != (size, size):
        raise ValueError(f"la matriz de orden {order} debe ser {size} × {size}; tiene forma {M.shape}")
    if order == 1:
        a, b = M[0], M[1]
        return np.array([a[2], b[2], a[0] - 1.0, a[1], b[0], b[1] - 1.0])
    a, b = M[3], M[4]
    return np.array(
        [a[5], b[5], a[3] - 1.0, a[4], b[3], b[4] - 1.0, 2.0 * a[0], 2.0 * a[2], 2.0 * b[0], 2.0 * b[2], a[1], b[1]]
    )


def compose_inverse_update_ref(p, dp, order: int | None = None) -> np.ndarray:
    """Actualización compuesta inversa del IC-GN: ``W(p) ← W(p) ∘ W(dp)⁻¹``, es decir ``M(p)·M(dp)⁻¹``.

    En primer orden es exacta; en segundo, truncada en grado 2 (D-042). ``ValueError`` si ``W(dp)`` no es
    invertible (``|det(I + ∇d(0; dp))| ≤ 1e-12``; el determinante de ``M(dp)`` es una potencia de ese).
    """
    p, order = _params(p, order)
    dp, order_dp = _params(dp, None)
    if order_dp != order:
        raise ValueError(f"p y dp deben tener el mismo orden ({order} y {order_dp})")
    if p.ndim != 1 or dp.ndim != 1:
        raise ValueError("p y dp deben ser vectores 1D")
    det = (1.0 + dp[2]) * (1.0 + dp[5]) - dp[3] * dp[4]
    if not np.isfinite(det) or abs(det) <= DET_MIN:
        raise ValueError(f"W(dp) no es invertible (det = {det:g})")
    Mp = warp_matrix_ref(p, order)
    Mdp = warp_matrix_ref(dp, order)
    M = np.linalg.solve(Mdp.T, Mp.T).T  # M(p)·M(dp)⁻¹ sin formar la inversa
    return params_from_matrix_ref(M, order)


def params_from_deformation(deformation, X, Y, order: int) -> np.ndarray:
    """Parámetros exactos de una deformación del generador en los puntos de referencia ``(X, Y)``.

    Devuelve un array de forma ``X.shape + (6,)`` o ``+ (12,)``: ``(u, v)`` de ``displacement``, ``H`` de ``grad``
    (``p[2:6]`` en orden de filas) y, en segundo orden, las segundas derivadas de ``deformation.hess``.
    """
    order = _check_order(order)
    X, Y = np.broadcast_arrays(np.asarray(X, dtype=np.float64), np.asarray(Y, dtype=np.float64))
    u, v = deformation.displacement(X, Y)
    H = deformation.grad(X, Y)
    out = np.empty(X.shape + (_N[order],))
    out[..., 0] = u
    out[..., 1] = v
    out[..., 2] = H[..., 0, 0]
    out[..., 3] = H[..., 0, 1]
    out[..., 4] = H[..., 1, 0]
    out[..., 5] = H[..., 1, 1]
    if order == 2:
        S = deformation.hess(X, Y)  # S[..., i, j, k] = ∂²u_i/∂X_j∂X_k
        out[..., 6] = S[..., 0, 0, 0]
        out[..., 7] = S[..., 0, 1, 1]
        out[..., 8] = S[..., 1, 0, 0]
        out[..., 9] = S[..., 1, 1, 1]
        out[..., 10] = S[..., 0, 0, 1]
        out[..., 11] = S[..., 1, 0, 1]
    return out
