"""IC-GN con ZNSSD: referencia NumPy (T-08; Anexo A.3–A.7 de ``plan_etapa2.md``, D-038, D-041 y D-043).

Para cada punto de interés (POI) ``X_c`` de la referencia, el subset son las posiciones ``X_c + Δ`` con ``Δ``
entero en ``[−M, M]²`` (``L = 2M + 1``). Se busca ``p`` que minimiza la ZNSSD entre ``f(X_c + Δ)`` y
``g(X_c + Δ + d(Δ; p))``, con ``f`` y ``g`` interpoladas con B-spline (T-04) y ``d`` la función de forma
de D-032 (T-07).

Gauss-Newton compuesto inverso (D-043, que afina A.3): una vez por POI se calculan ``f``, su gradiente y el
jacobiano ``J_i = ∇f_i·∂W/∂p`` en ``p = 0``; ``J`` se centra y se proyecta ortogonalmente a
``f̂ = (f − f̄)/Δf`` (derivada de la normalización de la ZNSSD), y ``H = JᵀJ`` se factoriza por Cholesky en
los parámetros escalados de la norma de A.5. En cada iteración, ``r = (f − f̄) − (Δf/Δg)(g − ḡ)``,
``Δp = −H⁻¹ Jᵀ r`` y ``W(p) ← W(p) ∘ W(Δp)⁻¹``. Así es el Gauss-Newton exacto de la ZNSSD y converge casi
cuadráticamente; con el jacobiano sin centrar ni proyectar (Pan et al., 2013) la convergencia es lineal.

Códigos de estado (A.7): ``0`` convergido · ``1`` sin converger en ``max_iter`` · ``2`` Hessiana singular ·
``3`` fuera de la imagen o a menos del margen de D-041 · ``4`` subset constante · ``7`` divergencia o valores
no finitos. El ``5`` (ZNCC bajo el umbral) y el ``6`` (no alcanzado) los asigna la correlación completa, no
esta función. Con estado distinto de 0, ``p``, ``znssd`` y ``sigma_formal`` son ``NaN``.

``fagn_ref`` (Gauss-Newton aditivo directo con el gradiente de la imagen deformada) es solo un oráculo para
los tests: no se exporta.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .interpolation import _check_degree, bspline_prefilter_ref, bspline_value_grad_ref, bspline_value_ref
from .shape import _check_order, compose_inverse_update_ref, displacement_ref, n_params

STATUS_CONVERGED = 0
STATUS_MAX_ITER = 1
STATUS_SINGULAR = 2
STATUS_OUTSIDE = 3
STATUS_CONSTANT = 4
STATUS_DIVERGED = 7

MARGIN = {3: 6, 5: 10}  # margen mínimo al borde de la imagen, px (D-041)
PIVOT_MIN = 1e-12  # pivote mínimo de Cholesky, relativo al mayor elemento diagonal (A.3, D-043)
CONSTANT_REL = 1e-10  # Δ ≤ CONSTANT_REL·√n·max(max|·|, 1): subset constante (D-043, provisional)


@dataclass(frozen=True)
class IcgnResult:
    """Resultado de :func:`icgn_ref` para N puntos."""

    p: np.ndarray  # (N, 6|12) float64
    znssd: np.ndarray  # (N,) float64
    iterations: np.ndarray  # (N,) int16
    status: np.ndarray  # (N,) uint8
    sigma_formal: np.ndarray  # (N, 6|12) float64


# -- utilidades ----------------------------------------------------------------------------------------------
def subset_offsets(subset: int) -> tuple[np.ndarray, np.ndarray]:
    """Desplazamientos ``(Δx, Δy)`` del subset, en orden de filas (fila = Δy), como vectores de ``L²``."""
    m = subset // 2
    o = np.arange(-m, m + 1, dtype=np.float64)
    dy, dx = np.meshgrid(o, o, indexing="ij")
    return dx.ravel(), dy.ravel()


def norm_scale(order: int, subset: int) -> np.ndarray:
    """Factores de la norma de A.5: ``1`` (u, v), ``M`` (primeras), ``M²/2`` (segundas puras), ``M²``
    (cruzadas)."""
    m = (subset - 1) / 2
    s = np.ones(n_params(order))
    s[2:6] = m
    if order == 2:
        s[6:10] = m * m / 2
        s[10:12] = m * m
    return s


def warp_jacobian(fx, fy, dx, dy, order: int) -> np.ndarray:
    """``∇f·∂W/∂p`` en ``p = 0`` (A.3), forma ``(n, 6|12)``."""
    cols = [fx, fy, fx * dx, fx * dy, fy * dx, fy * dy]
    if order == 2:
        cols += [
            0.5 * fx * dx * dx,
            0.5 * fx * dy * dy,
            0.5 * fy * dx * dx,
            0.5 * fy * dy * dy,
            fx * dx * dy,
            fy * dx * dy,
        ]
    return np.column_stack(cols)


def _centered(a: np.ndarray) -> tuple[np.ndarray, float]:
    """``(a − ā, ‖a − ā‖)`` con sumas compensadas."""
    c = a - math.fsum(a) / a.size
    return c, math.sqrt(math.fsum(c * c))


def _is_constant(a: np.ndarray, spread: float) -> bool:
    return not spread > CONSTANT_REL * math.sqrt(a.size) * max(float(np.max(np.abs(a))), 1.0)


def _inside(x: np.ndarray, y: np.ndarray, shape: tuple[int, int], margin: int) -> bool:
    h, w = shape
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        return False
    return bool(
        x.min() >= margin and y.min() >= margin and x.max() <= w - 1 - margin and y.max() <= h - 1 - margin
    )


class _Cholesky:
    """Cholesky de ``H`` en los parámetros escalados ``q = s·p``; ``ok = False`` si es singular (D-043)."""

    def __init__(self, H: np.ndarray, scale: np.ndarray):
        self.scale = scale
        A = H / np.outer(scale, scale)
        top = float(np.max(np.diag(A)))
        n = A.shape[0]
        L = np.zeros_like(A)
        self.ok = np.isfinite(top) and top > 0.0
        for k in range(n if self.ok else 0):
            pivot = A[k, k] - np.dot(L[k, :k], L[k, :k])
            if not pivot > PIVOT_MIN * top:
                self.ok = False
                break
            L[k, k] = math.sqrt(pivot)
            for i in range(k + 1, n):
                L[i, k] = (A[i, k] - np.dot(L[i, :k], L[k, :k])) / L[k, k]
        self.L = L

    def solve(self, b: np.ndarray) -> np.ndarray:
        """Resuelve ``H x = b``."""
        L = self.L
        n = b.size
        z = b / self.scale
        y = np.zeros(n)
        for i in range(n):
            y[i] = (z[i] - np.dot(L[i, :i], y[:i])) / L[i, i]
        x = np.zeros(n)
        for i in reversed(range(n)):
            x[i] = (y[i] - np.dot(L[i + 1 :, i], x[i + 1 :])) / L[i, i]
        return x / self.scale

    def inverse_diag(self) -> np.ndarray:
        n = self.L.shape[0]
        return np.array([self.solve(e)[k] for k, e in enumerate(np.eye(n))])


# -- validación ----------------------------------------------------------------------------------------------
def _check_args(ref, cur, x, y, p0, subset, order, degree, tol, max_iter):
    order = _check_order(order)
    degree = _check_degree(degree)
    if isinstance(subset, bool) or int(subset) != subset or subset < 5 or subset % 2 == 0:
        raise ValueError(f"el subset debe ser un entero impar ≥ 5; es {subset!r}")
    subset = int(subset)
    if not (np.isfinite(tol) and tol >= 0):
        raise ValueError(f"tol debe ser finito y ≥ 0; es {tol!r}")
    if isinstance(max_iter, bool) or int(max_iter) != max_iter or max_iter < 1:
        raise ValueError(f"max_iter debe ser un entero ≥ 1; es {max_iter!r}")
    ref = np.asarray(ref, dtype=np.float64)
    cur = np.asarray(cur, dtype=np.float64)
    if ref.ndim != 2 or ref.shape != cur.shape:
        raise ValueError(f"ref y cur deben ser imágenes 2D de la misma forma ({ref.shape} y {cur.shape})")
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    if x.ndim > 1 or y.ndim > 1:
        raise ValueError("x e y deben ser escalares o vectores 1D")
    x, y = np.broadcast_arrays(np.atleast_1d(x), np.atleast_1d(y))
    n = n_params(order)
    p0 = np.asarray(p0, dtype=np.float64)
    if p0.ndim not in (1, 2) or p0.shape[-1] != n:
        raise ValueError(f"p0 debe tener forma ({n},) o (N, {n}) para el orden {order}; tiene {p0.shape}")
    p0 = np.broadcast_to(p0, x.shape + (n,))
    return ref, cur, x, y, p0, subset, order, degree, float(tol), int(max_iter)


# -- IC-GN ---------------------------------------------------------------------------------------------------
def _icgn_point(cf, cg, shape, xc, yc, p0, subset, order, degree, tol, max_iter, nan_on_failure):
    n = n_params(order)
    nan = np.full(n, np.nan)
    p = np.array(p0, dtype=np.float64)

    def fail(status, it=0):
        return (nan if nan_on_failure else p.copy()), np.nan, it, status, nan

    margin = MARGIN[degree]
    dx, dy = subset_offsets(subset)
    xr, yr = xc + dx, yc + dy
    if not _inside(xr, yr, shape, margin):
        return fail(STATUS_OUTSIDE)
    f, fx, fy = bspline_value_grad_ref(cf, xr, yr, degree)
    fc, df = _centered(f)
    if _is_constant(f, df):
        return fail(STATUS_CONSTANT)
    scale = norm_scale(order, subset)
    J = warp_jacobian(fx, fy, dx, dy, order)
    J = J - J.mean(axis=0)
    fhat = fc / df
    J = J - np.outer(fhat, fhat @ J)  # D-043: derivada de la normalización de la ZNSSD
    chol = _Cholesky(J.T @ J, scale)
    if not chol.ok:
        return fail(STATUS_SINGULAR)
    if not np.all(np.isfinite(p)):
        return fail(STATUS_DIVERGED)

    it = 0
    status = None
    while True:
        ux, uy = displacement_ref(p, dx, dy, order)
        xw, yw = xr + ux, yr + uy
        if not _inside(xw, yw, shape, margin):
            return fail(STATUS_OUTSIDE, it)
        g = bspline_value_ref(cg, xw, yw, degree)
        gc, dg = _centered(g)
        if _is_constant(g, dg):
            return fail(STATUS_CONSTANT, it)
        r = fc - (df / dg) * gc
        if status is not None:
            break
        if it == max_iter:
            status = STATUS_MAX_ITER
            break
        dp = -chol.solve(J.T @ r)
        try:
            p_new = compose_inverse_update_ref(p, dp, order)
        except ValueError:  # W(Δp) no invertible
            return fail(STATUS_DIVERGED, it + 1)
        p = p_new
        it += 1
        if not np.all(np.isfinite(p)) or np.linalg.norm(scale * (p - p0)) > subset:
            return fail(STATUS_DIVERGED, it)
        if np.linalg.norm(scale * dp) < tol:
            status = STATUS_CONVERGED

    if status != STATUS_CONVERGED and nan_on_failure:
        return fail(status, it)
    znssd = math.fsum((fhat - gc / dg) ** 2)
    s2 = math.fsum(r * r) / (r.size - n)
    sigma = np.sqrt(s2 * chol.inverse_diag())
    return p, znssd, it, status, sigma


def icgn_ref(
    ref,
    cur,
    x,
    y,
    p0,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    tol: float = 1e-4,
    max_iter: int = 35,
    nan_on_failure: bool = True,
) -> IcgnResult:
    """IC-GN con ZNSSD en los POI ``(x, y)`` de la referencia (referencia NumPy, T-08).

    ``ref``, ``cur``: imágenes 2D de la misma forma (se convierten a ``float64`` sin reescalar).
    ``x`` (columna), ``y`` (fila): escalares o vectores 1D, enteros o no. ``p0``: valor inicial, ``(n,)``
    (común) o ``(N, n)``, con ``n`` = 6 (orden 1) o 12 (orden 2). ``subset``: lado impar ≥ 5, px. ``degree``:
    B-spline 3 o 5. ``tol`` ≥ 0: norma de A.5 de ``Δp`` (cambio de desplazamiento en el borde del subset, px);
    con ``tol = 0`` se hacen exactamente ``max_iter`` actualizaciones. ``max_iter``: número máximo de
    actualizaciones. Valores por defecto de ``tol`` y ``max_iter``: D-045 (campaña E-10).

    Cada POI se calcula por separado (sin estado compartido, D-038). Los casos degenerados no lanzan
    excepción: se devuelven con su ``status`` y ``NaN``. ``znssd`` y ``sigma_formal`` (``√diag(s²·H⁻¹)``,
    ``s² = Σr²/(n − n_p)``, A.10) se evalúan con la ``p`` final.

    ``nan_on_failure=False`` (diagnóstico; T-09 y E-10): con estado distinto de 0, ``p`` es la última
    calculada (``p0`` si el fallo es anterior a la primera actualización) en lugar de ``NaN``; con estado 1
    también se dan ``znssd`` y ``sigma_formal`` en esa ``p``.
    """
    ref, cur, x, y, p0, subset, order, degree, tol, max_iter = _check_args(
        ref, cur, x, y, p0, subset, order, degree, tol, max_iter
    )
    cf = bspline_prefilter_ref(ref, degree)
    cg = bspline_prefilter_ref(cur, degree)
    out = [
        _icgn_point(cf, cg, ref.shape, xc, yc, pp, subset, order, degree, tol, max_iter, nan_on_failure)
        for xc, yc, pp in zip(x, y, p0, strict=True)
    ]
    n = n_params(order)
    return IcgnResult(
        p=np.array([o[0] for o in out]).reshape(-1, n),
        znssd=np.array([o[1] for o in out], dtype=np.float64),
        iterations=np.array([o[2] for o in out], dtype=np.int16),
        status=np.array([o[3] for o in out], dtype=np.uint8),
        sigma_formal=np.array([o[4] for o in out]).reshape(-1, n),
    )


# -- oráculo FA-GN -------------------------------------------------------------------------------------------
def fagn_ref(
    ref,
    cur,
    x,
    y,
    p0,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    tol: float = 1e-10,
    max_iter: int = 50,
) -> np.ndarray:
    """Gauss-Newton aditivo directo (solo oráculo de tests, T-08).

    Minimiza ``Σ (f_i − a·g(X_c + Δ_i + d(Δ_i; p)) − b)²`` en ``(p, a, b)`` con el gradiente de la imagen
    deformada y ``p ← p + Δp``. En ``(a, b)`` óptimos el residuo es ``Δf²(1 − ZNCC²)``: mismo mínimo que la
    ZNSSD. Devuelve ``p`` ``(N, n)``; ``NaN`` si sale de la imagen o no converge en ``max_iter``. No trata los
    casos degenerados.
    """
    ref, cur, x, y, p0, subset, order, degree, tol, max_iter = _check_args(
        ref, cur, x, y, p0, subset, order, degree, tol, max_iter
    )
    cf = bspline_prefilter_ref(ref, degree)
    cg = bspline_prefilter_ref(cur, degree)
    n = n_params(order)
    scale = norm_scale(order, subset)
    dx, dy = subset_offsets(subset)
    out = np.full((x.size, n), np.nan)
    for k, (xc, yc, pp) in enumerate(zip(x, y, p0, strict=True)):
        xr, yr = xc + dx, yc + dy
        f = bspline_value_ref(cf, xr, yr, degree)
        q = np.concatenate([pp, [1.0, 0.0]])
        for _ in range(max_iter):
            ux, uy = displacement_ref(q[:n], dx, dy, order)
            g, gx, gy = bspline_value_grad_ref(cg, xr + ux, yr + uy, degree)
            if not np.all(np.isfinite(g)):
                break
            a, b = q[n], q[n + 1]
            A = np.column_stack([a * warp_jacobian(gx, gy, dx, dy, order), g, np.ones_like(g)])
            dq = np.linalg.lstsq(A, f - (a * g + b), rcond=None)[0]
            q = q + dq
            if np.linalg.norm(scale * dq[:n]) < tol:
                out[k] = q[:n]
                break
    return out
