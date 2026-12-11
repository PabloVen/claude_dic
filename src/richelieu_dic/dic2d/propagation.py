"""Rejilla, ROI y propagación guiada por fiabilidad (T-12; Anexo A.6 de ``plan_etapa2.md``, D-038 y D-047).

- **Rejilla** (:func:`make_grid`): POI enteros en ``(x₀ + i·s, y₀ + j·s)``, por defecto múltiplos del paso desde
  el píxel (0, 0), con el subset entero dentro de la imagen y a ≥ el margen de D-041 del borde. La ROI decide
  qué POI se calculan (``eligible``: el centro dentro de la máscara); el subset usa todos sus píxeles.
- **Propagación** (:func:`propagate_ref`): cada semilla se evalúa con el IC-GN desde su ``p0`` (T-11); los POI
  aceptados entran en un montículo mínimo por ``(ZNSSD, índice de rejilla)``. Al sacar uno, sus vecinos a 4
  elegibles y aún sin evaluar se evalúan **una sola vez**, con el valor inicial que da la función de forma del
  padre en el vecino (:func:`transfer_params`). Aceptado: ``status = 0`` y ``ZNCC = 1 − ZNSSD/2 ≥ zncc_min``;
  los rechazados no propagan.
- **Semillas automáticas** (:func:`auto_seeds`): una por componente conexa (a 4) de los POI elegibles; los
  candidatos, por SSSIG decreciente, con :func:`~richelieu_dic.dic2d.initial.estimate_seed`.

Estados (A.7): los del IC-GN (0, 1, 2, 3, 4, 7) más ``5`` (convergido con ZNCC bajo el umbral; se conservan
``znssd`` e ``iterations`` para diagnóstico) y ``6`` (no elegible o no alcanzado, 0 iteraciones). Con estado
distinto de 0, ``p`` y ``sigma_formal`` son ``NaN``.

:func:`propagate_ref` es la referencia NumPy; :func:`propagate` usa el núcleo C++ (``rdic::propagate``) si está
compilado. No es API todavía: la API de la correlación completa es de la T-15.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass

import numpy as np
from scipy import ndimage

from .. import core
from .icgn import MARGIN, _icgn_point
from .initial import MAX_ITER, TOL, SeedError, SeedResult, estimate_seed, sssig
from .interpolation import _check_degree, bspline_prefilter_ref
from .shape import _check_order, n_params

STATUS_LOW_ZNCC = 5
STATUS_UNREACHED = 6
ZNCC_MIN = 0.8  # A.6, provisional (lo fija T-19 o T-22)
MAX_SEED_TRIES = 20  # candidatos por componente en auto_seeds (provisional, D-047)
_NEIGHBORS = ((-1, 0), (1, 0), (0, -1), (0, 1))  # (fila, columna): arriba, abajo, izquierda, derecha


@dataclass(frozen=True)
class Grid:
    """Rejilla de POI en orden de filas: el POI ``k`` es la fila ``k // nx`` y la columna ``k % nx``."""

    x: np.ndarray  # (N,) float64, columna
    y: np.ndarray  # (N,) float64, fila
    shape: tuple[int, int]  # (ny, nx)
    step: int
    origin: tuple[int, int]  # (x, y) del primer POI
    eligible: np.ndarray  # (N,) bool: centro dentro de la ROI


@dataclass(frozen=True)
class PropagationResult:
    """Resultado de la propagación, en el orden de la rejilla."""

    p: np.ndarray  # (N, 6|12) float64
    znssd: np.ndarray  # (N,) float64
    iterations: np.ndarray  # (N,) int16
    status: np.ndarray  # (N,) uint8
    sigma_formal: np.ndarray  # (N, 6|12) float64


# -- rejilla -------------------------------------------------------------------------------------------------
def _int_arg(v, what: str, minimum: int | None = None) -> int:
    if isinstance(v, bool) or not np.isfinite(v) or float(v) != int(v):
        raise ValueError(f"{what} debe ser un entero; es {v!r}")
    if minimum is not None and int(v) < minimum:
        raise ValueError(f"{what} debe ser ≥ {minimum}; es {v!r}")
    return int(v)


def _odd_subset(subset) -> int:
    s = _int_arg(subset, "subset", 5)
    if s % 2 == 0:
        raise ValueError(f"el subset debe ser impar; es {subset!r}")
    return s


def _axis(lo: int, hi: int, origin: int, step: int) -> np.ndarray:
    first = origin + math.ceil((lo - origin) / step) * step
    return np.arange(first, hi + 1, step, dtype=np.int64)


def make_grid(shape, *, subset: int = 25, step: int = 8, degree: int = 3, roi=None, grid_origin=None) -> Grid:
    """Rejilla anclada (D-038) para imágenes de forma ``shape = (H, W)``.

    Los POI están en ``x₀ + i·step`` (y lo mismo en ``y``) con ``i`` entero, dentro de
    ``[M + m, W − 1 − M − m]``, con ``M = subset // 2`` y ``m`` el margen de D-041 para ``degree``. Por defecto
    ``(x₀, y₀) = (0, 0)``: múltiplos del paso desde el píxel (0, 0). ``roi``: máscara de la forma de la imagen;
    un POI es elegible si su centro está dentro.
    """
    if len(shape) != 2:
        raise ValueError(f"shape debe ser (H, W); es {shape!r}")
    h, w = (_int_arg(v, "shape", 1) for v in shape)
    s = _odd_subset(subset)
    st = _int_arg(step, "step", 1)
    deg = _check_degree(degree)
    if grid_origin is None:
        x0, y0 = 0, 0
    else:
        if len(grid_origin) != 2:
            raise ValueError(f"grid_origin debe ser (x₀, y₀); es {grid_origin!r}")
        x0, y0 = (_int_arg(v, "grid_origin") for v in grid_origin)
    lo = s // 2 + MARGIN[deg]
    xs = _axis(lo, w - 1 - lo, x0, st)
    ys = _axis(lo, h - 1 - lo, y0, st)
    if xs.size == 0 or ys.size == 0:
        raise ValueError(f"no cabe ningún POI: imagen {h} × {w}, subset {s}, margen {MARGIN[deg]}")
    X, Y = np.meshgrid(xs, ys)
    if roi is None:
        eligible = np.ones(X.size, dtype=bool)
    else:
        roi = np.asarray(roi)
        if roi.shape != (h, w):
            raise ValueError(f"roi debe tener la forma de la imagen {(h, w)}; tiene {roi.shape}")
        eligible = roi.astype(bool)[Y.ravel(), X.ravel()]
    return Grid(
        x=X.ravel().astype(np.float64),
        y=Y.ravel().astype(np.float64),
        shape=(int(ys.size), int(xs.size)),
        step=st,
        origin=(int(xs[0]), int(ys[0])),
        eligible=eligible,
    )


def transfer_params(p, dx: float, dy: float, order: int | None = None) -> np.ndarray:
    """Valor inicial en un vecino a ``Δ = (dx, dy)``: el desplazamiento ``d(Δ; p)`` y sus derivadas en ``Δ``
    (A.6); las segundas derivadas no cambian."""
    p = np.asarray(p, dtype=np.float64)
    if order is None:
        order = {6: 1, 12: 2}.get(p.shape[-1] if p.ndim == 1 else -1)
        if order is None:
            raise ValueError(f"p debe ser un vector de 6 o 12 parámetros; tiene forma {p.shape}")
    order = _check_order(order)
    if p.shape != (n_params(order),):
        raise ValueError(f"p debe tener {n_params(order)} parámetros para el orden {order}; tiene {p.shape}")
    q = p.copy()
    u, v, ux, uy, vx, vy = p[:6]
    q[0] = u + ux * dx + uy * dy
    q[1] = v + vx * dx + vy * dy
    if order == 2:
        uxx, uyy, vxx, vyy, uxy, vxy = p[6:12]
        q[0] += 0.5 * uxx * dx * dx + 0.5 * uyy * dy * dy + uxy * dx * dy
        q[1] += 0.5 * vxx * dx * dx + 0.5 * vyy * dy * dy + vxy * dx * dy
        q[2] = ux + uxx * dx + uxy * dy
        q[3] = uy + uxy * dx + uyy * dy
        q[4] = vx + vxx * dx + vxy * dy
        q[5] = vy + vxy * dx + vyy * dy
    return q


# -- propagación ---------------------------------------------------------------------------------------------
def _check(ref, cur, grid, seeds, seed_p0, subset, order, degree, tol, max_iter, zncc_min):
    ref = np.asarray(ref, dtype=np.float64)
    cur = np.asarray(cur, dtype=np.float64)
    if ref.ndim != 2 or ref.shape != cur.shape:
        raise ValueError(f"ref y cur deben ser imágenes 2D de la misma forma ({ref.shape} y {cur.shape})")
    s = _odd_subset(subset)
    order = _check_order(order)
    degree = _check_degree(degree)
    if not (np.isfinite(tol) and tol >= 0):
        raise ValueError(f"tol debe ser finito y ≥ 0; es {tol!r}")
    max_iter = _int_arg(max_iter, "max_iter", 1)
    if not -1.0 <= zncc_min <= 1.0:
        raise ValueError(f"zncc_min debe estar en [-1, 1]; es {zncc_min!r}")
    if not isinstance(grid, Grid):
        raise TypeError("grid debe ser un Grid (make_grid)")
    lo = s // 2 + MARGIN[degree]
    h, w = ref.shape
    if grid.x.min() < lo or grid.y.min() < lo or grid.x.max() > w - 1 - lo or grid.y.max() > h - 1 - lo:
        raise ValueError("la rejilla no corresponde a esta imagen, subset y grado (make_grid)")
    n_poi = grid.x.size
    seeds = np.asarray(seeds)
    if seeds.ndim != 1 or (seeds.size and not np.issubdtype(seeds.dtype, np.integer)):
        raise ValueError("seeds debe ser un vector 1D de índices enteros de la rejilla")
    seeds = seeds.astype(np.int64)
    if np.any(seeds < 0) or np.any(seeds >= n_poi):
        raise ValueError("índice de semilla fuera de la rejilla")
    if np.unique(seeds).size != seeds.size:
        raise ValueError("semillas repetidas")
    if not np.all(grid.eligible[seeds]):
        raise ValueError("alguna semilla no es elegible (fuera de la ROI)")
    n = n_params(order)
    seed_p0 = np.asarray(seed_p0, dtype=np.float64)
    if seed_p0.shape != (seeds.size, n):
        raise ValueError(f"seed_p0 debe tener forma ({seeds.size}, {n}); tiene {seed_p0.shape}")
    return ref, cur, seeds, seed_p0, s, order, degree, float(tol), max_iter, float(zncc_min)


def propagate_ref(
    ref,
    cur,
    grid: Grid,
    seeds,
    seed_p0,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    tol: float = 1e-4,
    max_iter: int = 35,
    zncc_min: float = ZNCC_MIN,
) -> PropagationResult:
    """Propagación guiada por fiabilidad (referencia NumPy, T-12).

    ``seeds``: índices de la rejilla (únicos y elegibles); ``seed_p0``: ``(S, n)`` valores iniciales (T-11).
    ``tol`` y ``max_iter``: D-045. Determinista: el orden de las semillas no cambia el resultado.
    """
    ref, cur, seeds, seed_p0, s, order, degree, tol, max_iter, zncc_min = _check(
        ref, cur, grid, seeds, seed_p0, subset, order, degree, tol, max_iter, zncc_min
    )
    cf = bspline_prefilter_ref(ref, degree)
    cg = bspline_prefilter_ref(cur, degree)
    n = n_params(order)
    N = grid.x.size
    ny, nx = grid.shape
    p = np.full((N, n), np.nan)
    sigma = np.full((N, n), np.nan)
    znssd = np.full(N, np.nan)
    iterations = np.zeros(N, dtype=np.int16)
    status = np.full(N, STATUS_UNREACHED, dtype=np.uint8)
    evaluated = np.zeros(N, dtype=bool)
    heap: list[tuple[float, int]] = []

    def evaluate(k: int, p0: np.ndarray) -> None:
        evaluated[k] = True
        pk, zk, it, st, sg = _icgn_point(
            cf, cg, ref.shape, grid.x[k], grid.y[k], p0, s, order, degree, tol, max_iter, True
        )
        iterations[k] = it
        if st == 0 and not 1.0 - zk / 2.0 >= zncc_min:
            st = STATUS_LOW_ZNCC
        status[k] = st
        if st in (0, STATUS_LOW_ZNCC):
            znssd[k] = zk
        if st == 0:
            p[k] = pk
            sigma[k] = sg
            heapq.heappush(heap, (float(zk), k))

    for k, p0 in zip(seeds.tolist(), seed_p0, strict=True):
        evaluate(k, p0)
    while heap:
        _, k = heapq.heappop(heap)
        i, j = divmod(k, nx)
        for di, dj in _NEIGHBORS:
            a, b = i + di, j + dj
            if 0 <= a < ny and 0 <= b < nx:
                kk = a * nx + b
                if grid.eligible[kk] and not evaluated[kk]:
                    evaluate(kk, transfer_params(p[k], dj * grid.step, di * grid.step, order))
    return PropagationResult(p, znssd, iterations, status, sigma)


def propagate(
    ref,
    cur,
    grid: Grid,
    seeds,
    seed_p0,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    tol: float = 1e-4,
    max_iter: int = 35,
    zncc_min: float = ZNCC_MIN,
) -> PropagationResult:
    """Como :func:`propagate_ref`, con el núcleo C++ (``_core.propagate``) si está compilado."""
    if not core.HAVE_CORE:
        return propagate_ref(
            ref, cur, grid, seeds, seed_p0, subset=subset, order=order, degree=degree, tol=tol,
            max_iter=max_iter, zncc_min=zncc_min,
        )  # fmt: skip
    ref, cur, seeds, seed_p0, s, order, degree, tol, max_iter, zncc_min = _check(
        ref, cur, grid, seeds, seed_p0, subset, order, degree, tol, max_iter, zncc_min
    )
    f = core._core.BSplineImage(ref, degree)
    g = core._core.BSplineImage(cur, degree)
    ny, nx = grid.shape
    out = core._core.propagate(
        f, g, grid.origin[0], grid.origin[1], grid.step, nx, ny, grid.eligible.astype(np.uint8), seeds,
        seed_p0, s, order, tol, max_iter, zncc_min,
    )  # fmt: skip
    return PropagationResult(*out)


# -- semillas automáticas ------------------------------------------------------------------------------------
def component_labels(grid: Grid) -> np.ndarray:
    """Etiqueta (1, 2, …) de la componente conexa a 4 de cada POI elegible; 0 si no es elegible."""
    lab, _ = ndimage.label(grid.eligible.reshape(grid.shape), structure=[[0, 1, 0], [1, 1, 1], [0, 1, 0]])
    return lab.ravel()


def auto_seeds(
    ref,
    cur,
    grid: Grid,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    zncc_min: float = ZNCC_MIN,
    tol: float = TOL,
    max_iter: int = MAX_ITER,
    max_tries: int = MAX_SEED_TRIES,
    skip=(),
    search: int | None = None,
    ransac_seed: int = 0,
) -> tuple[np.ndarray, np.ndarray, list[SeedResult]]:
    """Una semilla por componente conexa de los POI elegibles (A.6, D-047).

    Componentes de mayor a menor (empate: la de menor índice). En cada una, candidatos por SSSIG decreciente
    (empate: menor índice) y :func:`estimate_seed` hasta el primero válido, como mucho ``max_tries``. Las
    componentes que contienen algún índice de ``skip`` (semillas dadas por el usuario) se saltan; las que no
    consiguen semilla quedan sin ella (estado 6 en la propagación). Devuelve ``(seeds, seed_p0, resultados)``.
    """
    max_tries = _int_arg(max_tries, "max_tries", 1)
    labels = component_labels(grid)
    skip_labels = {int(labels[int(k)]) for k in np.atleast_1d(np.asarray(skip, dtype=np.int64))}
    n_lab = int(labels.max())
    sizes = np.bincount(labels, minlength=n_lab + 1)
    first = {}
    for k, lab in enumerate(labels.tolist()):
        if lab and lab not in first:
            first[lab] = k
    order_labels = sorted((lab for lab in range(1, n_lab + 1)), key=lambda lab: (-sizes[lab], first[lab]))
    seeds, p0s, results = [], [], []
    for lab in order_labels:
        if lab in skip_labels:
            continue
        idx = np.flatnonzero(labels == lab)
        score = sssig(ref, grid.x[idx], grid.y[idx], subset)
        cand = idx[np.lexsort((idx, -score))][:max_tries]
        for k in cand.tolist():
            try:
                r = estimate_seed(
                    ref, cur, int(grid.x[k]), int(grid.y[k]), subset=subset, order=order, degree=degree,
                    search=search, zncc_min=zncc_min, tol=tol, max_iter=max_iter, ransac_seed=ransac_seed,
                )  # fmt: skip
            except SeedError:
                continue
            seeds.append(k)
            p0s.append(r.p0)
            results.append(r)
            break
    n = n_params(order)
    return np.array(seeds, dtype=np.int64), np.array(p0s, dtype=np.float64).reshape(-1, n), results
