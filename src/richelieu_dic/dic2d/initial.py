"""Estimación inicial automática en la semilla (T-11; Anexo A.6 de ``plan_etapa2.md``, D-033 y D-046).

Dos métodos, con elección automática en :func:`estimate_seed`:

1. **ZNCC por FFT** (:func:`estimate_translation_fft`): plantilla de ``t × t`` px alrededor de la semilla en la
   referencia y ventana de búsqueda ``(t + 2R) × (t + 2R)`` en la imagen deformada. El numerador es la
   correlación cruzada de la plantilla centrada con la ventana (``scipy.fft``); la normalización local usa
   imágenes integrales de la ventana (suma y suma de cuadrados). Máximo entero, refinamiento parabólico por eje
   y razón entre el primer y el segundo máximo como medida de calidad. Solo da la traslación.
2. **Características** (:func:`estimate_affine_features`): SIFT con prueba de razón y ``cv2.estimateAffine2D``
   con RANSAC sobre recortes locales alrededor de la semilla. La copia a 8 bit sirve **solo para detectar**;
   nunca se mide con ella. Da una afín, que :func:`affine_to_params` traduce a ``p`` en la semilla.

Cada estimación se comprueba con el IC-GN en la semilla (valores por defecto de D-045): se acepta si converge
(``status = 0``) con ZNCC ≥ ``zncc_min``. Si ningún método lo consigue, :class:`SeedError`: un fallo explícito,
nunca un valor.

Vive solo en Python (DE-4, D-033): el oráculo de :func:`zncc_fft` es la búsqueda exhaustiva con
``core.zncc_ref``; no hay versión C++. Los umbrales marcados «provisional» están en D-046.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import cv2
import numpy as np
import scipy.fft as sfft

from .. import core
from .icgn import icgn_ref
from .interpolation import _check_degree
from .shape import _check_order, n_params

TOL = 1e-4  # px, norma de A.5 (D-045); igual que el valor por defecto de ``icgn_ref``
MAX_ITER = 35  # D-045
ZNCC_MIN = 0.8  # aceptación en la semilla (A.6, provisional)
MIN_PEAK_RATIO = 1.2  # razón mínima entre el primer y el segundo máximo de la ZNCC (provisional, D-046)
LOWE_RATIO = 0.75  # prueba de razón de Lowe (provisional, D-046)
RANSAC_THRESHOLD = 2.0  # px, error de reproyección de RANSAC (provisional, D-046)
MIN_INLIERS = 10  # mínimo de parejas coherentes con la afín (provisional, D-046)
SIFT_HALF_REF = 128  # px, semilado del primer recorte de la referencia para SIFT (D-062)
SIFT_MAX_REF = 15_000  # puntos SIFT de la referencia, los más cercanos al POI (acota el coste; D-062)
SIFT_BLOCK = 100_000  # descriptores de cur por bloque; ``knnMatch`` admite menos de 2¹⁸ (D-062)
_VAR_REL = 1e-12  # varianza local relativa por debajo de la cual una posición de la ventana es constante


class SeedError(RuntimeError):
    """No se ha podido obtener una estimación inicial válida en la semilla."""


@dataclass(frozen=True)
class SeedResult:
    """Resultado de :func:`estimate_seed`."""

    x: float  # POI de la semilla (columna), px
    y: float  # POI de la semilla (fila), px
    p0: np.ndarray  # (6|12,) estimación inicial
    method: str  # "fft" o "features"
    quality: float  # razón de máximos (FFT) o número de inliers (características)
    p: np.ndarray  # (6|12,) resultado del IC-GN desde p0
    znssd: float
    iterations: int


# -- utilidades ----------------------------------------------------------------------------------------------
def _image(a, what: str) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    if a.ndim != 2:
        raise ValueError(f"{what} debe ser una imagen 2D; tiene forma {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{what} contiene valores no finitos")
    return a


def _pair(ref, cur) -> tuple[np.ndarray, np.ndarray]:
    ref = _image(ref, "ref")
    cur = _image(cur, "cur")
    if ref.shape != cur.shape:
        raise ValueError(f"ref y cur deben tener la misma forma ({ref.shape} y {cur.shape})")
    return ref, cur


def _odd(n, what: str) -> int:
    if isinstance(n, bool) or int(n) != n or n < 5 or n % 2 == 0:
        raise ValueError(f"{what} debe ser un entero impar ≥ 5; es {n!r}")
    return int(n)


def _int_poi(x, y) -> tuple[int, int]:
    """POI entero (la rejilla de A.6 es entera)."""
    for v, name in ((x, "x"), (y, "y")):
        if isinstance(v, bool) or not np.isfinite(v) or float(v) != int(v):
            raise ValueError(f"{name} debe ser un entero; es {v!r}")
    return int(x), int(y)


def _fits(x: int, y: int, half: int, shape: tuple[int, int]) -> bool:
    h, w = shape
    return half <= x <= w - 1 - half and half <= y <= h - 1 - half


def _search_radius(search, shape: tuple[int, int]) -> int:
    if search is None:
        return math.ceil(max(shape) / 4)  # C-3: traslaciones de hasta ¼ del campo
    if isinstance(search, bool) or int(search) != search or search < 1:
        raise ValueError(f"search debe ser un entero ≥ 1; es {search!r}")
    return int(search)


def _integral(a: np.ndarray) -> np.ndarray:
    ii = np.zeros((a.shape[0] + 1, a.shape[1] + 1))
    ii[1:, 1:] = np.cumsum(np.cumsum(a, axis=0), axis=1)
    return ii


def _box(ii: np.ndarray, h: int, w: int) -> np.ndarray:
    """Sumas de todas las ventanas ``h × w`` («valid») a partir de la imagen integral."""
    return ii[h:, w:] - ii[:-h, w:] - ii[h:, :-w] + ii[:-h, :-w]


# -- ZNCC por FFT --------------------------------------------------------------------------------------------
def zncc_fft(template, window) -> np.ndarray:
    """Mapa de ZNCC de ``template`` en todas las posiciones enteras de ``window`` («valid»).

    Devuelve ``(H − h + 1, W − w + 1)``: el elemento ``[i, j]`` es la ZNCC entre la plantilla y
    ``window[i:i + h, j:j + w]``, igual que ``core.zncc_ref``. Posiciones con la ventana constante: ``NaN``.
    Plantilla constante o mayor que la ventana: ``ValueError``.
    """
    t = _image(template, "template")
    w = _image(window, "window")
    th, tw = t.shape
    H, W = w.shape
    if th > H or tw > W:
        raise ValueError(f"la plantilla {t.shape} no cabe en la ventana {w.shape}")
    if t.size < 2:
        raise ValueError("la plantilla necesita al menos 2 píxeles")
    tc = t - math.fsum(t.ravel()) / t.size
    nt = math.sqrt(math.fsum((tc * tc).ravel()))
    if not nt > _VAR_REL * math.sqrt(t.size) * max(float(np.max(np.abs(t))), 1.0):
        raise ValueError("plantilla de intensidad constante")
    w0 = w - math.fsum(w.ravel()) / w.size  # contra la cancelación con niveles medios altos
    fshape = [sfft.next_fast_len(H + th - 1, real=True), sfft.next_fast_len(W + tw - 1, real=True)]
    num = sfft.irfft2(sfft.rfft2(w0, fshape) * sfft.rfft2(tc[::-1, ::-1], fshape), fshape)
    num = num[th - 1 : H, tw - 1 : W]
    n = th * tw
    s1 = _box(_integral(w0), th, tw)
    s2 = _box(_integral(w0 * w0), th, tw)
    var = s2 - s1 * s1 / n
    ok = var > _VAR_REL * n * max(float(np.max(w0 * w0)), 1.0)
    out = np.full(var.shape, np.nan)
    out[ok] = num[ok] / (nt * np.sqrt(var[ok]))
    return out


def _parabolic(c_m: float, c_0: float, c_p: float) -> float:
    d = c_m - 2.0 * c_0 + c_p
    if not (np.isfinite(d) and d < 0.0):
        return 0.0
    return float(np.clip(0.5 * (c_m - c_p) / d, -0.5, 0.5))


def estimate_translation_fft(ref, cur, x, y, *, template: int = 25, search: int | None = None):
    """Traslación de la plantilla centrada en el POI entero ``(x, y)`` por ZNCC con FFT.

    ``search`` = ``R``, semiancho de la búsqueda en px (por defecto, ¼ del lado mayor de la imagen). Devuelve
    ``(u, v, zncc, ratio)``: desplazamiento con refinamiento parabólico, ZNCC del máximo y razón entre el
    máximo y el segundo máximo fuera de un cuadrado de semilado ``max(2, template // 4)`` alrededor de él
    (``inf`` si ese segundo máximo es ≤ 0 o no existe). Sin textura o sin posiciones válidas: :class:`SeedError`.
    """
    ref, cur = _pair(ref, cur)
    t = _odd(template, "template")
    xi, yi = _int_poi(x, y)
    m = t // 2
    if not _fits(xi, yi, m, ref.shape):
        raise ValueError(f"la plantilla de {t} px centrada en ({xi}, {yi}) no cabe en la imagen")
    R = _search_radius(search, ref.shape)
    h, w = cur.shape
    y0, y1 = max(0, yi - m - R), min(h, yi + m + R + 1)
    x0, x1 = max(0, xi - m - R), min(w, xi + m + R + 1)
    try:
        c = zncc_fft(ref[yi - m : yi + m + 1, xi - m : xi + m + 1], cur[y0:y1, x0:x1])
    except ValueError as e:
        raise SeedError(f"FFT: {e}") from None
    if not np.any(np.isfinite(c)):
        raise SeedError("FFT: la ventana de búsqueda no tiene textura")
    i, j = np.unravel_index(int(np.nanargmax(c)), c.shape)
    c1 = float(c[i, j])
    di = _parabolic(c[i - 1, j], c1, c[i + 1, j]) if 0 < i < c.shape[0] - 1 else 0.0
    dj = _parabolic(c[i, j - 1], c1, c[i, j + 1]) if 0 < j < c.shape[1] - 1 else 0.0
    e = max(2, t // 4)
    rest = c.copy()
    rest[max(0, i - e) : i + e + 1, max(0, j - e) : j + e + 1] = np.nan
    c2 = float(np.nanmax(rest)) if np.any(np.isfinite(rest)) else -np.inf
    ratio = c1 / c2 if c2 > 0.0 else math.inf
    u = x0 + j + dj + m - xi
    v = y0 + i + di + m - yi
    return float(u), float(v), c1, float(ratio)


# -- características -----------------------------------------------------------------------------------------
def _to_uint8(a: np.ndarray) -> np.ndarray:
    """Copia a 8 bit **solo para detectar** (percentiles 0,5 y 99,5)."""
    lo, hi = np.percentile(a, [0.5, 99.5])
    if not hi > lo:
        raise SeedError("características: recorte sin textura")
    return np.clip(np.rint((a - lo) * (255.0 / (hi - lo))), 0, 255).astype(np.uint8)


def _crop(shape: tuple[int, int], x: int, y: int, half: int) -> tuple[int, int, int, int]:
    h, w = shape
    return max(0, y - half), min(h, y + half + 1), max(0, x - half), min(w, x + half + 1)


def _two_nearest(da, db, block: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Los dos descriptores de ``db`` más cercanos a cada uno de ``da``: índices y distancias ``(len(da), 2)``.

    Recorre ``db`` por bloques de ``block`` (``SIFT_BLOCK``), porque ``knnMatch`` falla con 2¹⁸ descriptores o
    más, y da lo mismo que hacerlo de una vez. Donde falta un vecino: índice −1 y distancia infinita.
    """
    block = SIFT_BLOCK if block is None else block
    idx = np.full((len(da), 2), -1, dtype=np.int64)
    dist = np.full((len(da), 2), np.inf)
    matcher = cv2.BFMatcher(cv2.NORM_L2)
    for k in range(0, len(db), block):
        bi = np.full((len(da), 2), -1, dtype=np.int64)
        bd = np.full((len(da), 2), np.inf)
        for q, pair in enumerate(matcher.knnMatch(da, db[k : k + block], k=2)):
            for j, m in enumerate(pair):
                bi[q, j], bd[q, j] = m.trainIdx + k, m.distance
        idx, dist = np.hstack([idx, bi]), np.hstack([dist, bd])
        mejores = np.argsort(dist, axis=1, kind="stable")[:, :2]  # empate: el bloque anterior
        idx, dist = np.take_along_axis(idx, mejores, axis=1), np.take_along_axis(dist, mejores, axis=1)
    return idx, dist


def estimate_affine_features(
    ref,
    cur,
    x,
    y,
    *,
    search: int | None = None,
    ratio: float = LOWE_RATIO,
    ransac_seed: int = 0,
    half_ref: int | None = None,
):
    """Afín ``x_cur = A·(X, Y, 1)`` alrededor del POI entero ``(x, y)`` por SIFT y RANSAC.

    Recortes alrededor del POI: en ``ref``, semilado ``R`` (``half_ref`` si se da y es menor), con los
    ``SIFT_MAX_REF`` puntos más cercanos al POI como mucho; en ``cur``, semilado ``2R`` (``R = search``, por
    defecto ¼ del lado mayor), con los descriptores emparejados por bloques (D-062). Las parejas se ordenan de
    forma determinista antes de RANSAC, cuyo generador se fija con ``cv2.setRNGSeed(ransac_seed)``. Devuelve
    ``(A, inliers)`` con ``A`` de 2 × 3 en px (convención del centro del píxel de D-016, la de OpenCV). Con menos
    de ``MIN_INLIERS`` parejas coherentes: :class:`SeedError`.
    """
    ref, cur = _pair(ref, cur)
    xi, yi = _int_poi(x, y)
    if not _fits(xi, yi, 0, ref.shape):
        raise ValueError(f"el POI ({xi}, {yi}) está fuera de la imagen")
    if not 0.0 < ratio < 1.0:
        raise ValueError(f"ratio debe estar en (0, 1); es {ratio!r}")
    R = _search_radius(search, ref.shape)
    ra0, ra1, ca0, ca1 = _crop(ref.shape, xi, yi, R if half_ref is None else min(R, half_ref))
    rb0, rb1, cb0, cb1 = _crop(cur.shape, xi, yi, 2 * R)
    a8 = _to_uint8(ref[ra0:ra1, ca0:ca1])
    b8 = _to_uint8(cur[rb0:rb1, cb0:cb1])
    sift = cv2.SIFT_create()
    ka, da = sift.detectAndCompute(a8, None)
    kb, db = sift.detectAndCompute(b8, None)
    if da is None or db is None or len(ka) < MIN_INLIERS or len(kb) < 2:
        raise SeedError("características: muy pocos puntos SIFT")
    if len(ka) > SIFT_MAX_REF:
        pt = np.array([k.pt for k in ka], dtype=np.float64) - (xi - ca0, yi - ra0)
        cerca = np.sort(np.argsort((pt**2).sum(axis=1), kind="stable")[:SIFT_MAX_REF])
        ka, da = [ka[q] for q in cerca.tolist()], da[cerca]
    idx, dist = _two_nearest(da, db)
    good = np.flatnonzero(np.isfinite(dist[:, 1]) & (dist[:, 0] < ratio * dist[:, 1])).tolist()
    if len(good) < MIN_INLIERS:
        raise SeedError(f"características: {len(good)} parejas tras la prueba de razón (< {MIN_INLIERS})")
    pa = np.array([ka[q].pt for q in good], dtype=np.float64) + (ca0, ra0)
    pb = np.array([kb[idx[q, 0]].pt for q in good], dtype=np.float64) + (cb0, rb0)
    order = np.lexsort((pb[:, 1], pb[:, 0], pa[:, 1], pa[:, 0]))  # orden determinista
    pa, pb = pa[order], pb[order]
    cv2.setRNGSeed(int(ransac_seed))
    A, mask = cv2.estimateAffine2D(
        pa,
        pb,
        method=cv2.RANSAC,
        ransacReprojThreshold=RANSAC_THRESHOLD,
        maxIters=2000,
        confidence=0.999,
        refineIters=10,
    )
    inliers = 0 if mask is None else int(np.count_nonzero(mask))
    if A is None or inliers < MIN_INLIERS or not np.all(np.isfinite(A)):
        raise SeedError(f"características: {inliers} parejas coherentes con la afín (< {MIN_INLIERS})")
    return np.asarray(A, dtype=np.float64), inliers


def affine_to_params(A, x, y, order: int = 1) -> np.ndarray:
    """``p`` en el POI ``(x, y)`` para la afín ``x_cur = A·(X, Y, 1)``: ``u = A·X − X``, ``H = A[:, :2] − I``,
    segundas derivadas nulas (D-032)."""
    order = _check_order(order)
    A = np.asarray(A, dtype=np.float64)
    if A.shape != (2, 3):
        raise ValueError(f"A debe tener forma (2, 3); tiene {A.shape}")
    p = np.zeros(n_params(order))
    p[0] = A[0, 0] * x + A[0, 1] * y + A[0, 2] - x
    p[1] = A[1, 0] * x + A[1, 1] * y + A[1, 2] - y
    p[2:6] = (A[0, 0] - 1.0, A[0, 1], A[1, 0], A[1, 1] - 1.0)
    return p


# -- elección del punto semilla ------------------------------------------------------------------------------
def sssig(ref, x, y, subset: int = 25) -> np.ndarray:
    """``Σ|∇f|²`` del subset en cada POI entero ``(x, y)`` (gradiente por diferencias centrales)."""
    ref = _image(ref, "ref")
    s = _odd(subset, "subset")
    x = np.atleast_1d(np.asarray(x))
    y = np.atleast_1d(np.asarray(y))
    if x.ndim != 1 or x.shape != y.shape:
        raise ValueError("x e y deben ser vectores 1D de la misma longitud")
    pts = [_int_poi(a, b) for a, b in zip(x.tolist(), y.tolist(), strict=True)]
    m = s // 2
    if any(not _fits(a, b, m, ref.shape) for a, b in pts):
        raise ValueError(f"algún subset de {s} px no cabe en la imagen")
    gy, gx = np.gradient(ref)
    box = _box(_integral(gx * gx + gy * gy), s, s)  # box[r, c]: ventana con esquina (r, c)
    return np.array([box[b - m, a - m] for a, b in pts], dtype=np.float64)


def choose_seed(ref, x, y, subset: int = 25) -> int:
    """Índice del candidato con mayor SSSIG (A.6); en empate, el menor índice."""
    return int(np.argmax(sssig(ref, x, y, subset)))


# -- elección automática -------------------------------------------------------------------------------------
def _verifier(ref, cur, subset, order, degree, tol, max_iter):
    """Función ``p0 → (p, znssd, iterations, status)`` del IC-GN en un POI (C++ si está compilado)."""
    if core.HAVE_CORE:
        f = core._core.BSplineImage(ref, degree)
        g = core._core.BSplineImage(cur, degree)

        def run(x, y, p0):
            p, z, it, st, _ = core._core.icgn_batch(
                f, g, np.array([x], float), np.array([y], float), p0[None, :], subset, order, tol, max_iter
            )
            return p[0], float(z[0]), int(it[0]), int(st[0])

    else:

        def run(x, y, p0):
            r = icgn_ref(
                ref, cur, x, y, p0, subset=subset, order=order, degree=degree, tol=tol, max_iter=max_iter
            )
            return r.p[0], float(r.znssd[0]), int(r.iterations[0]), int(r.status[0])

    return run


def estimate_seed(
    ref,
    cur,
    x,
    y,
    *,
    subset: int = 25,
    order: int = 1,
    degree: int = 3,
    search: int | None = None,
    zncc_min: float = ZNCC_MIN,
    tol: float = TOL,
    max_iter: int = MAX_ITER,
    ransac_seed: int = 0,
) -> SeedResult:
    """Estimación inicial en la semilla ``(x, y)`` (POI entero de la referencia), con elección automática.

    1. ZNCC por FFT con plantilla del tamaño del subset; si la razón de máximos es ≥ ``MIN_PEAK_RATIO``, IC-GN
       desde ``p0 = (u, v, 0, …)``.
    2. Si no basta, afín por características y IC-GN desde ella.

    Una estimación se acepta si el IC-GN converge (``status = 0``) con ``ZNCC = 1 − ZNSSD/2 ≥ zncc_min``. Si
    ninguna lo consigue, :class:`SeedError` con el motivo de cada intento.
    """
    ref, cur = _pair(ref, cur)
    s = _odd(subset, "subset")
    order = _check_order(order)
    degree = _check_degree(degree)
    xi, yi = _int_poi(x, y)
    if not _fits(xi, yi, s // 2, ref.shape):
        raise ValueError(f"el subset de {s} px centrado en ({xi}, {yi}) no cabe en la imagen")
    if not -1.0 <= zncc_min <= 1.0:
        raise ValueError(f"zncc_min debe estar en [-1, 1]; es {zncc_min!r}")
    R = _search_radius(search, ref.shape)
    run = _verifier(ref, cur, s, order, degree, tol, max_iter)
    n = n_params(order)
    motivos = []

    def check(p0, method, quality):
        p, z, it, st = run(float(xi), float(yi), p0)
        if st != 0:
            motivos.append(f"{method}: el IC-GN no converge (status {st})")
            return None
        if not 1.0 - z / 2.0 >= zncc_min:
            motivos.append(f"{method}: ZNCC {1.0 - z / 2.0:.3f} < {zncc_min}")
            return None
        return SeedResult(float(xi), float(yi), p0, method, float(quality), p, z, it)

    try:
        u, v, _, ratio = estimate_translation_fft(ref, cur, xi, yi, template=s, search=R)
        if ratio >= MIN_PEAK_RATIO:
            p0 = np.zeros(n)
            p0[:2] = (u, v)
            res = check(p0, "fft", ratio)
            if res is not None:
                return res
        else:
            motivos.append(f"fft: razón de máximos {ratio:.3f} < {MIN_PEAK_RATIO}")
    except SeedError as e:
        motivos.append(str(e))
    for half in sorted({min(R, SIFT_HALF_REF), R}):  # primero un recorte pequeño, barato; si no basta, R (D-062)
        try:
            A, inliers = estimate_affine_features(
                ref, cur, xi, yi, search=R, ransac_seed=ransac_seed, half_ref=half
            )
            res = check(affine_to_params(A, xi, yi, order), "features", inliers)
            if res is not None:
                return res
        except SeedError as e:
            motivos.append(str(e))
    raise SeedError(f"sin estimación inicial válida en ({xi}, {yi}): " + "; ".join(motivos))
