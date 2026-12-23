"""Modelo de cámara y triangulación: referencia NumPy (etapa 3, T-04; D-071 y D-074).

Marco (``docs/convenciones.md`` §2.3 y §3): global = cámara 1 (izquierda), en mm; ``X2 = R·X1 + T``. En la
imagen, el centro del píxel (fila r, columna c) está en ``(x = c, y = r)``.

Intrínsecos de una cámara, 9 valores: ``(fx, fy, cx, cy, k1, k2, p1, p2, k3)``. Con ``x = X/Z``, ``y = Y/Z`` y
``r² = x² + y²``::

    L  = 1 + k1·r² + k2·r⁴ + k3·r⁶
    x' = x·L + 2·p1·x·y + p2·(r² + 2·x²)          u = fx·x' + cx
    y' = y·L + p1·(r² + 2·y²) + 2·p2·x·y          v = fy·y' + cy

El par estéreo se describe con 24 parámetros, en el orden de la covarianza del ``.npz``
(``CAMERA_PARAM_NAMES``): intrínsecos de las dos cámaras, vector de Rodrigues de ``R`` y ``T``.

Un punto que no se puede calcular da ``NaN`` solo en ese punto (D-074): detrás de una cámara, más allá del
pliegue de la distorsión, sin convergencia o con los dos rayos paralelos. Las formas incorrectas dan
``ValueError``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

CAMERA_PARAM_NAMES = (
    *("fx1", "fy1", "cx1", "cy1", "k1_1", "k2_1", "p1_1", "p2_1", "k3_1"),
    *("fx2", "fy2", "cx2", "cy2", "k1_2", "k2_2", "p1_2", "p2_2", "k3_2"),
    *("rx", "ry", "rz", "tx", "ty", "tz"),
)

ROTATION_TOL = 1e-9  # |RᵀR − I| máximo para aceptar R como rotación
SMALL_ANGLE = 2e-2  # rad; por debajo, series de Taylor en Rodrigues
UNDISTORT_MAX_ITER = 50
UNDISTORT_TOL = 1e-12  # último paso de Newton, en coordenadas normalizadas
TRIANGULATE_MAX_ITER = 30
TRIANGULATE_TOL = 1e-12  # último paso de Gauss-Newton, relativo a |X|
MIN_RAY_SINE = 1e-9  # seno del ángulo entre rayos por debajo del cual se consideran paralelos

_ZERO3 = (0.0, 0.0, 0.0)


# -----------------------------------------------------------------------------
# Validación
# -----------------------------------------------------------------------------
def _vector(a, n: int, name: str) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    if a.size != n or a.ndim > 2 or (a.ndim == 2 and 1 not in a.shape):
        raise ValueError(f"{name} debe tener {n} elementos; tiene forma {a.shape}")
    a = a.ravel()
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} tiene valores no finitos")
    return a


def _intrinsics(a, name: str = "intrinsics") -> np.ndarray:
    a = _vector(a, 9, name)
    if a[0] <= 0 or a[1] <= 0:
        raise ValueError(f"{name}: fx y fy deben ser positivas")
    return a


def _camera_params(params) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    p = _vector(params, 24, "params")
    T = p[21:24]
    if not np.any(T):
        raise ValueError("params: T es nula; las dos cámaras coinciden")
    return _intrinsics(p[:9], "params (cámara 1)"), _intrinsics(p[9:18], "params (cámara 2)"), p[18:21], T


def _points(a, n: int, name: str) -> np.ndarray:
    a = np.asarray(a, dtype=np.float64)
    if a.ndim == 0 or a.shape[-1] != n:
        raise ValueError(f"{name} debe tener forma (..., {n}); tiene {a.shape}")
    return a


def _image_pair(x1, x2) -> tuple[np.ndarray, np.ndarray]:
    x1, x2 = _points(x1, 2, "x1"), _points(x2, 2, "x2")
    if x1.shape != x2.shape:
        raise ValueError(f"x1 y x2 deben tener la misma forma; tienen {x1.shape} y {x2.shape}")
    return x1, x2


# -----------------------------------------------------------------------------
# Rotación
# -----------------------------------------------------------------------------
def _skew(v) -> np.ndarray:
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def _rotation_and_jac(rvec) -> tuple[np.ndarray, np.ndarray]:
    """``R`` y ``dR[i] = ∂R/∂rvec_i``, forma ``(3, 3, 3)``."""
    r = _vector(rvec, 3, "rvec")
    t2 = float(r @ r)
    t = np.sqrt(t2)
    # R = I + a·K + b·K²; a1 = a'(θ)/θ y b1 = b'(θ)/θ
    if t < SMALL_ANGLE:
        a = 1.0 - t2 / 6.0 + t2 * t2 / 120.0
        b = 0.5 - t2 / 24.0 + t2 * t2 / 720.0
        a1 = -1.0 / 3.0 + t2 / 30.0 - t2 * t2 / 840.0
        b1 = -1.0 / 12.0 + t2 / 180.0 - t2 * t2 / 6720.0
    else:
        a = np.sin(t) / t
        b = 2.0 * np.sin(0.5 * t) ** 2 / t2
        a1 = (np.cos(t) - a) / t2
        b1 = (a - 2.0 * b) / t2
    K = _skew(r)
    K2 = K @ K
    R = np.eye(3) + a * K + b * K2
    dR = np.empty((3, 3, 3))
    for i, e in enumerate(np.eye(3)):
        E = _skew(e)
        dR[i] = a1 * r[i] * K + a * E + b1 * r[i] * K2 + b * (E @ K + K @ E)
    return R, dR


def rotation_matrix_ref(rvec) -> np.ndarray:
    """Matriz ``(3, 3)`` del vector de Rodrigues ``rvec`` (eje por ángulo, rad)."""
    return _rotation_and_jac(rvec)[0]


def rotation_vector_ref(R) -> np.ndarray:
    """Vector de Rodrigues ``(3,)`` de una rotación, con ángulo en [0, π]. ``ValueError`` si ``R`` no lo es.

    Pasa por el cuaternión con la componente mayor como pivote, sin perder precisión cerca de 0 ni de π.
    """
    R = np.asarray(R, dtype=np.float64)
    if R.shape != (3, 3):
        raise ValueError(f"R debe ser (3, 3); tiene forma {R.shape}")
    if not np.all(np.isfinite(R)) or np.abs(R.T @ R - np.eye(3)).max() > ROTATION_TOL or np.linalg.det(R) < 0:
        raise ValueError("R no es una rotación (RᵀR = I y det R = +1)")
    # 4·q·qᵀ, con q = (w, x, y, z)
    d = np.diag(R)
    Q = np.empty((4, 4))
    Q[0, 0] = 1.0 + d.sum()
    Q[0, 1:] = Q[1:, 0] = R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]
    Q[1:, 1:] = R + R.T
    Q[1, 1], Q[2, 2], Q[3, 3] = (1.0 - d.sum() + 2.0 * d).tolist()
    q = Q[int(np.argmax(np.diag(Q)))]
    q = q / np.linalg.norm(q)
    if q[0] < 0:
        q = -q
    s = np.linalg.norm(q[1:])
    if s < 1e-300:
        return np.zeros(3)
    return q[1:] * (2.0 * np.arctan2(s, q[0]) / s)


# -----------------------------------------------------------------------------
# Parámetros del par
# -----------------------------------------------------------------------------
def _pack_one(mtx, dist, name: str) -> np.ndarray:
    K = np.asarray(mtx, dtype=np.float64)
    if K.shape != (3, 3):
        raise ValueError(f"mtx{name} debe ser (3, 3); tiene forma {K.shape}")
    if K[0, 1] != 0 or K[1, 0] != 0 or not np.array_equal(K[2], [0.0, 0.0, 1.0]):
        raise ValueError(f"mtx{name} debe ser [[fx, 0, cx], [0, fy, cy], [0, 0, 1]], sin sesgo entre ejes")
    d = _vector(dist, 5, f"dist{name}")
    return _intrinsics(np.r_[K[0, 0], K[1, 1], K[0, 2], K[1, 2], d], f"mtx{name}")


def pack_camera_params(mtx1, dist1, mtx2, dist2, R, T) -> np.ndarray:
    """Vector ``(24,)`` del par, en el orden de ``CAMERA_PARAM_NAMES``, con las matrices del ``.npz``."""
    q1, q2 = _pack_one(mtx1, dist1, "1"), _pack_one(mtx2, dist2, "2")
    return np.r_[q1, q2, rotation_vector_ref(R), _vector(T, 3, "T")]


def unpack_camera_params(params) -> tuple[np.ndarray, ...]:
    """``(mtx1, dist1, mtx2, dist2, R, T)`` con las formas del ``.npz``; inversa de ``pack_camera_params``."""
    q1, q2, rvec, T = _camera_params(params)
    out = []
    for q in (q1, q2):
        out += [np.array([[q[0], 0.0, q[2]], [0.0, q[1], q[3]], [0.0, 0.0, 1.0]]), q[4:].reshape(1, 5).copy()]
    return (*out, rotation_matrix_ref(rvec), T.reshape(3, 1).copy())


# -----------------------------------------------------------------------------
# Distorsión y proyección
# -----------------------------------------------------------------------------
def _fold_r2(k) -> float:
    """``r²`` normalizado en que ``r·L(r)`` deja de crecer (``inf`` si no ocurre); más allá no se invierte."""
    k1, k2, _, _, k3 = k
    c = np.trim_zeros(np.array([7.0 * k3, 5.0 * k2, 3.0 * k1, 1.0]), "f")
    if c.size == 1:
        return np.inf
    z = np.roots(c)
    z = z.real[(np.abs(z.imag) <= 1e-12 * np.abs(z)) & (z.real > 0)]
    return float(z.min()) if z.size else np.inf


def _distort(x, y, k):
    """Coordenadas distorsionadas y jacobiano ``(a, b, d)`` = ``(∂x'/∂x, ∂x'/∂y = ∂y'/∂x, ∂y'/∂y)``."""
    k1, k2, p1, p2, k3 = k
    r2 = x * x + y * y
    L = 1.0 + r2 * (k1 + r2 * (k2 + r2 * k3))
    dL = k1 + r2 * (2.0 * k2 + 3.0 * r2 * k3)  # dL/d(r²)
    xd = x * L + 2.0 * p1 * x * y + p2 * (r2 + 2.0 * x * x)
    yd = y * L + p1 * (r2 + 2.0 * y * y) + 2.0 * p2 * x * y
    a = L + 2.0 * x * x * dL + 2.0 * p1 * y + 6.0 * p2 * x
    b = 2.0 * x * y * dL + 2.0 * p1 * x + 2.0 * p2 * y
    d = L + 2.0 * y * y * dL + 6.0 * p1 * y + 2.0 * p2 * x
    return xd, yd, a, b, d


def _normalized(Xc, k):
    """``x, y, 1/Z`` de puntos en ejes de cámara; ``NaN`` detrás de la cámara o más allá del pliegue."""
    Z = np.where(Xc[..., 2] > 0, Xc[..., 2], np.nan)
    x, y = Xc[..., 0] / Z, Xc[..., 1] / Z
    ok = x * x + y * y < _fold_r2(k)
    return np.where(ok, x, np.nan), np.where(ok, y, np.nan), 1.0 / Z


def project_ref(X, intrinsics, rvec=_ZERO3, T=_ZERO3) -> np.ndarray:
    """Proyección ``(..., 2)``, en px, de los puntos ``X`` ``(..., 3)``, en mm; ``X_c = R(rvec)·X + T``."""
    X, q, T = _points(X, 3, "X"), _intrinsics(intrinsics), _vector(T, 3, "T")
    x, y, _ = _normalized(X @ rotation_matrix_ref(rvec).T + T, q[4:])
    xd, yd, *_ = _distort(x, y, q[4:])
    return np.stack([q[0] * xd + q[2], q[1] * yd + q[3]], axis=-1)


def project_jac_ref(X, intrinsics, rvec=_ZERO3, T=_ZERO3) -> tuple[np.ndarray, ...]:
    """Proyección y derivadas analíticas: ``(x, dx_dX, dx_dintrinsics, dx_dpose)``.

    Formas ``(..., 2)``, ``(..., 2, 3)``, ``(..., 2, 9)`` y ``(..., 2, 6)``; la pose es ``(rvec, T)``.
    """
    X, q, T = _points(X, 3, "X"), _intrinsics(intrinsics), _vector(T, 3, "T")
    R, dR = _rotation_and_jac(rvec)
    x, y, iz = _normalized(X @ R.T + T, q[4:])
    xd, yd, a, b, d = _distort(x, y, q[4:])
    p = np.stack([q[0] * xd + q[2], q[1] * yd + q[3]], axis=-1)

    zero, one = np.zeros_like(x), np.ones_like(x)
    # ∂(u, v)/∂X_c
    dc = np.empty(x.shape + (2, 3))
    dc[..., 0, 0], dc[..., 0, 1] = q[0] * a * iz, q[0] * b * iz
    dc[..., 0, 2] = -q[0] * (a * x + b * y) * iz
    dc[..., 1, 0], dc[..., 1, 1] = q[1] * b * iz, q[1] * d * iz
    dc[..., 1, 2] = -q[1] * (b * x + d * y) * iz

    r2 = x * x + y * y
    du = [xd, zero, one, zero, x * r2, x * r2**2, 2.0 * x * y, r2 + 2.0 * x * x, x * r2**3]
    dv = [zero, yd, zero, one, y * r2, y * r2**2, r2 + 2.0 * y * y, 2.0 * x * y, y * r2**3]
    di = np.stack([np.stack(du, axis=-1), np.stack(dv, axis=-1)], axis=-2)
    di[..., 0, 4:] *= q[0]
    di[..., 1, 4:] *= q[1]

    dXc = np.stack([X @ dR[i].T for i in range(3)], axis=-1)  # ∂X_c/∂rvec
    dp = np.concatenate([dc @ dXc, dc], axis=-1)
    return p, dc @ R, di, dp


def undistort_ref(x, intrinsics) -> np.ndarray:
    """Coordenadas normalizadas ``(X/Z, Y/Z)`` sin distorsión del punto de imagen ``x`` ``(..., 2)``, en px.

    Newton con el jacobiano analítico. ``NaN`` si no converge o si no hay solución antes del pliegue.
    """
    p, q = _points(x, 2, "x"), _intrinsics(intrinsics)
    k = q[4:]
    X, Y = (p[..., 0] - q[2]) / q[0], (p[..., 1] - q[3]) / q[1]
    fold = _fold_r2(k)
    with np.errstate(all="ignore"):  # los puntos sin solución pueden desbordar; se descartan abajo
        r2 = X * X + Y * Y
        s = 1.0  # valor inicial dentro del pliegue
        if np.isfinite(fold):
            s = np.where(r2 < fold, 1.0, 0.9 * np.sqrt(fold / r2))
        x_, y_ = X * s, Y * s
        done = np.zeros(X.shape, dtype=bool)
        step = np.full(X.shape, np.inf)
        for _ in range(UNDISTORT_MAX_ITER):
            xd, yd, a, b, d = _distort(x_, y_, k)
            rx, ry = xd - X, yd - Y
            det = a * d - b * b
            sx, sy = (d * rx - b * ry) / det, (a * ry - b * rx) / det
            # un punto terminado no se vuelve a mover: el resultado no depende de los demás puntos del lote
            x_, y_ = np.where(done, x_, x_ - sx), np.where(done, y_, y_ - sy)
            new = np.maximum(np.abs(sx), np.abs(sy))
            step = np.where(done, step, new)
            done = done | (new <= 1e-15) | ~np.isfinite(new)
            if np.all(done):
                break
        _, _, a, b, d = _distort(x_, y_, k)
        ok = (step <= UNDISTORT_TOL) & (x_ * x_ + y_ * y_ < fold) & (a * d - b * b > 0)
    return np.where(ok[..., None], np.stack([x_, y_], axis=-1), np.nan)


# -----------------------------------------------------------------------------
# Triangulación
# -----------------------------------------------------------------------------
@dataclass(frozen=True)
class Triangulation:
    """Resultado de ``triangulate_ref``.

    ``X`` ``(..., 3)``, mm, en el marco de la cámara 1. ``residual`` ``(..., 4)``, px: observado menos
    proyectado, ``(x1, y1, x2, y2)``. ``iterations`` ``(...)``. En los puntos no calculables, ``NaN``.
    """

    X: np.ndarray
    residual: np.ndarray
    iterations: np.ndarray


def triangulate_linear_ref(x1, x2, params) -> np.ndarray:
    """Triangulación lineal ``(..., 3)``, en mm: mínimos cuadrados de las 4 ecuaciones de los dos rayos.

    No minimiza el residuo en px; es el valor inicial de ``triangulate_ref``.
    """
    x1, x2 = _image_pair(x1, x2)
    q1, q2, rvec, T = _camera_params(params)
    R = rotation_matrix_ref(rvec)
    n1, n2 = undistort_ref(x1, q1), undistort_ref(x2, q2)
    one = np.ones(n1.shape[:-1] + (1,))
    d1 = np.concatenate([n1, one], axis=-1)
    d2 = np.concatenate([n2, one], axis=-1) @ R  # en el marco de la cámara 1
    norms = np.linalg.norm(d1, axis=-1) * np.linalg.norm(d2, axis=-1)
    sine = np.linalg.norm(np.cross(d1, d2), axis=-1) / norms
    ok = sine > MIN_RAY_SINE  # falso también con NaN

    A = np.zeros(n1.shape[:-1] + (4, 3))
    A[..., 0, 0] = A[..., 1, 1] = 1.0
    A[..., 0, 2], A[..., 1, 2] = -n1[..., 0], -n1[..., 1]
    A[..., 2, :] = R[0] - n2[..., 0, None] * R[2]
    A[..., 3, :] = R[1] - n2[..., 1, None] * R[2]
    B = np.zeros(n1.shape[:-1] + (4,))
    B[..., 2], B[..., 3] = n2[..., 0] * T[2] - T[0], n2[..., 1] * T[2] - T[1]

    At = np.swapaxes(A, -1, -2)
    N, h = At @ A, (At @ B[..., None])[..., 0]
    N, h = np.where(ok[..., None, None], N, np.eye(3)), np.where(ok[..., None], h, np.nan)
    X = np.linalg.solve(N, h[..., None])[..., 0]
    front = (X[..., 2] > 0) & (X @ R[2] + T[2] > 0)
    return np.where(front[..., None], X, np.nan)


def _pair_jac(X, q1, q2, rvec, T):
    """Proyección en las dos cámaras ``(..., 4)`` y derivadas ``(..., 4, 3)`` y ``(..., 4, 24)``."""
    p1, dX1, di1, _ = project_jac_ref(X, q1)
    p2, dX2, di2, dp2 = project_jac_ref(X, q2, rvec, T)
    dq = np.zeros(X.shape[:-1] + (4, 24))
    dq[..., :2, 0:9] = di1
    dq[..., 2:, 9:18] = di2
    dq[..., 2:, 18:24] = dp2
    return np.concatenate([p1, p2], axis=-1), np.concatenate([dX1, dX2], axis=-2), dq


def triangulate_ref(x1, x2, params) -> Triangulation:
    """Triangulación que minimiza el residuo de reproyección, en px, en las dos cámaras (Gauss-Newton).

    ``x1`` y ``x2`` ``(..., 2)``: puntos de imagen, con distorsión. ``params`` ``(24,)``: orden de
    ``CAMERA_PARAM_NAMES``.
    Las cuatro coordenadas pesan lo mismo (D-074).
    """
    x1, x2 = _image_pair(x1, x2)
    q1, q2, rvec, T = _camera_params(params)
    shape = x1.shape[:-1]
    obs = np.concatenate([x1, x2], axis=-1).reshape(-1, 4)
    X = triangulate_linear_ref(x1, x2, params).reshape(-1, 3)
    iterations = np.zeros(len(X), dtype=np.int32)
    active = np.flatnonzero(np.isfinite(X).all(axis=-1))
    for _ in range(TRIANGULATE_MAX_ITER):
        if active.size == 0:
            break
        p, J, _ = _pair_jac(X[active], q1, q2, rvec, T)
        good = np.isfinite(p).all(axis=-1)  # el paso anterior pudo salir del dominio
        X[active[~good]] = np.nan
        active, p, J = active[good], p[good], J[good]
        Jt = np.swapaxes(J, -1, -2)
        step = np.linalg.solve(Jt @ J, Jt @ (obs[active] - p)[..., None])[..., 0]
        X[active] += step
        iterations[active] += 1
        active = active[np.linalg.norm(step, axis=-1) > TRIANGULATE_TOL * np.linalg.norm(X[active], axis=-1)]
    X[active] = np.nan  # sin converger
    residual = obs - np.concatenate([project_ref(X, q1), project_ref(X, q2, rvec, T)], axis=-1)
    X[~np.isfinite(residual).all(axis=-1)] = np.nan
    return Triangulation(X.reshape(shape + (3,)), residual.reshape(shape + (4,)), iterations.reshape(shape))


def triangulation_jac_ref(X, params) -> tuple[np.ndarray, np.ndarray]:
    """Sensibilidad del punto triangulado ``X`` ``(..., 3)``: ``(dX_dobs, dX_dparams)``.

    ``dX_dobs`` ``(..., 3, 4)``, mm/px, respecto a ``(x1, y1, x2, y2)``; ``dX_dparams`` ``(..., 3, 24)``,
    respecto a los parámetros con las observaciones fijas. A primer orden y con residuo pequeño.

    Con ruido σ independiente en cada coordenada::

        Cov(X) = σ²·dX_dobs·dX_dobsᵀ + dX_dparams·Cov(params)·dX_dparamsᵀ

    El segundo término está correlacionado entre puntos, porque los parámetros son los mismos: para una
    longitud hay que restar antes las dos ``dX_dparams``.
    """
    X = _points(X, 3, "X")
    p, J, dq = _pair_jac(X, *_camera_params(params))
    ok = np.isfinite(p).all(axis=-1)[..., None, None]
    J = np.where(ok, J, np.eye(4, 3))
    Jt = np.swapaxes(J, -1, -2)
    G = np.linalg.solve(Jt @ J, Jt)
    return np.where(ok, G, np.nan), np.where(ok, -G @ np.where(ok, dq, 0.0), np.nan)


def epipolar_residual_ref(x1, x2, params) -> np.ndarray:
    """Residuo epipolar de Sampson ``(...)``, con signo y en px (D-074).

    ``x2ᵀ·E·x1`` dividido por la norma de su gradiente respecto a las cuatro coordenadas de imagen, en px
    sin distorsión. A primer orden, su valor absoluto es la norma del residuo de ``triangulate_ref`` y, con
    ruido σ independiente en cada coordenada, su desviación típica es σ.
    """
    x1, x2 = _image_pair(x1, x2)
    q1, q2, rvec, T = _camera_params(params)
    E = _skew(T / np.linalg.norm(T)) @ rotation_matrix_ref(rvec)
    n1, n2 = undistort_ref(x1, q1), undistort_ref(x2, q2)
    one = np.ones(n1.shape[:-1] + (1,))
    n1, n2 = np.concatenate([n1, one], axis=-1), np.concatenate([n2, one], axis=-1)
    l2, l1 = n1 @ E.T, n2 @ E  # recta epipolar en la cámara 2 y en la 1
    g2 = ((l2[..., :2] / q2[:2]) ** 2).sum(axis=-1) + ((l1[..., :2] / q1[:2]) ** 2).sum(axis=-1)
    with np.errstate(invalid="ignore", divide="ignore"):  # 0/0 en los epipolos
        return (n2 * l2).sum(axis=-1) / np.sqrt(g2)
