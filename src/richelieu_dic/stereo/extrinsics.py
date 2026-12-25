"""Corrección de la posición relativa de las cámaras con puntos del propio ensayo (etapa 3, T-15; D-070, D-080).

Si una cámara gira después de calibrar, los puntos emparejados dejan de cumplir la geometría epipolar. Aquí se busca el
giro de cada cámara alrededor de su centro que mejor lo explica. Son 5 grados de libertad: el giro conjunto alrededor
de la base no se ve, y la longitud de la base no cambia.

El peso de cada fuente de error::

    e = −H·(U·w + δ) + ruido        w ~ N(0, drift²)     δ ~ N(0, cov)

``e``: residuo de cada punto; ``H``: su derivada respecto a los 24 parámetros; ``U``: la de los parámetros respecto a
los giros ``w``; ``δ``: error de la calibración, que se tiene en cuenta pero no se corrige. La covarianza devuelta es la
de la calibración con ese ``w`` aplicado, con todas las correlaciones.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy.stats import chi2

from .geometry import (
    _camera_params,
    _image_pair,
    _pair_jac,
    _skew,
    epipolar_residual_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
    triangulation_jac_ref,
    undistort_ref,
)

ZONES = 40  # zonas en las que se reparte la imagen para medir el ruido correlacionado
MIN_ZONES, MIN_POINTS = 20, 200
MAX_REJECTED = 0.2  # fracción de puntos malos
OUTLIER = 5.0  # desviaciones típicas
SIGMA_MIN = 1e-4  # px; suelo del ruido estimado, muy por debajo del real, para no perder precisión
MAX_DRIFT = 4.0  # giro máximo, en unidades de drift
SIGNIFICANCE = 0.05
MAX_ITER, TOL = 20, 1e-9  # rad


@dataclass(frozen=True)
class ExtrinsicCorrection:
    """Resultado de ``correct_extrinsics``.

    ``params`` y ``cov`` son los que hay que usar para triangular: los corregidos si ``applied``, y los de entrada si
    no. El resto describe el movimiento estimado, aunque no se haya aplicado; es ``None`` si no se pudo estimar.
    """

    applied: bool
    reasons: tuple[str, ...]  # por qué no se aplica; vacío si se aplica
    params: np.ndarray  # (24,)
    cov: np.ndarray  # (24, 24), 1σ
    rotation1: np.ndarray | None  # (3,) rad: X1_ahora = R(rotation1)·X1_calibración
    rotation2: np.ndarray | None  # (3,) rad, en la cámara 2
    p_value: float | None  # probabilidad de un giro así de grande sin que se haya movido nada
    scale_u_added: float | None  # incertidumbre relativa (1σ) que añade a las longitudes largas; la peor
    residual_before: dict | None  # residuo epipolar con la calibración: media de |e|, media y rms, px
    residual_after: dict | None  # ídem con el movimiento estimado
    sigma: float | None  # ruido de un punto, px
    correlation: float | None  # puntos que equivalen a una muestra independiente, por zonas (≥ 1)
    points: int  # recibidos
    rejected: int  # no calculables o mal emparejados
    zones: int
    drift: float
    max_scale_u: float

    @property
    def significant(self) -> bool | None:
        """Si hay movimiento, con un 5 % de falsas alarmas; ``None`` si no se pudo estimar."""
        return None if self.p_value is None else self.p_value < SIGNIFICANCE

    def to_dict(self) -> dict:
        """Diccionario apto para JSON, con ``significant``."""
        d = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in asdict(self).items()}
        return d | {"reasons": list(self.reasons), "significant": self.significant}


def correct_extrinsics(x1, x2, params, cov, *, drift: float = 5e-4, max_scale_u: float = 20e-6):
    """Corrige el giro de las cámaras desde la calibración. Devuelve ``ExtrinsicCorrection``.

    ``x1``, ``x2`` ``(n, 2)``: puntos emparejados, en px y con distorsión; por ejemplo, de ``dic2d.correlate`` con
    ``order=1`` (D-079). Se pueden juntar los de varios pares estáticos. ``params`` ``(24,)`` y ``cov`` ``(24, 24)``:
    los de la calibración. ``drift``: giro admitido de cada cámara, 1σ por eje, en rad. ``max_scale_u``: incertidumbre
    relativa máxima (1σ) que se acepta añadir a las longitudes.

    Se aplica siempre que los datos basten, también si el giro no es significativo (D-080). Si no bastan, devuelve la
    calibración de entrada y los motivos; si aun así ``significant`` es cierto, hay que recalibrar.

    No ve un cambio de la longitud de la base, y confunde con un giro un cambio de los intrínsecos.
    ``ValueError`` si falta la covarianza (calibración de formato 1) o si una entrada no es válida.
    """
    x1, x2 = _image_pair(x1, x2)
    if x1.ndim != 2:
        raise ValueError(f"x1 y x2 deben tener forma (n, 2); es {x1.shape}")
    p0 = np.concatenate(_camera_params(params))
    cov, L = _factor(cov)
    for name, value in (("drift", drift), ("max_scale_u", max_scale_u)):
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f"{name} debe ser finito y positivo; es {value}")

    n = len(x1)
    ok = np.isfinite(epipolar_residual_ref(x1, x2, p0)) & np.isfinite(triangulate_ref(x1, x2, p0).X).all(
        axis=1
    )
    x1, x2 = x1[ok], x2[ok]
    zone, zones = _zones(x1)
    common = {"points": n, "zones": zones, "drift": float(drift), "max_scale_u": float(max_scale_u)}
    few = _few(len(x1), zones)
    if few:
        nothing = dict.fromkeys(
            ("rotation1", "rotation2", "p_value", "scale_u_added", "residual_before", "residual_after")
            + ("sigma", "correlation")
        )
        return ExtrinsicCorrection(False, few, p0, cov, rejected=n - len(x1), **nothing, **common)

    Q = _observable(p0)
    w = np.zeros(6)
    good, f = np.ones(len(x1), dtype=bool), 1.0
    for i in range(MAX_ITER):
        p = _rotate(p0, w)
        X, e, H = _linearize(x1, x2, p)
        good = np.isfinite(e) & np.isfinite(H).all(axis=1)
        d = np.where(good, e, 0.0)
        d = d - _zone_median(d, zone, zones)
        sigma = max(1.4826 * float(np.median(np.abs(d[good]))), SIGMA_MIN)
        good &= np.abs(d) <= OUTLIER * sigma
        v = f * sigma**2
        U = _rotation_jac(p0, w) @ Q
        He = H[good]
        A = He.T @ He / v
        G = np.concatenate(
            [drift * U, L], axis=1
        )  # incógnitas con varianza 1: giros y error de la calibración
        S = np.linalg.inv(np.eye(G.shape[1]) + G.T @ A @ G)
        y = He @ (U @ (Q.T @ w)) - e[good]
        z = S @ (G.T @ (He.T @ y)) / v
        previous, w = w, Q @ (drift * z[:5])
        if i >= 3 and np.abs(w - previous).max() < TOL:
            break
        if i >= 1:  # sin lo que explica el error de la calibración, que ya está en cov
            f = _correlation(y - He @ (G @ z), zone[good], zones, sigma, G.shape[1] - np.trace(S))
    b = Q.T @ w
    params_new = _rotate(p0, w)
    M = drift * S[:5] @ G.T
    K = U @ M
    reduce = np.eye(24) - K @ A
    cov_new = reduce @ (cov + drift**2 * U @ U.T) @ reduce.T + K @ A @ K.T
    cov_new = 0.5 * (cov_new + cov_new.T)
    null = M @ (A @ cov @ A + A) @ M.T  # covarianza de b si no se ha movido nada
    sd = np.sqrt(np.diag(null))
    p_value = float(chi2.sf((b / sd) @ np.linalg.lstsq(null / sd / sd[:, None], b / sd, rcond=None)[0], 5))
    scale_u = _scale_u_added(X[good], zone[good], params_new, cov, cov_new)

    rejected = n - int(good.sum())
    reasons = list(_few(int(good.sum()), len(np.unique(zone[good]))))
    if rejected > MAX_REJECTED * n:
        reasons.append(
            f"{100 * rejected / n:.0f} % de puntos descartados, más del {100 * MAX_REJECTED:.0f} %"
        )
    if np.abs(b).max() > MAX_DRIFT * drift:
        reasons.append(
            f"giro de {1e3 * np.abs(b).max():.2f} mrad, más de {MAX_DRIFT:.0f} veces el admitido (drift)"
        )
    if not scale_u <= max_scale_u:
        reasons.append(f"añadiría {1e6 * scale_u:.0f} ppm a la escala, más de {1e6 * max_scale_u:.0f}")
    applied = not reasons
    return ExtrinsicCorrection(
        applied,
        tuple(reasons),
        params_new if applied else p0,
        cov_new if applied else cov,
        rotation1=w[:3],
        rotation2=w[3:],
        p_value=p_value,
        scale_u_added=scale_u,
        residual_before=_summary(epipolar_residual_ref(x1[good], x2[good], p0)),
        residual_after=_summary(epipolar_residual_ref(x1[good], x2[good], params_new)),
        sigma=sigma,
        correlation=f,
        rejected=rejected,
        **common,
    )


def _factor(cov) -> tuple[np.ndarray, np.ndarray]:
    """Copia validada de ``cov`` y ``L`` con ``L·Lᵀ = cov``; admite filas a cero (parámetros fijados)."""
    if cov is None:
        raise ValueError(
            "cov es None: sin la covarianza de la calibración (formato 1) no se puede corregir (D-070)"
        )
    cov = np.array(cov, dtype=np.float64)
    if cov.shape != (24, 24) or not np.all(np.isfinite(cov)):
        raise ValueError(f"cov debe ser (24, 24) y finita; es {cov.shape}")
    var = np.diag(cov)
    if np.any(var < 0):
        raise ValueError("cov tiene varianzas negativas")
    sd = np.sqrt(np.where(var > 0, var, 1.0))
    C = cov / sd / sd[:, None]
    values, V = np.linalg.eigh(0.5 * (C + C.T))
    if np.abs(C - C.T).max() > 1e-8 or values[0] < -1e-8:
        raise ValueError("cov no es simétrica y semidefinida positiva")
    return cov, V * np.sqrt(np.clip(values, 0.0, None)) * sd[:, None]


def _few(points: int, zones: int) -> tuple[str, ...]:
    out = []
    if points < MIN_POINTS:
        out.append(f"{points} puntos útiles, menos de {MIN_POINTS}")
    if zones < MIN_ZONES:
        out.append(f"puntos en {zones} zonas de la imagen, menos de {MIN_ZONES}")
    return tuple(out)


def _zones(x) -> tuple[np.ndarray, int]:
    """Zona de cada punto, en celdas cuadradas: ≈ ``ZONES`` si los puntos llenan un rectángulo."""
    if len(x) == 0:
        return np.zeros(0, dtype=np.int64), 0
    size = np.ptp(x, axis=0)
    cell = max(np.sqrt(size[0] * size[1] / ZONES), size.max() / (2 * ZONES), 1e-9)
    ij = np.floor((x - x.min(axis=0)) / cell).astype(np.int64)
    zone = np.unique(ij[:, 0] * (ij[:, 1].max() + 1) + ij[:, 1], return_inverse=True)[1].ravel()
    return zone, int(zone.max()) + 1


def _zone_median(e, zone, zones: int) -> np.ndarray:
    """Mediana de ``e`` en la zona de cada punto."""
    order = np.lexsort((e, zone))
    count = np.bincount(zone, minlength=zones)
    start = np.cumsum(count) - count
    s = e[order]
    return (0.5 * (s[start + (count - 1) // 2] + s[start + count // 2]))[zone]


def _correlation(e, zone, zones: int, sigma: float, fitted: float) -> float:
    """Cuánto mayor es la varianza de las medias por zonas que la de puntos independientes; al menos 1.

    ``fitted``: parámetros que ha gastado el ajuste. Recoge el solape de los subsets, los sesgos locales y lo que el
    modelo no explica.
    """
    count = np.bincount(zone, minlength=zones)
    total = np.bincount(zone, e, minlength=zones)
    used = count > 0
    return max(1.0, float((total[used] ** 2 / count[used]).sum() / sigma**2 / max(used.sum() - fitted, 1.0)))


def _rotate(p, w) -> np.ndarray:
    """Los 24 parámetros con cada cámara girada alrededor de su centro: ``X_k' = R(w_k)·X_k``."""
    R1, R2 = rotation_matrix_ref(w[:3]), rotation_matrix_ref(w[3:])
    q = p.copy()
    q[18:21] = rotation_vector_ref(R2 @ rotation_matrix_ref(p[18:21]) @ R1.T)
    q[21:] = R2 @ p[21:]
    return q


def _rotation_jac(p, w, h: float = 1e-6) -> np.ndarray:
    """``(24, 6)``: derivada de ``_rotate`` respecto a ``w``, por diferencias centradas."""
    return np.stack([(_rotate(p, w + d) - _rotate(p, w - d)) / (2 * h) for d in h * np.eye(6)], axis=1)


def _observable(p) -> np.ndarray:
    """Base ortonormal ``(6, 5)`` de los giros que se ven: todos menos el conjunto alrededor de la base."""
    t = p[21:] / np.linalg.norm(p[21:])
    joint = np.concatenate([rotation_matrix_ref(p[18:21]).T @ t, t])
    return np.linalg.svd(joint[None])[2][1:].T


def _linearize(x1, x2, p) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Puntos ``(n, 3)``, residuo ``(n,)`` en px y su derivada ``(n, 24)`` respecto a los parámetros.

    El residuo es la componente del de la triangulación en la única dirección que ningún punto 3D explica; con el mismo
    signo que ``epipolar_residual_ref`` y, a primer orden, igual a él.
    """
    q1, q2, rvec, T = _camera_params(p)
    t = triangulate_ref(x1, x2, p)
    ok = np.isfinite(t.X).all(axis=1)
    X = np.where(ok[:, None], t.X, [0.0, 0.0, 1.0])
    _, J, dq = _pair_jac(X, q1, q2, rvec, T)
    J = np.where(np.isfinite(J).all(axis=(1, 2))[:, None, None] & ok[:, None, None], J, np.eye(4, 3))
    normal = np.linalg.svd(J)[0][..., 3]
    E = _skew(T) @ rotation_matrix_ref(rvec)
    n1, n2 = (
        np.concatenate([undistort_ref(x, q), np.ones((len(x), 1))], axis=1) for x, q in ((x1, q1), (x2, q2))
    )
    gradient = np.concatenate([(n2 @ E)[:, :2] / q1[:2], (n1 @ E.T)[:, :2] / q2[:2]], axis=1)
    normal = normal * np.where((normal * gradient).sum(axis=1) < 0, -1.0, 1.0)[:, None]
    return t.X, (normal * t.residual).sum(axis=1), -np.einsum("ni,nij->nj", normal, dq)


def _scale_u_added(X, zone, p, cov, cov_new) -> float:
    """Incertidumbre relativa añadida a las longitudes entre zonas de más de media extensión; la peor."""
    first = []
    for z in np.unique(zone):  # un punto por zona, el más cercano a su centro
        i = np.flatnonzero(zone == z)
        first.append(i[np.argmin(((X[i] - X[i].mean(axis=0)) ** 2).sum(axis=1))])
    P = X[first]
    i, j = np.triu_indices(len(P), 1)
    d = P[i] - P[j]
    length = np.linalg.norm(d, axis=1)
    far = length > 0.5 * length.max()
    i, j, d, length = i[far], j[far], d[far], length[far]
    D = triangulation_jac_ref(P, p)[1]
    g = np.einsum("ni,nij->nj", d, D[i] - D[j]) / length[:, None] ** 2
    return float(np.sqrt(max(np.einsum("ni,ij,nj->n", g, cov_new - cov, g).max(), 0.0)))


def _summary(e) -> dict:
    return {
        "mean_abs": float(np.abs(e).mean()),
        "mean": float(e.mean()),
        "rms": float(np.sqrt((e**2).mean())),
    }
