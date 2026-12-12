"""Correlación 2D completa: ``correlate``, ``Dic2DResult`` y ``vsg`` (T-15, Anexo A.9, D-050).

Une la rejilla y la propagación guiada por fiabilidad (T-12, D-047), la estimación inicial en las semillas
(T-11, D-046) y el formato 0.2 (T-14, D-049). Los parámetros de cálculo y sus valores por defecto son API
(D-027, punto 4): cualquier cambio se anota en ``docs/api.md`` §8.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

import numpy as np

from .. import core
from .icgn import icgn_ref
from .initial import MAX_ITER, TOL, estimate_seed
from .interpolation import _check_degree
from .propagation import MAX_SEED_TRIES, ZNCC_MIN, Grid, auto_seeds, component_labels, make_grid, propagate
from .shape import _check_order

IMAGE_DTYPES = (np.uint8, np.uint16, np.float32, np.float64)

# Radio de convergencia del IC-GN en traslación (≥ 99 % convergidos, B-spline cúbica; D-045), por orden
_RADIO_SUBSETS = (15, 21, 25, 31)
_RADIO = {1: (3.5, 4.0, 4.5, 5.0), 2: (2.0, 3.0, 3.5, 4.0)}


@dataclass
class Dic2DResult:
    """Resultado de :func:`correlate`, en el orden de la rejilla (filas).

    ``x``, ``y`` ``(N,)``; ``p`` y ``sigma_formal`` ``(N, 6|12)`` en el orden de D-032; ``znssd`` e
    ``iterations`` ``(N,)``; ``status`` ``(N,)`` ``uint8`` (A.7; ``p = NaN`` si no es 0); ``grid_shape =
    (ny, nx)``; ``parameters`` con el valor efectivo de todas las opciones; ``roi`` (máscara o ``None``).
    """

    x: np.ndarray
    y: np.ndarray
    p: np.ndarray
    znssd: np.ndarray
    iterations: np.ndarray
    status: np.ndarray
    sigma_formal: np.ndarray
    grid_shape: tuple[int, int]
    parameters: dict = field(default_factory=dict)
    roi: np.ndarray | None = None

    @property
    def u(self) -> np.ndarray:
        """Desplazamiento en ``x`` (vista de ``p[:, 0]``)."""
        return self.p[:, 0]

    @property
    def v(self) -> np.ndarray:
        """Desplazamiento en ``y`` (vista de ``p[:, 1]``)."""
        return self.p[:, 1]

    @property
    def order(self) -> int:
        return 1 if self.p.shape[1] == 6 else 2

    def sha256(self) -> str:
        """Huella SHA-256 (hexadecimal) de lo que ``correlate`` usa de un ``initial``: ``x``, ``y``, ``p`` y
        ``status``, con su tipo, forma y bytes en orden C (D-060). No cambia al guardar y leer el resultado.
        """
        h = hashlib.sha256()
        for k, dtype in (("x", "<f8"), ("y", "<f8"), ("p", "<f8"), ("status", "|u1")):
            a = np.ascontiguousarray(getattr(self, k), dtype=dtype)
            h.update(f"{k}{a.dtype.str}{a.shape}".encode())
            h.update(a.tobytes())
        return h.hexdigest()

    def to_project(self, project, inputs: dict) -> str:
        """Guarda el resultado en ``project`` (``Project.add_dic2d_result``, D-049). Devuelve el nombre."""
        return project.add_dic2d_result(
            x=self.x,
            y=self.y,
            p=self.p,
            znssd=self.znssd,
            iterations=self.iterations,
            status=self.status,
            sigma_formal=self.sigma_formal,
            grid_shape=self.grid_shape,
            parameters=self.parameters,
            inputs=inputs,
            roi=self.roi,
        )

    @classmethod
    def from_project(cls, project, name: str) -> Dic2DResult:
        """Lee un resultado guardado con :meth:`to_project`."""
        d = project.dic2d_result(name)
        return cls(
            x=d["x"],
            y=d["y"],
            p=d["p"],
            znssd=d["znssd"],
            iterations=d["iterations"],
            status=d["status"],
            sigma_formal=d["sigma_formal"],
            grid_shape=d["grid_shape"],
            parameters=d["parameters"],
            roi=d["roi"],
        )


def vsg(subset: int, step: int, window: int) -> int:
    """Tamaño virtual de la galga: ``(window − 1)·step + subset`` (px)."""
    vals = []
    for name, v in (("subset", subset), ("step", step), ("window", window)):
        if isinstance(v, bool) or not isinstance(v, (int, np.integer)) or v < 1:
            raise ValueError(f"{name} debe ser un entero ≥ 1; es {v!r}")
        vals.append(int(v))
    s, st, w = vals
    return (w - 1) * st + s


def _image(a, name: str) -> np.ndarray:
    a = np.asarray(a)
    if a.dtype.type not in IMAGE_DTYPES:
        raise TypeError(f"{name} debe ser uint8, uint16, float32 o float64; es {a.dtype}")
    if a.ndim != 2:
        raise ValueError(f"{name} debe ser una imagen 2D; tiene {a.ndim} dimensiones")
    out = a.astype(np.float64)  # sin reescalar
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} tiene valores no finitos")
    return out


def _seed_indices(seeds, grid: Grid) -> np.ndarray:
    """POI de la rejilla más cercano a cada punto ``(x, y)`` (empate: menor índice), a ≤ ``step``."""
    pts = np.asarray(seeds, dtype=np.float64)
    if pts.ndim == 1 and pts.size == 2:
        pts = pts[None, :]
    if pts.ndim != 2 or pts.shape[1] != 2 or pts.shape[0] == 0 or not np.all(np.isfinite(pts)):
        raise ValueError("seeds debe ser una lista de puntos (x, y) finitos")
    out = []
    for x, y in pts:
        d2 = (grid.x - x) ** 2 + (grid.y - y) ** 2
        k = int(np.argmin(d2))  # el primero de los mínimos: menor índice
        if d2[k] > grid.step**2:
            raise ValueError(f"la semilla ({x}, {y}) está a más de un paso ({grid.step} px) de la rejilla")
        if not grid.eligible[k]:
            raise ValueError(f"la semilla ({x}, {y}) cae en un POI fuera de la ROI")
        out.append(k)
    out = np.array(out, dtype=np.int64)
    if np.unique(out).size != out.size:
        raise ValueError("dos semillas caen en el mismo POI de la rejilla")
    return out


def _radio_convergencia(subset: int, order: int) -> float:
    """Radio de convergencia de D-045 (px), interpolado en el subset y fijo fuera de 15–31 px (D-057)."""
    return float(np.interp(subset, _RADIO_SUBSETS, _RADIO[order]))


def _semillas_initial(labels, cand, ok, mov, radio) -> tuple[np.ndarray, np.ndarray]:
    """Qué candidatos de ``initial`` son semillas y cuáles quedan de respaldo (D-057).

    ``labels``: componente conexa de cada POI (``component_labels``); ``cand``: índices de los candidatos;
    ``ok``: convergidos con ZNCC ≥ ``zncc_min``; ``mov``: ‖Δ(u, v)‖ entre el valor convergido y el de
    ``initial`` (NaN si no convergió). Se acepta un candidato si ``ok`` y ``mov ≤ radio``. Si en una componente
    los aceptados son menos de la mitad de sus candidatos, se descartan todos los de esa componente (y
    ``auto_seeds`` le busca semilla): con saltos de más del radio entre estados, los pocos que convergen pueden
    ser convergencias falsas. Devuelve ``(semillas, respaldo)``: el respaldo son los aceptados de las
    componentes descartadas, que se usan si ``auto_seeds`` tampoco encuentra semilla en su componente.
    """
    lab = np.asarray(labels)[np.asarray(cand)]
    with np.errstate(invalid="ignore"):
        acc = np.asarray(ok, dtype=bool) & (np.asarray(mov, dtype=np.float64) <= radio)
    n = int(lab.max(initial=0)) + 1
    n_cand = np.bincount(lab, minlength=n)
    n_acc = np.bincount(lab, weights=acc, minlength=n)
    mayoria = 2 * n_acc[lab] >= n_cand[lab]
    return acc & mayoria, acc & ~mayoria


def _icgn_many(ref, cur, x, y, p0, subset, order, degree, tol, max_iter):
    """IC-GN en un lote de POI: ``(p, znssd, status)``; C++ si está compilado."""
    if core.HAVE_CORE:
        B = core._core.BSplineImage
        p, z, _, st, _ = core._core.icgn_batch(
            B(ref, degree), B(cur, degree), x, y, p0, subset, order, tol, max_iter
        )
        return p, z, st
    r = icgn_ref(ref, cur, x, y, p0, subset=subset, order=order, degree=degree, tol=tol, max_iter=max_iter)
    return r.p, r.znssd, r.status


def correlate(
    ref,
    cur,
    roi=None,
    *,
    subset: int = 25,
    step: int = 8,
    order: int = 1,
    degree: int = 3,
    seeds=None,
    initial: Dic2DResult | None = None,
    zncc_min: float = ZNCC_MIN,
    tol: float = TOL,
    max_iter: int = MAX_ITER,
    grid_origin=None,
) -> Dic2DResult:
    """Correlación 2D de ``cur`` frente a ``ref`` en una rejilla de POI (Anexo A.9, D-050).

    Rejilla anclada (``make_grid``), semillas dadas (al POI más cercano) o automáticas (una por componente conexa
    de la ROI) y propagación guiada por fiabilidad con el IC-GN (ZNSSD). Con ``initial`` (resultado del estado
    anterior de una serie, misma rejilla y orden), el IC-GN parte de su ``p`` en los POI que convergieron y los
    aceptados hacen de semillas: los que convergen a no más del radio de D-045 de su valor anterior, y solo en
    las componentes donde son al menos la mitad de los candidatos (D-057); las demás componentes reciben
    semillas automáticas y, si no se encuentra ninguna, vuelven a las de ``initial`` que cumplen el radio. La
    referencia no cambia. Ver ``docs/api.md`` §2.6.
    """
    ref = _image(ref, "ref")
    cur = _image(cur, "cur")
    if ref.shape != cur.shape:
        raise ValueError(f"ref y cur deben tener la misma forma ({ref.shape} y {cur.shape})")
    if roi is not None:
        roi = np.asarray(roi)
        if roi.dtype != np.bool_ or roi.shape != ref.shape:
            raise ValueError(f"roi debe ser una máscara booleana de forma {ref.shape}")
        roi = roi.copy()
    order = _check_order(order)
    degree = _check_degree(degree)
    if isinstance(zncc_min, bool) or not -1.0 <= float(zncc_min) <= 1.0:
        raise ValueError(f"zncc_min debe estar en [-1, 1]; es {zncc_min!r}")
    if not (np.isfinite(tol) and tol >= 0):
        raise ValueError(f"tol debe ser finito y ≥ 0; es {tol!r}")
    if isinstance(max_iter, bool) or not isinstance(max_iter, (int, np.integer)) or max_iter < 1:
        raise ValueError(f"max_iter debe ser un entero ≥ 1; es {max_iter!r}")
    zncc_min, tol, max_iter = float(zncc_min), float(tol), int(max_iter)
    grid = make_grid(ref.shape, subset=subset, step=step, degree=degree, roi=roi, grid_origin=grid_origin)
    kw = {"subset": int(subset), "order": order, "degree": degree}

    seed_idx = np.zeros(0, dtype=np.int64)
    seed_p0 = np.zeros((0, 6 * order))
    labels = component_labels(grid)
    resp_idx, resp_p0 = seed_idx, seed_p0
    if initial is not None:
        if not isinstance(initial, Dic2DResult):
            raise TypeError("initial debe ser un Dic2DResult (el resultado del estado anterior)")
        if (
            tuple(initial.grid_shape) != grid.shape
            or not np.array_equal(initial.x, grid.x)
            or not np.array_equal(initial.y, grid.y)
        ):
            raise ValueError(
                "initial no tiene la misma rejilla (subset, step, grid_origin y forma de la imagen)"
            )
        if initial.order != order:
            raise ValueError(f"initial es de orden {initial.order}; la correlación es de orden {order}")
        cand = np.flatnonzero((np.asarray(initial.status) == 0) & grid.eligible)
        if cand.size:
            p_ini = np.asarray(initial.p, dtype=np.float64)[cand]
            p, z, st = _icgn_many(
                ref, cur, grid.x[cand], grid.y[cand], p_ini, tol=tol, max_iter=max_iter, **kw
            )
            ok = (st == 0) & (1.0 - z / 2.0 >= zncc_min)
            mov = np.hypot(p[:, 0] - p_ini[:, 0], p[:, 1] - p_ini[:, 1])
            ok, resp = _semillas_initial(labels, cand, ok, mov, _radio_convergencia(subset, order))
            seed_idx, seed_p0 = cand[ok], p_ini[ok]
            resp_idx, resp_p0 = cand[resp], p_ini[resp]

    user = None
    if seeds is not None:
        user = _seed_indices(seeds, grid)
        nuevos = user[~np.isin(user, seed_idx)]
        p0s = []
        for k in nuevos.tolist():
            r = estimate_seed(
                ref, cur, int(grid.x[k]), int(grid.y[k]), zncc_min=zncc_min, tol=tol, max_iter=max_iter, **kw
            )
            p0s.append(r.p0)
        if nuevos.size:
            seed_idx = np.concatenate([seed_idx, nuevos])
            seed_p0 = np.concatenate([seed_p0, np.array(p0s)])

    auto, auto_p0, auto_res = auto_seeds(
        ref,
        cur,
        grid,
        zncc_min=zncc_min,
        tol=tol,
        max_iter=max_iter,
        max_tries=MAX_SEED_TRIES,
        skip=seed_idx,
        **kw,
    )
    seed_idx = np.concatenate([seed_idx, auto])
    seed_p0 = np.concatenate([seed_p0, auto_p0])
    sin_semilla = ~np.isin(labels[resp_idx], labels[seed_idx])  # respaldo de initial (D-057)
    seed_idx = np.concatenate([seed_idx, resp_idx[sin_semilla]])
    seed_p0 = np.concatenate([seed_p0, resp_p0[sin_semilla]])

    res = propagate(ref, cur, grid, seed_idx, seed_p0, zncc_min=zncc_min, tol=tol, max_iter=max_iter, **kw)
    parameters = {
        "subset": int(subset),
        "step": grid.step,
        "order": order,
        "degree": degree,
        "tol": tol,
        "max_iter": max_iter,
        "zncc_min": zncc_min,
        "grid_origin": [int(grid.origin[0]), int(grid.origin[1])],
        "seeds": None if user is None else [[int(grid.x[k]), int(grid.y[k])] for k in user.tolist()],
        "auto_seeds": [
            {"x": int(grid.x[k]), "y": int(grid.y[k]), "method": r.method}
            for k, r in zip(auto.tolist(), auto_res, strict=True)
        ],
        "initial": initial is not None,
        "initial_sha256": None if initial is None else initial.sha256(),
        "seed_max_tries": MAX_SEED_TRIES,
        "roi": roi is not None,
    }
    return Dic2DResult(
        x=grid.x.copy(),
        y=grid.y.copy(),
        p=res.p,
        znssd=res.znssd,
        iterations=res.iterations,
        status=res.status,
        sigma_formal=res.sigma_formal,
        grid_shape=grid.shape,
        parameters=parameters,
        roi=roi,
    )
