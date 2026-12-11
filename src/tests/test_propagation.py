"""Rejilla, ROI y propagación guiada por fiabilidad (T-12; ``dic2d/propagation.py``, ``rdic::propagate``,
Anexo A.6, D-038 y D-047)."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import displacement_ref
from richelieu_dic.dic2d import propagation as pr
from richelieu_dic.dic2d.icgn import MARGIN, norm_scale
from richelieu_dic.synthetic import Affine, Camera, Sinusoidal, Translation, generate_speckle, render_image
from richelieu_dic.synthetic.deformation import Deformation

needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión compilada")

SIZE = 192
SUBSET = 25
TRUTH_TOL = 0.1  # px (umbral de E-10)
TOL = 1e-4


# --- Escena ---------------------------------------------------------------------------------------


def _render(pattern, deformation, shape, seed):
    return render_image(pattern, deformation, shape, Camera(), rng=np.random.default_rng(seed))


@pytest.fixture(scope="module")
def scene():
    shape = (SIZE, SIZE)
    pattern = generate_speckle(shape, 4.0, rng=np.random.default_rng(12))
    cache = {}

    def cur(name, deformation):
        if name not in cache:
            cache[name] = _render(pattern, deformation, shape, 50 + len(cache))
        return cache[name]

    return _render(pattern, None, shape, 1), cur


AFIN = Translation(2.3, -1.7) + Affine.from_strain(exx=0.01, eyy=-0.004, exy=0.002, center=(96.0, 96.0))
SUAVE = AFIN + Sinusoidal(amplitude=0.6, wavelength=300.0, component="y", along="x")


def _truth(deformation, grid):
    u, v = deformation.displacement(grid.x, grid.y)
    return u, v


def _err(res, deformation, grid):
    u, v = _truth(deformation, grid)
    return np.hypot(res.p[:, 0] - u, res.p[:, 1] - v)


def _seeds(ref, cur, grid, order=1):
    s, p0, _ = pr.auto_seeds(ref, cur, grid, order=order)
    return s, p0


def _observable(deformation, grid, shape, subset=SUBSET, degree=3):
    """POI cuya huella deformada (las 4 esquinas del subset, exacto en una afín) cae a ≥ el margen de D-041."""
    m, mg = subset // 2, MARGIN[degree]
    h, w = shape
    ok = np.ones(grid.x.size, dtype=bool)
    for cx in (-m, m):
        for cy in (-m, m):
            u, v = deformation.displacement(grid.x + cx, grid.y + cy)
            xx, yy = grid.x + cx + u, grid.y + cy + v
            ok &= (xx >= mg) & (xx <= w - 1 - mg) & (yy >= mg) & (yy <= h - 1 - mg)
    return ok


def _roi_u_y_barra(shape):
    """Dos componentes: una U (brazos en x 24–48 y 96–120, base en y 120–136) y una barra (x 144–168) con un
    agujero (x 152–160, y 88–96). Entre ellas, las columnas 128 y 136 quedan fuera."""
    roi = np.zeros(shape, dtype=bool)
    roi[24:137, 24:49] = True
    roi[24:137, 96:121] = True
    roi[120:137, 24:121] = True
    roi[24:169, 144:169] = True
    roi[88:97, 152:161] = False
    return roi


# --- 1. C++ = referencia ---------------------------------------------------------------------------


def _compare(a, b, order):
    assert np.array_equal(a.status, b.status)
    ok = a.status == 0
    s = norm_scale(order, SUBSET)
    d = np.linalg.norm((a.p[ok] - b.p[ok]) * s, axis=1)
    assert d.max(initial=0.0) <= 10 * TOL  # criterio 1 de T-12
    # Diagnóstico, más estricto (medido ≤ 9e-15): mismo orden de proceso, mismos padres y mismas iteraciones.
    # Detecta un cambio del orden del montículo o de la transferencia en una sola de las dos versiones. Solo
    # fallaría por un empate de ZNSSD a 1e-14, improbable con estas escenas fijas.
    assert d.max(initial=0.0) <= 1e-10
    assert np.array_equal(a.iterations, b.iterations)
    zk = (a.status == 0) | (a.status == pr.STATUS_LOW_ZNCC)
    assert np.all(np.abs(a.znssd[zk] - b.znssd[zk]) <= 1e-12 * np.abs(a.znssd[zk]))
    assert np.all(np.isnan(a.p[~ok])) and np.all(np.isnan(b.p[~ok]))
    return float(d.max(initial=0.0))


@needs_core
@pytest.mark.parametrize(("name", "deformation", "order", "roi"), [
    ("afin", AFIN, 1, False),
    ("suave", SUAVE, 2, False),
    ("afin", AFIN, 1, True),
])  # fmt: skip
def test_cpp_igual_a_referencia(scene, name, deformation, order, roi):
    ref, cur = scene
    img = cur(name, deformation)
    grid = pr.make_grid(ref.shape, roi=_roi_u_y_barra(ref.shape) if roi else None)
    seeds, p0 = _seeds(ref, img, grid, order)
    assert seeds.size == (2 if roi else 1)
    a = pr.propagate_ref(ref, img, grid, seeds, p0, order=order)
    b = pr.propagate(ref, img, grid, seeds, p0, order=order)
    d = _compare(a, b, order)
    print(f"{name}, orden {order}, roi {roi}: max ‖s·Δp‖ = {d:.2e}")


# --- 2. ROI conexa con deformación afín -------------------------------------------------------------


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("fn", [pr.propagate_ref, pr.propagate])
def test_roi_conexa_afin(scene, fn, order):
    ref, cur = scene
    img = cur("afin", AFIN)
    grid = pr.make_grid(ref.shape)
    assert np.all(_observable(AFIN, grid, ref.shape))
    seeds, p0 = _seeds(ref, img, grid, order)
    r = fn(ref, img, grid, seeds, p0, order=order)
    assert np.all(r.status == 0)
    assert _err(r, AFIN, grid).max() <= TRUTH_TOL
    H = AFIN.grad(grid.x, grid.y)
    assert np.median(np.abs(r.p[:, 2] - H[:, 0, 0])) <= 1e-3  # derivadas razonables (no es un criterio)
    assert np.all(np.isfinite(r.sigma_formal)) and np.all(r.iterations > 0)


# --- 3. ROI en U, con agujero y en dos componentes --------------------------------------------------


@pytest.mark.parametrize("fn", [pr.propagate_ref, pr.propagate])
def test_roi_u_agujero_y_semillas(scene, fn):
    ref, cur = scene
    img = cur("afin", AFIN)
    roi = _roi_u_y_barra(ref.shape)
    grid = pr.make_grid(ref.shape, roi=roi)
    labels = pr.component_labels(grid)
    assert labels.max() == 2
    seeds, p0 = _seeds(ref, img, grid)
    in_u = labels == labels[0]  # el POI (24, 24) está en la U
    assert in_u[0] and grid.x[0] == 24 and grid.y[0] == 24
    # Una semilla en la U: se recorre entera (el brazo derecho solo se alcanza por la base); el resto, 6.
    s_u = [k for k in seeds.tolist() if in_u[k]]
    i_u = seeds.tolist().index(s_u[0])
    r1 = fn(ref, img, grid, np.array(s_u), p0[[i_u]])
    assert np.all(r1.status[in_u] == 0)
    assert np.all(r1.status[~in_u] == pr.STATUS_UNREACHED)
    assert np.all(np.isnan(r1.p[~in_u])) and np.all(np.isnan(r1.znssd[~in_u]))
    assert np.all(r1.iterations[~in_u] == 0)
    # Con las semillas automáticas (una por componente), todo lo elegible; lo no elegible, 6.
    r2 = fn(ref, img, grid, seeds, p0)
    assert np.all(r2.status[grid.eligible] == 0)
    assert np.all(r2.status[~grid.eligible] == pr.STATUS_UNREACHED)
    assert _err(r2, AFIN, grid)[grid.eligible].max() <= TRUTH_TOL
    # Los POI del agujero no son elegibles.
    hole = (grid.x >= 152) & (grid.x <= 160) & (grid.y >= 88) & (grid.y <= 96)
    assert hole.sum() == 4 and not np.any(grid.eligible[hole])


def test_auto_seeds_skip(scene):
    ref, cur = scene
    img = cur("afin", AFIN)
    grid = pr.make_grid(ref.shape, roi=_roi_u_y_barra(ref.shape))
    labels = pr.component_labels(grid)
    s, _, res = pr.auto_seeds(ref, img, grid, skip=[0])  # el POI 0 está en la U
    assert s.size == 1 and labels[s[0]] != labels[0] and len(res) == 1


# --- 4. Rotación de 10° ----------------------------------------------------------------------------

SIZE_ROT = 384


@pytest.fixture(scope="module")
def scene_rot():
    shape = (SIZE_ROT, SIZE_ROT)
    pattern = generate_speckle(shape, 4.0, rng=np.random.default_rng(21))
    return shape, pattern, _render(pattern, None, shape, 2)


@needs_core
@pytest.mark.parametrize(("grados", "t"), [(10.0, (0.0, 0.0)), (-10.0, (0.0, 0.0)), (-10.0, (40.0, -30.0))])
def test_rotacion_10_grados(scene_rot, grados, t):
    shape, pattern, ref = scene_rot
    c = (SIZE_ROT / 2, SIZE_ROT / 2)
    d = Affine.from_strain(rotation=math.radians(grados), center=c, t=t)
    img = _render(pattern, d, shape, 3)
    grid = pr.make_grid(shape)
    seeds, p0 = _seeds(ref, img, grid)
    r = pr.propagate(ref, img, grid, seeds, p0)
    obs = _observable(d, grid, shape)
    good = (r.status == 0) & (_err(r, d, grid) <= TRUTH_TOL)
    frac = good[obs].mean()
    falsos = int(np.sum((r.status == 0) & ~(_err(r, d, grid) <= TRUTH_TOL)))
    print(f"{grados}°, t = {t}: válidos {good[obs].sum()}/{obs.sum()} ({100 * frac:.2f} %), falsos {falsos}")
    assert frac >= 0.999
    assert falsos == 0


# --- 5. Discontinuidad -----------------------------------------------------------------------------


class _Salto(Deformation):
    """Salto de ``s`` px en ``u`` a lo largo de la recta ``X = x0`` (más una traslación pequeña)."""

    def __init__(self, x0: float, s: float):
        self.x0, self.s = x0, s

    def displacement(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.where(X > self.x0, self.s, 0.0) + 0.3, np.full(X.shape, -0.2)

    def grad(self, X, Y):
        return np.zeros(np.shape(X) + (2, 2))

    def hess(self, X, Y):
        return np.zeros(np.shape(X) + (2, 2, 2))

    def inverse(self, x, y, tol=1e-10, max_iter=50):
        x = np.asarray(x, dtype=np.float64)
        Xb = x - 0.3 - self.s
        return np.where(Xb > self.x0, Xb, x - 0.3), np.asarray(y, dtype=np.float64) + 0.2

    def max_stretch(self, domain=None):
        return 1.0

    def describe(self):
        return {"type": "_Salto", "x0": self.x0, "s": self.s}


@needs_core
def test_discontinuidad_no_contamina(scene):
    ref, cur = scene
    d = _Salto(100.5, 5.0)
    img = cur("salto", d)
    grid = pr.make_grid(ref.shape)
    seeds, p0 = _seeds(ref, img, grid)
    r = pr.propagate(ref, img, grid, seeds, p0)
    dist = np.abs(grid.x - d.x0)
    lejos = (dist > SUBSET // 2 + grid.step) & _observable(d, grid, ref.shape)  # a la derecha, u = 5,3 px
    cruza = dist < SUBSET // 2
    err = _err(r, d, grid)
    assert np.all(r.status[lejos] == 0) and err[lejos].max() <= TRUTH_TOL
    z_lejos = np.median(r.znssd[lejos])
    zc = r.znssd[cruza]
    print(
        f"cruzan {cruza.sum()}: estados {np.unique(r.status[cruza], return_counts=True)}, "
        f"error máx {np.nanmax(err[cruza]):.2f} px, ZNSSD {np.nanmin(zc):.3g}–{np.nanmax(zc):.3g} "
        f"(mediana lejos {z_lejos:.3g})"
    )


# --- 6. Reproducibilidad ---------------------------------------------------------------------------


def _same(a, b):
    for f in ("p", "znssd", "sigma_formal"):
        assert np.array_equal(getattr(a, f), getattr(b, f), equal_nan=True)
    assert np.array_equal(a.status, b.status) and np.array_equal(a.iterations, b.iterations)


@pytest.mark.parametrize("fn", [pr.propagate_ref, pr.propagate])
def test_doble_ejecucion_y_semillas_permutadas(scene, fn):
    ref, cur = scene
    img = cur("afin", AFIN)
    grid = pr.make_grid(ref.shape, roi=_roi_u_y_barra(ref.shape))
    seeds, p0 = _seeds(ref, img, grid)
    a = fn(ref, img, grid, seeds, p0)
    b = fn(ref, img, grid, seeds, p0)
    c = fn(ref, img, grid, seeds[::-1].copy(), p0[::-1].copy())
    _same(a, b)
    _same(a, c)


_SCRIPT = """
import json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import test_propagation as t
from richelieu_dic.dic2d import propagation as pr
from richelieu_dic.synthetic import generate_speckle
shape = (t.SIZE, t.SIZE)
pattern = generate_speckle(shape, 4.0, rng=np.random.default_rng(12))
ref = t._render(pattern, None, shape, 1)
img = t._render(pattern, t.AFIN, shape, 50)
grid = pr.make_grid(shape)
s, p0, _ = pr.auto_seeds(ref, img, grid)
r = pr.propagate(ref, img, grid, s, p0)
print(json.dumps([s.tolist(), [v.hex() for v in r.p.ravel()], r.status.tolist(), r.iterations.tolist()]))
"""


@needs_core
def test_dos_procesos_identicos():
    out = []
    for _ in range(2):
        res = subprocess.run(
            [sys.executable, "-c", _SCRIPT, str(Path(__file__).parent)],
            check=False,
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert res.returncode == 0, res.stderr
        out.append(json.loads(res.stdout.strip().splitlines()[-1]))
    assert out[0] == out[1]


# --- Umbral de ZNCC (estado 5) --------------------------------------------------------------------


@pytest.mark.parametrize("fn", [pr.propagate_ref, pr.propagate])
def test_umbral_zncc_estado_5(scene, fn):
    ref, cur = scene
    img = cur("afin", AFIN)
    grid = pr.make_grid(ref.shape)
    seeds, p0 = _seeds(ref, img, grid)
    r = fn(ref, img, grid, seeds, p0, zncc_min=1.0)
    k = int(seeds[0])
    assert r.status[k] == pr.STATUS_LOW_ZNCC and np.isfinite(r.znssd[k]) and r.iterations[k] > 0
    assert np.all(np.isnan(r.p[k])) and np.all(np.isnan(r.sigma_formal[k]))
    others = np.arange(grid.x.size) != k
    assert np.all(r.status[others] == pr.STATUS_UNREACHED)


# --- 7. Rejilla y transferencia --------------------------------------------------------------------


@pytest.mark.parametrize(("degree", "lo"), [(3, 18), (5, 22)])
def test_rejilla_anclada_y_margenes(degree, lo):
    g = pr.make_grid((100, 130), subset=25, step=8, degree=degree)
    xs = np.unique(g.x)
    ys = np.unique(g.y)
    assert np.all(xs % 8 == 0) and np.all(ys % 8 == 0)
    assert xs.min() == 8 * math.ceil(lo / 8) and xs.max() == 8 * ((129 - lo) // 8)
    assert ys.min() == 8 * math.ceil(lo / 8) and ys.max() == 8 * ((99 - lo) // 8)
    assert g.shape == (ys.size, xs.size) and g.x.size == ys.size * xs.size
    assert g.origin == (int(xs.min()), int(ys.min())) and np.all(g.eligible)
    assert g.x[1] - g.x[0] == 8 and g.y[g.shape[1]] - g.y[0] == 8  # orden de filas
    h = pr.make_grid((100, 130), subset=25, step=8, degree=degree, grid_origin=(3, -5))
    assert np.all(np.unique(h.x) % 8 == 3) and np.all(np.unique(h.y) % 8 == 3)  # −5 ≡ 3 (mód 8)
    assert np.unique(h.x).min() >= lo and np.unique(h.x).max() <= 129 - lo
    assert np.unique(h.x).min() - 8 < lo


def test_rejilla_roi_por_el_centro():
    roi = np.zeros((100, 100), dtype=bool)
    roi[40, 40] = True  # solo el píxel del centro de un POI
    g = pr.make_grid((100, 100), roi=roi)
    assert g.eligible.sum() == 1 and g.x[g.eligible][0] == 40 and g.y[g.eligible][0] == 40


def test_argumentos_invalidos(scene):
    ref, cur = scene
    img = cur("afin", AFIN)
    for kw in (
        {"step": 0},
        {"subset": 24},
        {"degree": 4},
        {"grid_origin": (0.5, 0)},
        {"roi": np.ones((5, 5))},
    ):
        with pytest.raises(ValueError):
            pr.make_grid(ref.shape, **kw)
    with pytest.raises(ValueError):
        pr.make_grid((30, 30))  # no cabe ningún POI
    grid = pr.make_grid(ref.shape, roi=_roi_u_y_barra(ref.shape))
    p0 = np.zeros((1, 6))
    no_eleg = int(np.flatnonzero(~grid.eligible)[0])
    for fn in (pr.propagate_ref, pr.propagate):
        with pytest.raises(ValueError):
            fn(ref, img, grid, [0, 0], np.zeros((2, 6)))  # repetidas
        with pytest.raises(ValueError):
            fn(ref, img, grid, [no_eleg], p0)
        with pytest.raises(ValueError):
            fn(ref, img, grid, [grid.x.size], p0)
        with pytest.raises(ValueError):
            fn(ref, img, grid, [0], np.zeros((1, 12)))
        with pytest.raises(ValueError):
            fn(ref, img, grid, [0], p0, zncc_min=2.0)
        with pytest.raises(ValueError):
            fn(ref, img[:-1], grid, [0], p0)
        with pytest.raises(ValueError):
            fn(ref, img, pr.make_grid(ref.shape, subset=15), [0], p0)  # rejilla de otro subset
        with pytest.raises(TypeError):
            fn(ref, img, "rejilla", [0], p0)


@pytest.mark.parametrize("order", [1, 2])
def test_transfer_params(order):
    rng = np.random.default_rng(order)
    p = rng.normal(0.0, [2, 2, 0.01, 0.01, 0.01, 0.01, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3][: 6 * order])
    for dx, dy in ((8.0, 0.0), (0.0, -8.0), (-16.0, 24.0)):
        q = pr.transfer_params(p, dx, dy, order)
        u, v = displacement_ref(p, dx, dy, order)
        assert abs(q[0] - u) <= 1e-12 and abs(q[1] - v) <= 1e-12
        h = 1e-3
        ua, va = displacement_ref(p, dx + h, dy, order)
        ub, vb = displacement_ref(p, dx - h, dy, order)
        uc, vc = displacement_ref(p, dx, dy + h, order)
        ud, vd = displacement_ref(p, dx, dy - h, order)
        num = [(ua - ub) / (2 * h), (uc - ud) / (2 * h), (va - vb) / (2 * h), (vc - vd) / (2 * h)]
        assert np.allclose(q[2:6], num, rtol=0, atol=1e-9)
        assert np.array_equal(q[6:], p[6:])
        if core.HAVE_CORE:
            assert np.array_equal(core._core.transfer_params(p, dx, dy), q)


def test_transfer_params_afin_exacta():
    d = Affine.from_strain(exx=0.02, eyy=-0.01, exy=0.005, rotation=0.2, center=(50.0, 60.0), t=(3.0, -1.0))
    X, Y = np.array([40.0, 48.0]), np.array([30.0, 30.0])
    u, v = d.displacement(X, Y)
    H = d.grad(X, Y)
    p = [np.array([u[i], v[i], H[i, 0, 0], H[i, 0, 1], H[i, 1, 0], H[i, 1, 1]]) for i in range(2)]
    assert np.max(np.abs(pr.transfer_params(p[0], 8.0, 0.0) - p[1])) <= 1e-12
    with pytest.raises(ValueError):
        pr.transfer_params(np.zeros(7), 1.0, 1.0)
