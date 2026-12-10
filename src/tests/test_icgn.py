"""IC-GN de referencia (T-08): criterios de aceptación 1–8 de ``plan_etapa2.md`` y D-043."""

from __future__ import annotations

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import IcgnResult, icgn_ref
from richelieu_dic.dic2d.icgn import (
    MARGIN,
    STATUS_CONSTANT,
    STATUS_CONVERGED,
    STATUS_DIVERGED,
    STATUS_MAX_ITER,
    STATUS_OUTSIDE,
    STATUS_SINGULAR,
    fagn_ref,
    subset_offsets,
)
from richelieu_dic.dic2d.interpolation import bspline_prefilter_ref, bspline_value_ref
from richelieu_dic.dic2d.shape import displacement_ref
from richelieu_dic.synthetic import Camera, Translation, generate_speckle, render_irradiance

SIZE = 200
POIS = [(100.0, 80.0), (100.5, 80.25)]  # entero y no entero (criterio 4)
P_AFFINE = np.array([3.37, -2.15, 0.010, 0.005, -0.004, -0.008])
P_QUAD = np.array([3.37, -2.15, 0.010, 0.005, -0.004, -0.008, 2e-4, -1e-4, 1.5e-4, 1e-4, -2e-4, 5e-5])

# Imagen analítica: 6 cosenos con periodos de 16 a 40 px en direcciones distintas (criterio 1)
_PERIODS = (16.0, 19.0, 23.0, 28.0, 34.0, 40.0)
_ANGLES = np.deg2rad([5.0, 65.0, 125.0, 35.0, 95.0, 155.0])
_PHASES = (0.3, 1.9, 4.1, 2.7, 5.5, 0.9)


def analytic(X, Y):
    out = np.full(np.shape(X), 2000.0)
    for T, a, ph in zip(_PERIODS, _ANGLES, _PHASES, strict=True):
        out = out + 300.0 * np.cos(2 * np.pi / T * (np.cos(a) * X + np.sin(a) * Y) + ph)
    return out


def inverse_warp(p, xc, yc, x, y):
    """Resuelve ``X + d(X − X_c; p) = x`` por Newton con el jacobiano analítico."""
    order = 1 if p.size == 6 else 2
    X, Y = x.copy(), y.copy()
    for _ in range(50):
        dX, dY = X - xc, Y - yc
        ux, uy = displacement_ref(p, dX, dY, order)
        rx, ry = X + ux - x, Y + uy - y
        if max(np.abs(rx).max(), np.abs(ry).max()) < 1e-12:
            return X, Y
        a = 1 + p[2] + (p[6] * dX + p[10] * dY if order == 2 else 0)
        b = p[3] + (p[7] * dY + p[10] * dX if order == 2 else 0)
        c = p[4] + (p[8] * dX + p[11] * dY if order == 2 else 0)
        d = 1 + p[5] + (p[9] * dY + p[11] * dX if order == 2 else 0)
        det = a * d - b * c
        X = X - (d * rx - b * ry) / det
        Y = Y - (-c * rx + a * ry) / det
    raise RuntimeError("inverse_warp no converge")


def analytic_pair(p, xc, yc, size=SIZE):
    """Referencia y deformada exactas: ``g(x) = f(X)`` con ``x = X + d(X − X_c; p)``."""
    yy, xx = np.mgrid[0:size, 0:size].astype(np.float64)
    X, Y = inverse_warp(p, xc, yc, xx, yy)
    return analytic(xx, yy), analytic(X, Y)


def start(p_true):
    """Inicio a 0,5 px de la verdad, con las derivadas a cero."""
    p0 = np.zeros_like(p_true)
    p0[0] = p_true[0] + 0.3
    p0[1] = p_true[1] - 0.4
    return p0


@pytest.fixture(scope="module", params=POIS, ids=["entero", "no_entero"])
def affine_case(request):
    xc, yc = request.param
    ref, cur = analytic_pair(P_AFFINE, xc, yc)
    return ref, cur, xc, yc


@pytest.fixture(scope="module", params=POIS, ids=["entero", "no_entero"])
def quad_case(request):
    xc, yc = request.param
    ref, cur = analytic_pair(P_QUAD, xc, yc)
    return ref, cur, xc, yc


# -- criterios 1 y 4: deformación exacta en la imagen analítica ----------------------------------------------
def test_afin_orden1(affine_case):
    ref, cur, xc, yc = affine_case
    res = icgn_ref(ref, cur, xc, yc, start(P_AFFINE), order=1)
    assert isinstance(res, IcgnResult)
    assert res.status[0] == STATUS_CONVERGED
    err = res.p[0] - P_AFFINE
    assert np.max(np.abs(err[:2])) <= 1e-4
    assert np.max(np.abs(err[2:6])) <= 1e-5


def test_cuadratica_orden2(quad_case):
    ref, cur, xc, yc = quad_case
    res = icgn_ref(ref, cur, xc, yc, start(P_QUAD), order=2)
    assert res.status[0] == STATUS_CONVERGED
    err = res.p[0] - P_QUAD
    assert np.max(np.abs(err[:2])) <= 1e-3
    assert np.max(np.abs(err[2:6])) <= 1e-4
    assert np.max(np.abs(err[6:])) <= 1e-5


def test_convergencia_casi_cuadratica(affine_case, quad_case):
    """D-043: con el jacobiano centrado y proyectado, ≤ 6 iteraciones hasta 1e-8 px desde 0,5 px."""
    for (ref, cur, xc, yc), p_true, order in ((affine_case, P_AFFINE, 1), (quad_case, P_QUAD, 2)):
        res = icgn_ref(ref, cur, xc, yc, start(p_true), order=order, tol=1e-8, max_iter=50)
        assert res.status[0] == STATUS_CONVERGED
        assert res.iterations[0] <= 6, (order, res.iterations[0])


# -- criterio 2: IC-GN = FA-GN -------------------------------------------------------------------------------
@pytest.mark.parametrize("degree", [3, 5])
def test_icgn_igual_fagn(affine_case, quad_case, degree):
    for (ref, cur, xc, yc), p_true, order in ((affine_case, P_AFFINE, 1), (quad_case, P_QUAD, 2)):
        p0 = start(p_true)
        pi = icgn_ref(ref, cur, xc, yc, p0, order=order, degree=degree, tol=1e-10, max_iter=50).p[0]
        pf = fagn_ref(ref, cur, xc, yc, p0, order=order, degree=degree)[0]
        assert np.all(np.isfinite(pf))
        assert np.max(np.abs(pi[:2] - pf[:2])) <= 1e-5
        assert np.max(np.abs(pi[2:6] - pf[2:6])) <= 1e-6


# -- criterio 3: invarianza afín de intensidad ---------------------------------------------------------------
@pytest.mark.parametrize("order", [1, 2])
def test_invarianza_afin_intensidad(quad_case, order):
    ref, cur, xc, yc = quad_case
    p0 = start(P_QUAD)[: 6 * order]
    a = icgn_ref(ref, cur, xc, yc, p0, order=order, tol=1e-10, max_iter=50)
    b = icgn_ref(ref, 2.5 * cur + 300.0, xc, yc, p0, order=order, tol=1e-10, max_iter=50)
    assert a.status[0] == b.status[0] == STATUS_CONVERGED
    np.testing.assert_allclose(b.p, a.p, rtol=0, atol=1e-9)


# -- criterio 7: ZNSSD devuelta = core.znssd_ref -------------------------------------------------------------
@pytest.mark.parametrize(("order", "degree"), [(1, 3), (2, 3), (2, 5)])
def test_znssd_igual_core(quad_case, order, degree):
    ref, cur, xc, yc = quad_case
    res = icgn_ref(ref, cur, xc, yc, start(P_QUAD)[: 6 * order], order=order, degree=degree, tol=1e-3)
    p = res.p[0]
    dx, dy = subset_offsets(25)
    f = bspline_value_ref(bspline_prefilter_ref(ref, degree), xc + dx, yc + dy, degree)
    ux, uy = displacement_ref(p, dx, dy, order)
    g = bspline_value_ref(bspline_prefilter_ref(cur, degree), xc + dx + ux, yc + dy + uy, degree)
    assert abs(res.znssd[0] - core.znssd_ref(f, g)) <= 1e-12
    assert abs(res.znssd[0] - core.znssd(f, g)) <= 1e-12
    assert 0.0 <= res.znssd[0] <= 4.0


# -- criterio 6: sigma_formal --------------------------------------------------------------------------------
def test_sigma_formal_finito_positivo(affine_case):
    ref, cur, xc, yc = affine_case
    res = icgn_ref(ref, cur, xc, yc, start(P_AFFINE))
    assert np.all(np.isfinite(res.sigma_formal)) and np.all(res.sigma_formal > 0)
    noisy = cur + np.random.default_rng(11).normal(0.0, 20.0, cur.shape)
    res = icgn_ref(ref, noisy, xc, yc, np.r_[start(P_AFFINE), np.zeros(6)], order=2)
    assert res.status[0] == STATUS_CONVERGED
    s = res.sigma_formal[0]
    assert np.all(np.isfinite(s)) and np.all(s > 0)
    # el error de u, v queda dentro de unas pocas sigmas formales
    assert np.all(np.abs(res.p[0, :2] - P_AFFINE[:2]) <= 5 * s[:2])


# -- criterio 5: casos degenerados y argumentos --------------------------------------------------------------
def _grid(size=SIZE):
    return np.mgrid[0:size, 0:size].astype(np.float64)


def _failed(res, status):
    assert res.status.tolist() == [status] * res.status.size
    assert np.all(np.isnan(res.p)) and np.all(np.isnan(res.znssd)) and np.all(np.isnan(res.sigma_formal))


@pytest.mark.parametrize("order", [1, 2])
def test_subset_constante(order):
    img = np.full((SIZE, SIZE), 1234.0)
    _failed(icgn_ref(img, img, 100, 100, np.zeros(6 * order), order=order), STATUS_CONSTANT)


def test_deformada_constante():
    ref = analytic(*_grid()[::-1])
    cur = np.full_like(ref, 500.0)
    _failed(icgn_ref(ref, cur, 100, 100, np.zeros(6)), STATUS_CONSTANT)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("direction", ["x", "y", "diagonal"])
def test_hessiana_singular(order, direction):
    yy, xx = _grid()
    s = {"x": xx, "y": yy, "diagonal": xx + yy}[direction]
    img = 1000.0 + 300.0 * np.cos(2 * np.pi * s / 20.0)
    _failed(icgn_ref(img, img, 100, 100, np.zeros(6 * order), order=order), STATUS_SINGULAR)


@pytest.mark.parametrize("degree", [3, 5])
def test_fuera_de_la_imagen(degree):
    ref, cur = analytic_pair(P_AFFINE, 100.0, 80.0)
    m = MARGIN[degree]
    edge = 12 + m  # primer POI con todo el subset a ≥ m px del borde
    res = icgn_ref(
        ref, ref, [edge - 1, edge, edge - 0.5, SIZE - 1 - edge, SIZE - edge], 100, np.zeros(6), degree=degree
    )
    assert res.status.tolist() == [STATUS_OUTSIDE, 0, STATUS_OUTSIDE, 0, STATUS_OUTSIDE]
    # huella deformada fuera del margen desde el inicio; POI no finito
    _failed(icgn_ref(ref, cur, 100, 100, [80.0, 0, 0, 0, 0, 0], degree=degree), STATUS_OUTSIDE)
    _failed(icgn_ref(ref, cur, np.nan, 100, np.zeros(6), degree=degree), STATUS_OUTSIDE)


def test_divergencia():
    ref, cur = analytic_pair(P_AFFINE, 100.0, 80.0)
    for bad in (np.nan, np.inf):
        _failed(icgn_ref(ref, cur, 100, 80, [bad, 0, 0, 0, 0, 0]), STATUS_DIVERGED)
    # caso real: cosenos de periodo largo (60–110 px) trasladados 30 px (> L = 25 px): el IC-GN se aleja de p0
    # más de L. Control: con 20 px converge a la traslación verdadera.
    yy, xx = _grid(300)

    def waves(shift):
        out = 2000.0
        for T, a in zip((60.0, 80.0, 110.0), np.deg2rad([10.0, 70.0, 130.0]), strict=True):
            out = out + 500.0 * np.cos(2 * np.pi / T * (np.cos(a) * (xx - shift) + np.sin(a) * yy) + T)
        return out

    ok = icgn_ref(waves(0), waves(20), 150, 150, np.zeros(6), max_iter=100)
    assert ok.status[0] == STATUS_CONVERGED and abs(ok.p[0, 0] - 20) < 1e-6
    _failed(icgn_ref(waves(0), waves(30), 150, 150, np.zeros(6), max_iter=100), STATUS_DIVERGED)


def test_sin_converger():
    ref, cur = analytic_pair(P_AFFINE, 100.0, 80.0)
    res = icgn_ref(ref, cur, 100, 80, start(P_AFFINE), max_iter=1)
    _failed(res, STATUS_MAX_ITER)
    assert res.iterations[0] == 1


def test_lote_independiente(affine_case):
    """Cada POI es independiente del lote (D-038) y los fallos no contaminan a los demás."""
    ref, cur, xc, yc = affine_case
    xs = [xc, 3.0, xc + 20, xc]
    ys = [yc, 3.0, yc + 10, yc]
    p0 = np.array([start(P_AFFINE), start(P_AFFINE), start(P_AFFINE), [np.nan] * 6])
    batch = icgn_ref(ref, cur, xs, ys, p0)
    assert batch.status.tolist() == [0, STATUS_OUTSIDE, 0, STATUS_DIVERGED]
    for k in (0, 2):
        single = icgn_ref(ref, cur, xs[k], ys[k], p0[k])
        np.testing.assert_array_equal(batch.p[k], single.p[0])
        assert batch.znssd[k] == single.znssd[0] and batch.iterations[k] == single.iterations[0]
    assert batch.iterations.dtype == np.int16 and batch.status.dtype == np.uint8
    assert batch.p.shape == batch.sigma_formal.shape == (4, 6)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"subset": 24},
        {"subset": 3},
        {"subset": 25.5},
        {"subset": True},
        {"order": 3},
        {"order": True},
        {"degree": 4},
        {"tol": 0.0},
        {"tol": np.nan},
        {"max_iter": 0},
        {"max_iter": 2.5},
    ],
)
def test_argumentos_invalidos(kwargs):
    img = analytic(*_grid()[::-1])
    order = kwargs.get("order", 1)
    n = 12 if order == 2 else 6
    with pytest.raises(ValueError):
        icgn_ref(img, img, 100, 100, np.zeros(n), **kwargs)


def test_formas_invalidas():
    img = analytic(*_grid()[::-1])
    with pytest.raises(ValueError):
        icgn_ref(img, img[:-1], 100, 100, np.zeros(6))
    with pytest.raises(ValueError):
        icgn_ref(img[0], img[0], 100, 100, np.zeros(6))
    with pytest.raises(ValueError):
        icgn_ref(img, img, 100, 100, np.zeros(12), order=1)
    with pytest.raises(ValueError):
        icgn_ref(img, img, 100, 100, np.zeros((2, 6)))  # 2 valores iniciales para 1 POI
    with pytest.raises(ValueError):
        icgn_ref(img, img, [[100]], [[100]], np.zeros(6))


# -- criterio 8: simetría A→B / B→A con speckle sintético ----------------------------------------------------
@pytest.fixture(scope="module")
def speckle_pair():
    shape = (256, 256)
    pattern = generate_speckle(shape, 4.0, rng=np.random.default_rng(2026))
    cam = Camera()
    a = render_irradiance(pattern, None, shape, cam) * 4095.0
    b = render_irradiance(pattern, Translation(0.37, -0.21), shape, cam) * 4095.0
    return a, b


@pytest.mark.parametrize("degree", [3, 5])
def test_simetria(speckle_pair, degree):
    a, b = speckle_pair
    g = np.arange(32.0, 225.0, 16.0)
    X, Y = (c.ravel() for c in np.meshgrid(g, g))
    ab = icgn_ref(a, b, X, Y, [0.0, 0.0, 0, 0, 0, 0], degree=degree)
    ba = icgn_ref(b, a, X, Y, [0.0, 0.0, 0, 0, 0, 0], degree=degree)
    assert np.all(ab.status == 0) and np.all(ba.status == 0)
    assert abs(np.mean(ab.p[:, 0] + ba.p[:, 0])) <= 0.002
    assert abs(np.mean(ab.p[:, 1] + ba.p[:, 1])) <= 0.002
    # y la traslación se recupera (sin ruido; el sesgo de interpolación es ≪ 0,01 px)
    assert abs(np.mean(ab.p[:, 0]) - 0.37) <= 0.01 and abs(np.mean(ab.p[:, 1]) + 0.21) <= 0.01
