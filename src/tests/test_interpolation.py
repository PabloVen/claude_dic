"""Tests de la B-spline de referencia (T-04, condición C-1 de la etapa 2; D-039).

Criterio de aceptación en ``docs/plan_etapa2.md``, T-04, puntos 1 a 5.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import ndimage

from richelieu_dic.dic2d import bspline_prefilter_ref, bspline_value_grad_ref, bspline_value_ref
from richelieu_dic.dic2d.interpolation import _POLES, _horizon

DEGREES = [3, 5]

# Tamaños no cuadrados que cubren las dos ramas de la inicialización causal: lados ≤ K (fórmula
# exacta del espejo) y > K (suma truncada). K = 28 en la cúbica y 44 (y 12) en la quíntica.
SHAPES = [(6, 7), (20, 33), (70, 90), (31, 120)]


def _image(shape, seed=0, lo=0.0, hi=255.0):
    return np.random.default_rng(seed).uniform(lo, hi, size=shape)


def test_horizon_values():
    assert _horizon(_POLES[3][0]) == 28
    assert [_horizon(z) for z in _POLES[5]] == [44, 12]


def test_shapes_cover_both_init_branches():
    k_max = max(_horizon(z) for d in DEGREES for z in _POLES[d])
    k_min = min(_horizon(z) for d in DEGREES for z in _POLES[d])
    assert min(min(s) for s in SHAPES) <= k_min
    assert max(max(s) for s in SHAPES) > k_max


@pytest.mark.parametrize("degree", DEGREES)
def test_ramp_border_effect_matches_scipy(degree):
    # Cerca del borde la rampa no se reproduce (espejo); el efecto es el mismo que en SciPy.
    ramp = np.tile(np.arange(120, dtype=np.float64), (8, 1))
    c = bspline_prefilter_ref(ramp, degree)
    c_sp = ndimage.spline_filter(ramp, order=degree, mode="mirror")
    x = np.array([2.5, 5.5, 10.5])
    y = np.full(3, 4.0)
    err = bspline_value_ref(c, x, y, degree) - x
    err_sp = ndimage.map_coordinates(c_sp, [y, x], order=degree, mode="mirror", prefilter=False) - x
    np.testing.assert_allclose(err, err_sp, rtol=1e-6, atol=1e-13)
    assert abs(err[0]) > 1e-3  # el efecto existe: 2 px del borde


# --- 1. Reproduce la imagen en las posiciones enteras ---------------------------------------


@pytest.mark.parametrize("degree", DEGREES)
@pytest.mark.parametrize("shape", SHAPES)
def test_interpolates_samples(degree, shape):
    img = _image(shape, seed=sum(shape))
    c = bspline_prefilter_ref(img, degree)
    rows, cols = np.mgrid[0 : shape[0], 0 : shape[1]]
    f = bspline_value_ref(c, cols, rows, degree)  # x = columna, y = fila (D-016)
    assert np.max(np.abs(f - img)) <= 1e-11 * np.ptp(img)


@pytest.mark.parametrize("degree", DEGREES)
@pytest.mark.parametrize("dtype, hi", [(np.uint8, 255), (np.uint16, 4095)])
def test_integer_images(degree, dtype, hi):
    img = np.random.default_rng(3).integers(0, hi + 1, size=(24, 37)).astype(dtype)
    c = bspline_prefilter_ref(img, degree)
    assert c.dtype == np.float64
    np.testing.assert_array_equal(c, bspline_prefilter_ref(img.astype(np.float64), degree))
    rows, cols = np.mgrid[0:24, 0:37]
    f = bspline_value_ref(c, cols, rows, degree)
    assert np.max(np.abs(f - img)) <= 1e-11 * hi  # sin reescalar


# --- 2. Constante y rampa lineal ------------------------------------------------------------


# Distancia mínima al borde para la rampa (D-039): el espejo convierte la rampa en una «V» y el
# error decae como |z|^d (cúbica: 3e-7 a 10 px y < 1e-12 a 20 px por DN/px de pendiente; quíntica:
# 3e-5 a 10 px y 2e-12 a 30 px). SciPy (mode="mirror") da las mismas cifras.
RAMP_MARGIN = {3: 20, 5: 30}


@pytest.mark.parametrize("degree", DEGREES)
def test_constant_and_ramp(degree):
    h, w = 70, 87
    rows, cols = np.mgrid[0:h, 0:w].astype(np.float64)
    rng = np.random.default_rng(7)
    m = RAMP_MARGIN[degree]
    x = rng.uniform(m, w - 1 - m, 2000)
    y = rng.uniform(m, h - 1 - m, 2000)

    # La constante se reproduce en todo el dominio, bordes incluidos.
    xa = rng.uniform(0, w - 1, 2000)
    ya = rng.uniform(0, h - 1, 2000)
    c = bspline_prefilter_ref(np.full((h, w), 123.25), degree)
    assert np.max(np.abs(bspline_value_ref(c, xa, ya, degree) - 123.25)) <= 1e-10
    f, fx, fy = bspline_value_grad_ref(c, x, y, degree)
    assert np.max(np.abs(f - 123.25)) <= 1e-10
    assert np.max(np.abs(fx)) <= 1e-10 and np.max(np.abs(fy)) <= 1e-10

    a, b, d = 17.0, 1.75, -2.5
    c = bspline_prefilter_ref(a + b * cols + d * rows, degree)
    f, fx, fy = bspline_value_grad_ref(c, x, y, degree)
    assert np.max(np.abs(f - (a + b * x + d * y))) <= 1e-10
    assert np.max(np.abs(fx - b)) <= 1e-10
    assert np.max(np.abs(fy - d)) <= 1e-10


# --- 3. Frente a SciPy ----------------------------------------------------------------------


def _points_with_borders(h, w, n=5000, seed=11):
    rng = np.random.default_rng(seed)
    m = n // 5
    x = np.concatenate(
        [
            rng.uniform(0, w - 1, 2 * m),  # todo el dominio
            rng.uniform(0, 2, m // 2),  # franja de 2 px junto a cada borde
            rng.uniform(w - 3, w - 1, m // 2),
            rng.uniform(0, w - 1, m // 2),
            rng.uniform(0, w - 1, m // 2),
            np.array([0.0, w - 1.0, 0.0, w - 1.0]),  # esquinas exactas
        ]
    )
    y = np.concatenate(
        [
            rng.uniform(0, h - 1, 2 * m),
            rng.uniform(0, h - 1, m // 2),
            rng.uniform(0, h - 1, m // 2),
            rng.uniform(0, 2, m // 2),
            rng.uniform(h - 3, h - 1, m // 2),
            np.array([0.0, 0.0, h - 1.0, h - 1.0]),
        ]
    )
    k = n - x.size  # completar hasta n con puntos en los bordes exactos
    x = np.concatenate([x, rng.choice([0.0, w - 1.0], k)])
    y = np.concatenate([y, rng.uniform(0, h - 1, k)])
    return x, y


@pytest.mark.parametrize("degree", DEGREES)
@pytest.mark.parametrize("shape", [(20, 33), (70, 90)])
def test_matches_scipy(degree, shape):
    h, w = shape
    img = _image(shape, seed=5)
    rng_ = np.ptp(img)
    c = bspline_prefilter_ref(img, degree)
    c_sp = ndimage.spline_filter(img, order=degree, mode="mirror")
    assert np.max(np.abs(c - c_sp)) <= 1e-9 * rng_

    x, y = _points_with_borders(h, w)
    assert x.size == 5000
    f = bspline_value_ref(c, x, y, degree)
    f_sp = ndimage.map_coordinates(c_sp, [y, x], order=degree, mode="mirror", prefilter=False)
    assert np.all(np.isfinite(f))
    assert np.max(np.abs(f - f_sp)) <= 1e-9 * rng_


# --- 4. Gradiente analítico frente a diferencias centrales ----------------------------------


@pytest.mark.parametrize("degree", DEGREES)
def test_gradient_vs_central_differences(degree):
    h, w = 50, 64
    c = bspline_prefilter_ref(_image((h, w), seed=9), degree)
    rng = np.random.default_rng(13)
    x = rng.uniform(10, w - 1 - 10, 3000)
    y = rng.uniform(10, h - 1 - 10, 3000)
    step = 1e-4
    _, fx, fy = bspline_value_grad_ref(c, x, y, degree)
    gx = (bspline_value_ref(c, x + step, y, degree) - bspline_value_ref(c, x - step, y, degree)) / (2 * step)
    gy = (bspline_value_ref(c, x, y + step, degree) - bspline_value_ref(c, x, y - step, degree)) / (2 * step)
    assert np.max(np.abs(fx - gx)) / np.max(np.abs(gx)) <= 1e-6
    assert np.max(np.abs(fy - gy)) / np.max(np.abs(gy)) <= 1e-6


# --- 5. Errores -----------------------------------------------------------------------------


@pytest.mark.parametrize("degree", DEGREES)
@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_non_finite_image_rejected(degree, bad):
    img = _image((20, 20))
    img[4, 7] = bad
    with pytest.raises(ValueError):
        bspline_prefilter_ref(img, degree)


@pytest.mark.parametrize("degree", DEGREES)
def test_too_small_rejected(degree):
    bspline_prefilter_ref(_image((degree + 1, degree + 1)), degree)  # justo el soporte: admitido
    for shape in [(degree, 20), (20, degree)]:
        with pytest.raises(ValueError):
            bspline_prefilter_ref(_image(shape), degree)
    c = np.zeros((degree, 20))
    with pytest.raises(ValueError):
        bspline_value_ref(c, 1.0, 1.0, degree)


@pytest.mark.parametrize("shape", [(30,), (10, 10, 3), ()])
def test_wrong_dimensions_rejected(shape):
    with pytest.raises(ValueError):
        bspline_prefilter_ref(np.ones(shape), 3)


@pytest.mark.parametrize("degree", [0, 1, 2, 4, 6, True, 3.5])
def test_wrong_degree_rejected(degree):
    with pytest.raises(ValueError):
        bspline_prefilter_ref(_image((10, 10)), degree)
    with pytest.raises(ValueError):
        bspline_value_ref(np.zeros((10, 10)), 1.0, 1.0, degree)


def test_non_numeric_image_rejected():
    with pytest.raises(ValueError):
        bspline_prefilter_ref(np.full((8, 8), "a"), 3)


# --- Dominio, convención de ejes y formas ---------------------------------------------------


@pytest.mark.parametrize("degree", DEGREES)
def test_outside_domain_is_nan(degree):
    h, w = 12, 17
    c = bspline_prefilter_ref(_image((h, w)), degree)
    x = np.array([-1e-9, w - 1 + 1e-9, 3.0, 3.0, np.nan, np.inf, 0.0, w - 1.0])
    y = np.array([3.0, 3.0, -1e-9, h - 1 + 1e-9, 3.0, 3.0, 0.0, h - 1.0])
    f, fx, fy = bspline_value_grad_ref(c, x, y, degree)
    for arr in (f, fx, fy):
        assert np.all(np.isnan(arr[:6]))
        assert np.all(np.isfinite(arr[6:]))


@pytest.mark.parametrize("degree", DEGREES)
def test_transpose_consistency(degree):
    img = _image((23, 41), seed=21)
    c = bspline_prefilter_ref(img, degree)
    ct = bspline_prefilter_ref(img.T, degree)
    np.testing.assert_allclose(ct, c.T, rtol=0, atol=1e-12 * np.ptp(img))
    rng = np.random.default_rng(2)
    x = rng.uniform(0, 40, 500)
    y = rng.uniform(0, 22, 500)
    f, fx, fy = bspline_value_grad_ref(c, x, y, degree)
    g, gx, gy = bspline_value_grad_ref(ct, y, x, degree)
    np.testing.assert_allclose(g, f, rtol=0, atol=1e-11 * np.ptp(img))
    np.testing.assert_allclose(gx, fy, rtol=0, atol=1e-10 * np.ptp(img))
    np.testing.assert_allclose(gy, fx, rtol=0, atol=1e-10 * np.ptp(img))


def test_axis_convention_on_ramp():
    # x = columna: una rampa en columnas solo tiene gradiente en x.
    _, cols = np.mgrid[0:45, 0:60].astype(np.float64)
    c = bspline_prefilter_ref(3.0 * cols, 3)
    f, fx, fy = bspline_value_grad_ref(c, 30.25, 22.5, 3)
    assert f == pytest.approx(90.75, abs=1e-10)
    assert fx == pytest.approx(3.0, abs=1e-10)
    assert fy == pytest.approx(0.0, abs=1e-10)


@pytest.mark.parametrize("degree", DEGREES)
def test_broadcast_shapes(degree):
    c = bspline_prefilter_ref(_image((16, 16)), degree)
    xs = np.linspace(1, 14, 5)
    ys = np.linspace(1, 14, 4)[:, None]
    f = bspline_value_ref(c, xs, ys, degree)
    assert f.shape == (4, 5)
    f0, fx0, fy0 = bspline_value_grad_ref(c, 3.5, 4.25, degree)
    assert np.shape(f0) == () and np.shape(fx0) == () and np.shape(fy0) == ()
    assert f[0, 0] == bspline_value_ref(c, xs[0], ys[0, 0], degree)
    empty = bspline_value_ref(c, np.array([]), np.array([]), degree)
    assert empty.shape == (0,)


def test_input_not_modified():
    img = _image((10, 12))
    copy = img.copy()
    bspline_prefilter_ref(img, 5)
    np.testing.assert_array_equal(img, copy)
