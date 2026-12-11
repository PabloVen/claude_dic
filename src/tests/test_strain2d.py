"""T-16: gradiente por ajuste de plano (``dic2d/strain.py``, D-051)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from richelieu_dic.dic2d import Dic2DResult, correlate
from richelieu_dic.dic2d.strain import PlaneFitGradient, plane_fit_gradient_ref
from richelieu_dic.synthetic import Affine, Camera, generate_speckle, render_image, strain_tensors


def _resultado(u_fn, v_fn, *, ny=15, nx=13, step=8, origin=(30, 41), order=1, subset=25):
    xs = origin[0] + step * np.arange(nx)
    ys = origin[1] + step * np.arange(ny)
    X, Y = np.meshgrid(xs.astype(float), ys.astype(float))
    x, y = X.ravel(), Y.ravel()
    n = 6 * order
    p = np.zeros((x.size, n))
    p[:, 0] = u_fn(x, y)
    p[:, 1] = v_fn(x, y)
    return Dic2DResult(
        x=x,
        y=y,
        p=p,
        znssd=np.zeros(x.size),
        iterations=np.full(x.size, 3, dtype=np.int16),
        status=np.zeros(x.size, dtype=np.uint8),
        sigma_formal=np.zeros((x.size, n)),
        grid_shape=(ny, nx),
        parameters={"subset": subset, "step": step, "order": order},
    )


def _sigma_teorica(sigma, step, n):
    return sigma / (step * math.sqrt(n * n * (n * n - 1) / 12))


# --- Criterio 1: exacta con campos afines ------------------------------------------------------


HT = np.array([[0.012, -0.0035], [0.0021, -0.004]])
T0 = np.array([1.7, -2.4])


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize(("step", "n_w"), [(8, 7), (8, 3), (4, 5), (4, 7)])
def test_exacta_con_campo_afin(order, step, n_w):
    r = _resultado(
        lambda x, y: T0[0] + HT[0, 0] * x + HT[0, 1] * y,
        lambda x, y: T0[1] + HT[1, 0] * x + HT[1, 1] * y,
        step=step,
        order=order,
    )
    g = plane_fit_gradient_ref(r, n_w)
    assert isinstance(g, PlaneFitGradient)
    c = n_w // 2
    assert g.valid.sum() == (15 - 2 * c) * (13 - 2 * c)
    assert np.max(np.abs(g.H[g.valid] - HT)) <= 1e-12
    t = g.tensors()
    ref = strain_tensors(HT)
    for k in ("green_lagrange", "hencky", "engineering"):
        assert np.max(np.abs(t[k][g.valid] - ref[k])) <= 1e-12, k
        assert np.all(np.isnan(t[k][~g.valid]))


def test_componentes_no_traspuestas():
    # solo ∂u/∂Y ≠ 0: debe aparecer en H[0, 1]
    r = _resultado(lambda x, y: 0.003 * y, lambda x, y: 0.0 * x)
    g = plane_fit_gradient_ref(r, 5)
    H = g.H[g.valid]
    assert np.allclose(H[:, 0, 1], 0.003, atol=1e-14) and np.allclose(
        H[:, [0, 1, 1], [0, 0, 1]], 0.0, atol=1e-14
    )


def test_ventana_centrada_en_el_poi():
    # campo cuadrático en X: la pendiente ajustada en una ventana simétrica es la derivada en el centro
    a = 1e-4
    r = _resultado(lambda x, y: a * x * x, lambda x, y: 0.0 * x, step=8)
    g = plane_fit_gradient_ref(r, 5)
    assert np.max(np.abs(g.H[g.valid, 0, 0] - 2 * a * g.x[g.valid])) <= 1e-12


# --- Criterio 2: ruido blanco --------------------------------------------------------------------


@pytest.mark.parametrize(("step", "n_w", "esperado"), [(8, 7, 89.3), (4, 5, 353.6)])
def test_ruido_blanco_formula_etapa0(step, n_w, esperado):
    sigma = 0.01
    k = 100  # 100 × 100 = 10⁴ ventanas independientes
    n = k * n_w
    rng = np.random.default_rng(20261211)
    r = _resultado(lambda x, y: 0 * x, lambda x, y: 0 * x, ny=n, nx=n, step=step, origin=(0, 0))
    r.p[:, :2] = rng.normal(0.0, sigma, (n * n, 2))
    g = plane_fit_gradient_ref(r, n_w)
    c = n_w // 2
    idx = ((np.arange(k) * n_w + c)[:, None] * n + (np.arange(k) * n_w + c)[None, :]).ravel()
    H = g.H[idx]
    assert np.all(g.valid[idx])
    teor = _sigma_teorica(sigma, step, n_w)
    assert abs(teor * 1e6 - esperado) < 0.05
    for i in range(2):
        for j in range(2):
            s = H[:, i, j].std(ddof=1)
            print(f"paso {step}, ventana {n_w}, H[{i},{j}]: σ {s * 1e6:.1f} µε (teoría {teor * 1e6:.1f})")
            assert abs(s / teor - 1) <= 0.03
            assert abs(H[:, i, j].mean()) <= 4 * teor / math.sqrt(idx.size)


# --- Criterio 3: VSG -------------------------------------------------------------------------------


@pytest.mark.parametrize(("subset", "step", "n_w", "vsg_px"), [(25, 8, 7, 73), (21, 4, 5, 37)])
def test_vsg(subset, step, n_w, vsg_px):
    r = _resultado(lambda x, y: 0 * x, lambda x, y: 0 * x, step=step, subset=subset)
    g = plane_fit_gradient_ref(r, n_w)
    assert g.vsg_px == vsg_px and g.vsg_mm is None
    assert (g.window, g.step, g.subset) == (n_w, step, subset)
    g = plane_fit_gradient_ref(r, n_w, scale=0.075)
    assert g.vsg_mm == pytest.approx(vsg_px * 0.075, rel=1e-15)


# --- Criterio 4: NaN -------------------------------------------------------------------------------


@pytest.mark.parametrize("p_finito", [False, True])
def test_poi_no_convergido_anula_sus_ventanas(p_finito):
    ny, nx, n_w = 15, 13, 5
    r = _resultado(lambda x, y: 0.01 * x, lambda x, y: -0.002 * y, ny=ny, nx=nx)
    i0, j0 = 7, 6
    k = i0 * nx + j0
    r.status[k] = 5
    if not p_finito:
        r.p[k] = np.nan
    g = plane_fit_gradient_ref(r, n_w)
    c = n_w // 2
    I, J = np.divmod(np.arange(ny * nx), nx)
    interior = (I >= c) & (I < ny - c) & (J >= c) & (J < nx - c)
    contiene = (np.abs(I - i0) <= c) & (np.abs(J - j0) <= c)
    assert np.array_equal(g.valid, interior & ~contiene)
    assert np.array_equal(g.valid, np.all(np.isfinite(g.H), axis=(1, 2)))
    assert np.all(np.isnan(g.H[~g.valid]))
    assert (interior & contiene).sum() == n_w * n_w


# --- Criterio 5: de extremo a extremo ----------------------------------------------------------------


def test_extremo_a_extremo_afin():
    shape, centro = (256, 256), (127.5, 127.5)
    pattern = generate_speckle(shape, 4.0, rng=10)
    cam = Camera()
    ref = render_image(pattern, None, shape, cam, rng=1)
    d = Affine.from_strain(exx=0.01, eyy=-0.0033, center=centro)
    cur = render_image(pattern, d, shape, cam, rng=2)
    r = correlate(ref, cur)
    g = plane_fit_gradient_ref(r, 7)
    assert g.vsg_px == 73 and g.valid.sum() > 100
    Ht = np.asarray(d.grad(np.array([128.0]), np.array([128.0]))).reshape(2, 2)
    e = (g.H[g.valid] - Ht) * 1e6
    for i in range(2):
        for j in range(2):
            b, s = e[:, i, j].mean(), e[:, i, j].std(ddof=1)
            print(f"H[{i},{j}]: sesgo {b:.1f} µε, σ {s:.1f} µε")
            assert abs(b) <= 100 and s <= 200


# --- Criterio 6: argumentos inválidos ----------------------------------------------------------------


def _base():
    return _resultado(lambda x, y: 0 * x, lambda x, y: 0 * x)


@pytest.mark.parametrize("n_w", [4, 1, 0, -3, 5.0, True, 17])
def test_n_w_invalida(n_w):
    with pytest.raises(ValueError):
        plane_fit_gradient_ref(_base(), n_w)


@pytest.mark.parametrize("scale", [0.0, -0.075, float("nan"), float("inf")])
def test_scale_invalida(scale):
    with pytest.raises(ValueError):
        plane_fit_gradient_ref(_base(), 5, scale=scale)


def test_result_no_es_dic2dresult():
    with pytest.raises(TypeError):
        plane_fit_gradient_ref({"p": 0}, 5)


@pytest.mark.parametrize("caso", ["x desplazada", "y desplazada", "paso distinto", "forma"])
def test_rejilla_irregular(caso):
    r = _base()
    if caso == "x desplazada":
        r.x[20] += 0.5
    elif caso == "y desplazada":
        r.y[40] += 1.0
    elif caso == "paso distinto":
        r.parameters["step"] = 4
    else:
        r.grid_shape = (13, 15)
    with pytest.raises(ValueError):
        plane_fit_gradient_ref(r, 5)
