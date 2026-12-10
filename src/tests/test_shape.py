"""Funciones de forma de referencia (T-07; D-032, D-042, Anexo A.4 de ``plan_etapa2.md``)."""

from __future__ import annotations

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import (
    compose_inverse_update_ref,
    displacement_ref,
    n_params,
    params_from_deformation,
    params_from_matrix_ref,
    warp_matrix_ref,
)
from richelieu_dic.synthetic import Affine, Sinusoidal, Translation
from richelieu_dic.synthetic.render import ground_truth

P2 = np.array([0.3, -0.2, 0.01, -0.005, 0.004, 0.008, 2e-4, -1e-4, 1.5e-4, 3e-4, -2e-4, 1e-4])
DP2 = np.array([0.05, 0.03, 1e-3, -2e-3, 1.5e-3, 1e-3, 3e-5, -2e-5, 1e-5, 4e-5, -3e-5, 2e-5])


def _subset(half: int):
    g = np.arange(-half, half + 1, dtype=np.float64)
    return np.meshgrid(g, g)


def _warp(p, dx, dy):
    d_x, d_y = displacement_ref(p, dx, dy)
    return dx + d_x, dy + d_y


def _inverse_warp(p, x, y):
    """Resuelve ``ξ + d(ξ; p) = (x, y)`` por Newton con el jacobiano analítico (independiente de la matriz)."""
    p = np.asarray(p, dtype=np.float64)
    q = np.zeros(12)
    q[: p.size] = p
    _, _, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy = q
    xi, eta = x.copy(), y.copy()
    for _ in range(60):
        fx, fy = _warp(p, xi, eta)
        rx, ry = fx - x, fy - y
        a = 1.0 + ux + uxx * xi + uxy * eta
        b = uy + uyy * eta + uxy * xi
        c = vx + vxx * xi + vxy * eta
        d = 1.0 + vy + vyy * eta + vxy * xi
        det = a * d - b * c
        xi = xi - (d * rx - b * ry) / det
        eta = eta - (-c * rx + a * ry) / det
        if max(np.abs(rx).max(), np.abs(ry).max()) < 1e-15:
            break
    return xi, eta


def _composition_error(p, dp, half):
    """Máximo de ``|W(q)(Δ) − W(p)(W(dp)⁻¹(Δ))|`` en el subset, con ``q = compose(p, dp)``."""
    dx, dy = _subset(half)
    q = compose_inverse_update_ref(p, dp)
    qx, qy = _warp(q, dx, dy)
    ex, ey = _warp(p, *_inverse_warp(dp, dx, dy))
    return float(np.max(np.hypot(qx - ex, qy - ey)))


# --- 1. Identidad ------------------------------------------------------------------------------


@pytest.mark.parametrize("order", [1, 2])
def test_identity(order):
    n = n_params(order)
    z = np.zeros(n)
    dx, dy = _subset(5)
    d_x, d_y = displacement_ref(z, dx, dy)
    assert np.all(d_x == 0) and np.all(d_y == 0)
    np.testing.assert_array_equal(warp_matrix_ref(z, order), np.eye(3 if order == 1 else 6))
    np.testing.assert_array_equal(compose_inverse_update_ref(z, z), z)
    p = P2[:n]
    np.testing.assert_allclose(compose_inverse_update_ref(p, z), p, rtol=0, atol=1e-15)
    # componer consigo mismo vuelve a la identidad (W(p) ∘ W(p)⁻¹)
    np.testing.assert_allclose(compose_inverse_update_ref(p, p), z, rtol=0, atol=1e-15)


def test_n_params():
    assert n_params(1) == 6 and n_params(2) == 12


# --- 2. Deformación afín del generador ---------------------------------------------------------


@pytest.mark.parametrize(
    "kw",
    [
        {"exx": 0.01, "eyy": -0.0033},
        {"exx": 0.05, "eyy": -0.02, "exy": 0.01, "rotation": 0.1},
        {"rotation": -0.17, "t": (3.2, -1.5)},
        {"exx": 0.002, "exy": -0.004, "rotation": 0.03, "t": (-0.4, 0.7)},
    ],
)
def test_affine_params_match_ground_truth(kw):
    d = Affine.from_strain(center=(37.0, -12.5), **kw)
    X, Y = np.meshgrid(np.linspace(-50, 80, 7), np.linspace(10, 120, 5))
    gt = ground_truth(d, X, Y)
    for order in (1, 2):
        p = params_from_deformation(d, X, Y, order)
        assert p.shape == X.shape + (n_params(order),)
        np.testing.assert_allclose(p[..., 0], gt.u, rtol=0, atol=1e-12)
        np.testing.assert_allclose(p[..., 1], gt.v, rtol=0, atol=1e-12)
        np.testing.assert_allclose(p[..., 2:6], gt.grad.reshape(X.shape + (4,)), rtol=0, atol=1e-12)
        if order == 2:
            assert np.all(p[..., 6:] == 0)
    # Los parámetros de un POI reproducen la deformación en todo su subset (afín: exacto)
    Xc, Yc = 41.0, 63.0
    p = params_from_deformation(d, Xc, Yc, 1)
    dx, dy = _subset(12)
    d_x, d_y = displacement_ref(p, dx, dy)
    u, v = d.displacement(Xc + dx, Yc + dy)
    np.testing.assert_allclose(d_x, u, rtol=0, atol=1e-12)
    np.testing.assert_allclose(d_y, v, rtol=0, atol=1e-12)


def test_translation_params():
    p = params_from_deformation(Translation(0.25, -1.5), 3.0, 4.0, 2)
    np.testing.assert_array_equal(p, [0.25, -1.5] + [0.0] * 10)


# --- 3. Composición de primer orden ------------------------------------------------------------


@pytest.mark.parametrize("seed", range(5))
def test_first_order_composition_is_exact(seed):
    rng = np.random.default_rng(seed)
    p = np.concatenate([rng.uniform(-3, 3, 2), rng.uniform(-0.05, 0.05, 4)])
    dp = np.concatenate([rng.uniform(-0.5, 0.5, 2), rng.uniform(-0.02, 0.02, 4)])
    assert _composition_error(p, dp, 20) <= 1e-12


def test_first_order_matrix_is_affine():
    M = warp_matrix_ref(P2[:6])
    np.testing.assert_array_equal(M[2], [0.0, 0.0, 1.0])
    np.testing.assert_allclose(params_from_matrix_ref(M, 1), P2[:6], rtol=0, atol=1e-16)


# --- 4. Composición de segundo orden (D-042) ---------------------------------------------------


def test_second_order_matrix_reproduces_warp_and_roundtrip():
    M = warp_matrix_ref(P2)
    np.testing.assert_allclose(params_from_matrix_ref(M, 2), P2, rtol=0, atol=1e-16)
    dx, dy = _subset(12)
    base = np.stack([dx * dx, dx * dy, dy * dy, dx, dy, np.ones_like(dx)])
    out = np.tensordot(M, base, axes=1)
    x, y = _warp(P2, dx, dy)
    np.testing.assert_allclose(out[3], x, rtol=0, atol=1e-12)
    np.testing.assert_allclose(out[4], y, rtol=0, atol=1e-12)
    # filas cuadráticas: el producto truncado en grado 2
    np.testing.assert_allclose(M[5], [0, 0, 0, 0, 0, 1])


def test_second_order_exact_with_first_order_dp():
    dp = DP2.copy()
    dp[6:] = 0.0
    assert _composition_error(P2, dp, 12) <= 1e-12
    assert _composition_error(P2, np.zeros(12), 12) <= 1e-12


def test_second_order_truncation_scaling():
    e = [_composition_error(P2 * f, DP2 * f, 12) for f in (1.0, 0.1, 0.01)]
    assert e[0] / e[1] >= 90 and e[1] / e[2] >= 90  # orden 2 conjunto en (p, dp)
    assert 1e-6 < e[0] < 1e-4  # cifra informativa de D-042: ≈ 2,6e-5 px en el borde de 25 × 25 px
    # Orden 1 en dp con p fijo, en el régimen asintótico (D-042): con dp = DP2 la primera década da 8,5 porque
    # pesa también el término O(|dp|²) de invertir W(dp).
    e = [_composition_error(P2, DP2 * f, 12) for f in (0.1, 0.01, 0.001)]
    assert e[0] / e[1] >= 9 and e[1] / e[2] >= 9


# --- 5. Segundas derivadas con el ½ de D-032 ---------------------------------------------------


@pytest.mark.parametrize(
    ("k", "expected"),
    [
        (6, lambda a, dx, dy: (0.5 * a * dx**2, 0 * dx)),  # uxx
        (7, lambda a, dx, dy: (0.5 * a * dy**2, 0 * dx)),  # uyy
        (8, lambda a, dx, dy: (0 * dx, 0.5 * a * dx**2)),  # vxx
        (9, lambda a, dx, dy: (0 * dx, 0.5 * a * dy**2)),  # vyy
        (10, lambda a, dx, dy: (a * dx * dy, 0 * dx)),  # uxy
        (11, lambda a, dx, dy: (0 * dx, a * dx * dy)),  # vxy
    ],
)
def test_second_derivative_terms(k, expected):
    a = 3e-3
    p = np.zeros(12)
    p[k] = a
    dx, dy = _subset(10)
    d_x, d_y = displacement_ref(p, dx, dy)
    ex, ey = expected(a, dx, dy)
    np.testing.assert_allclose(d_x, ex, rtol=0, atol=1e-15)
    np.testing.assert_allclose(d_y, ey, rtol=0, atol=1e-15)


# --- 6. Sinusoidal: segundas derivadas y Taylor ------------------------------------------------


@pytest.mark.parametrize(("component", "along"), [("x", "x"), ("x", "y"), ("y", "x"), ("y", "y")])
def test_sinusoidal_params_and_taylor(component, along):
    d = Sinusoidal(amplitude=0.3, wavelength=40.0, component=component, along=along, phase=0.4)
    X, Y = np.meshgrid(np.linspace(0, 100, 9), np.linspace(5, 60, 4))
    # hess frente a diferencias centrales de grad
    h = 1e-4
    S = d.hess(X, Y)
    Sx = (d.grad(X + h, Y) - d.grad(X - h, Y)) / (2 * h)
    Sy = (d.grad(X, Y + h) - d.grad(X, Y - h)) / (2 * h)
    np.testing.assert_allclose(S[..., 0], Sx, rtol=0, atol=1e-8)
    np.testing.assert_allclose(S[..., 1], Sy, rtol=0, atol=1e-8)
    p = params_from_deformation(d, X, Y, 2)
    k = 2 * np.pi / 40.0
    s = X if along == "x" else Y
    d2 = -0.3 * k * k * np.sin(k * s + 0.4)
    i = 0 if component == "x" else 1
    idx = {(0, "x"): 6, (0, "y"): 7, (1, "x"): 8, (1, "y"): 9}[(i, along)]
    np.testing.assert_allclose(p[..., idx], d2, rtol=0, atol=1e-12)
    others = [j for j in range(6, 12) if j != idx]
    assert np.all(p[..., others] == 0)
    # Taylor de segundo orden en un POI: error O(Δ³) (×8 al doblar el subset; ×1000 al dividirlo entre 10)
    Xc, Yc = 33.0, 21.0
    pc = params_from_deformation(d, Xc, Yc, 2)
    errs = []
    for half in (8.0, 4.0, 0.4):
        dx, dy = np.meshgrid(np.linspace(-half, half, 9), np.linspace(-half, half, 9))
        d_x, d_y = displacement_ref(pc, dx, dy)
        u, v = d.displacement(Xc + dx, Yc + dy)
        errs.append(np.max(np.hypot(d_x - u, d_y - v)))
    assert 6 <= errs[0] / errs[1] <= 10
    assert errs[1] / errs[2] >= 500


def test_superposition_hess_sums():
    a = Sinusoidal(0.2, 30.0, "x", "x")
    b = Sinusoidal(0.1, 50.0, "y", "x", 0.3)
    X, Y = np.meshgrid(np.arange(5.0), np.arange(3.0))
    np.testing.assert_array_equal((a + b + Translation(1, 2)).hess(X, Y), a.hess(X, Y) + b.hess(X, Y))


# --- 7. Errores --------------------------------------------------------------------------------


@pytest.mark.parametrize("order", [0, 3, True, 1.5, None])
def test_bad_order(order):
    with pytest.raises((ValueError, KeyError, TypeError)):
        n_params(order)
    if order is not None:
        with pytest.raises(ValueError):
            warp_matrix_ref(np.zeros(6), order)
        with pytest.raises(ValueError):
            params_from_deformation(Translation(), 0.0, 0.0, order)


def test_bad_params():
    with pytest.raises(ValueError):
        displacement_ref(np.zeros(7), 0.0, 0.0)
    with pytest.raises(ValueError):
        displacement_ref(np.zeros(6), 0.0, 0.0, order=2)
    with pytest.raises(ValueError):
        displacement_ref(3.0, 0.0, 0.0)
    with pytest.raises(ValueError):
        displacement_ref(np.zeros((2, 6)), 0.0, 0.0)
    with pytest.raises(ValueError):
        compose_inverse_update_ref(np.zeros(6), np.zeros(12))
    with pytest.raises(ValueError):
        params_from_matrix_ref(np.eye(3), 2)


def test_singular_update():
    dp = np.zeros(6)
    dp[2] = -1.0  # 1 + ux = 0: W(dp) no invertible
    with pytest.raises(ValueError, match="invertible"):
        compose_inverse_update_ref(np.zeros(6), dp)
    dp = np.zeros(12)
    dp[0] = np.nan
    dp[5] = np.nan
    with pytest.raises(ValueError):
        compose_inverse_update_ref(np.zeros(12), dp)


# === Versión C++: _core.shape_* (T-09) ===========================================================
needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")


def _random_params(rng, order):
    scale = np.array([1.0, 1.0, 0.02, 0.02, 0.02, 0.02, 4e-4, 4e-4, 4e-4, 4e-4, 4e-4, 4e-4])[: 6 * order]
    return rng.uniform(-1.0, 1.0, 6 * order) * scale


@needs_core
@pytest.mark.parametrize("order", [1, 2])
def test_cpp_shape_igual_referencia(order):
    """C++ = referencia (≤ 1e-14 relativo) en desplazamiento, matriz del warp y composición (esta, en px en el
    borde del subset y relativa a M)."""
    rng = np.random.default_rng(40 + order)
    dx, dy = _subset(12)
    for _ in range(50):
        p = _random_params(rng, order)
        dp = 0.1 * _random_params(rng, order)
        ux, uy = core._core.shape_displacement(p, dx, dy)
        rx, ry = displacement_ref(p, dx, dy)
        np.testing.assert_allclose(ux, rx, rtol=0, atol=1e-14 * np.max(np.abs(rx)))
        np.testing.assert_allclose(uy, ry, rtol=0, atol=1e-14 * np.max(np.abs(ry)))
        M = warp_matrix_ref(p)
        np.testing.assert_allclose(core._core.shape_warp_matrix(p), M, rtol=0, atol=1e-14 * np.max(np.abs(M)))
        c = core._core.shape_compose_inverse_update(p, dp)
        r = compose_inverse_update_ref(p, dp)
        # En px en el borde del subset (factores de la norma de A.5) y relativo a M, la escala del warp: las
        # primeras derivadas salen de (1 + ux) − 1 y algunas segundas de restas con cancelación, así que el
        # error relativo por parámetro no está definido cerca de cero.
        m = 12.0
        s = np.array([1, 1, m, m, m, m, m * m / 2, m * m / 2, m * m / 2, m * m / 2, m * m, m * m])[: r.size]
        assert np.max(s * np.abs(c - r)) <= 1e-14 * m


@needs_core
def test_cpp_shape_errores():
    p = np.zeros(6)
    with pytest.raises(ValueError):
        core._core.shape_compose_inverse_update(p, np.array([0.0, 0.0, -1.0, 0.0, 0.0, 0.0]))
    with pytest.raises(ValueError):
        core._core.shape_compose_inverse_update(p, np.zeros(12))
    with pytest.raises(ValueError):
        core._core.shape_warp_matrix(np.zeros(7))
