"""T-13: deformación cuadrática (``Quadratic``) y ``SpecklePattern.from_dict`` (D-048)."""

from __future__ import annotations

import json

import numpy as np
import pytest

from richelieu_dic.dic2d.propagation import transfer_params
from richelieu_dic.dic2d.shape import displacement_ref, params_from_deformation
from richelieu_dic.synthetic import (
    Affine,
    Camera,
    Quadratic,
    Sinusoidal,
    SpecklePattern,
    Translation,
    deformation_from_dict,
    generate_speckle,
    render_image,
    render_irradiance,
)

RNG = np.random.default_rng(0)
X = RNG.uniform(0, 300, size=(50, 40))
Y = RNG.uniform(0, 300, size=(50, 40))
C = (150.0, 140.0)
P = np.array([0.7, -0.4, 0.01, 0.004, -0.003, -0.006, 2e-4, -1e-4, 1.5e-4, 2.5e-4, -5e-5, 8e-5])
Q = Quadratic(P, center=C)
CASES = [Q, Q + Sinusoidal(0.3, 70.0, component="y", along="x"), Quadratic(P[:6].tolist() + [0.0] * 6)]
IDS = ["sola", "suma", "primer_orden"]


# --- Criterio 1: grad y hess --------------------------------------------------------------------


@pytest.mark.parametrize("d", CASES, ids=IDS)
def test_grad_diferencias_finitas(d):
    h = 1e-5
    H = d.grad(X, Y)
    for j, (ex, ey) in enumerate(((h, 0.0), (0.0, h))):
        up = d.displacement(X + ex, Y + ey)
        um = d.displacement(X - ex, Y - ey)
        for i in range(2):
            assert np.max(np.abs(H[..., i, j] - (up[i] - um[i]) / (2 * h))) < 1e-7


@pytest.mark.parametrize("d", CASES, ids=IDS)
def test_hess_diferencias_finitas(d):
    h = 1e-5
    S = d.hess(X, Y)
    assert S.shape == X.shape + (2, 2, 2)
    assert np.array_equal(S, np.swapaxes(S, -1, -2))  # simétrica en (j, k)
    for k, (ex, ey) in enumerate(((h, 0.0), (0.0, h))):
        num = (d.grad(X + ex, Y + ey) - d.grad(X - ex, Y - ey)) / (2 * h)
        assert np.max(np.abs(S[..., :, :, k] - num)) < 1e-7


def test_hess_coeficientes():
    S = Q.hess(1.0, 2.0)
    assert S.shape == (2, 2, 2)
    assert (S[0, 0, 0], S[0, 1, 1], S[1, 0, 0], S[1, 1, 1], S[0, 0, 1], S[1, 0, 1]) == tuple(P[6:])


def test_valor_en_el_centro():
    u, v = Q.displacement(*C)
    assert (float(u), float(v)) == (P[0], P[1])
    assert Q.grad(*C).ravel().tolist() == P[2:6].tolist()


# --- Criterio 2: inversa --------------------------------------------------------------------------


@pytest.mark.parametrize("d", CASES, ids=IDS)
def test_inversa(d):
    x, y = d.forward(X, Y)
    Xi, Yi = d.inverse(x, y)
    assert np.max(np.abs(Xi - X)) <= 1e-10 and np.max(np.abs(Yi - Y)) <= 1e-10


# --- Criterio 3: describe -------------------------------------------------------------------------


@pytest.mark.parametrize("d", CASES, ids=IDS)
def test_describe_ida_y_vuelta(d):
    desc = d.describe()
    texto = json.loads(json.dumps(desc))
    for dd in (deformation_from_dict(desc), deformation_from_dict(texto)):
        assert dd.describe() == desc
        a, b = d.displacement(X, Y), dd.displacement(X, Y)
        assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])


def test_describe_contenido():
    desc = Q.describe()
    assert desc == {"type": "Quadratic", "p": P.tolist(), "center": [150.0, 140.0]}


# --- Criterio 4: convención de las funciones de forma ------------------------------------------


def test_params_exactos_en_el_centro():
    assert np.array_equal(params_from_deformation(Q, *C, order=2), P)
    assert np.array_equal(params_from_deformation(Q, *C, order=1), P[:6])


@pytest.mark.parametrize("delta", [(8.0, 0.0), (0.0, -8.0), (13.5, 21.25), (-40.0, 33.0)])
def test_params_en_otro_punto_y_funciones_de_forma(delta):
    dx, dy = delta
    got = params_from_deformation(Q, C[0] + dx, C[1] + dy, order=2)
    np.testing.assert_allclose(got, transfer_params(P, dx, dy, 2), rtol=0, atol=1e-12)
    # displacement_ref con p reproduce el campo: misma convención (½ en los cuadrados) que dic2d.shape
    ddx = RNG.uniform(-30, 30, 20)
    ddy = RNG.uniform(-30, 30, 20)
    a = displacement_ref(P, ddx, ddy, 2)
    b = Q.displacement(C[0] + ddx, C[1] + ddy)
    np.testing.assert_allclose(a[0], b[0], rtol=0, atol=1e-12)
    np.testing.assert_allclose(a[1], b[1], rtol=0, atol=1e-12)


# --- Criterio 6: render y max_stretch -----------------------------------------------------------

SHAPE = (96, 112)
CAM = Camera(supersample=4, psf_sigma=0.6)


@pytest.fixture(scope="module")
def pattern():
    return generate_speckle(SHAPE, diameter=4.0, rng=123)


def test_render_primer_orden_igual_a_afin(pattern):
    c = (55.0, 47.0)
    p = np.zeros(12)
    p[:6] = [1.3, -0.6, 0.02, -0.01, 0.015, -0.008]
    q = Quadratic(p, center=c)
    a = Affine(F=np.eye(2) + p[2:6].reshape(2, 2), center=c, t=(p[0], p[1]))
    iq = render_irradiance(pattern, q, SHAPE, CAM)
    ia = render_irradiance(pattern, a, SHAPE, CAM)
    assert np.max(np.abs(iq - ia)) <= 1e-9


def test_render_cuadratica(pattern):
    q = Quadratic(P, center=(55.0, 47.0))
    img = render_image(pattern, q, SHAPE, CAM, rng=1)
    assert img.shape == SHAPE and img.dtype == np.uint16
    # Igual a evaluar el patrón en la posición de referencia de cada píxel (sin desenfoque ni subpíxeles).
    cam = Camera(supersample=1, psf_sigma=0.0)
    ideal = render_irradiance(pattern, q, SHAPE, cam)
    yy, xx = np.mgrid[0 : SHAPE[0] : 7, 0 : SHAPE[1] : 7].astype(np.float64)
    Xr, Yr = q.inverse(xx, yy)
    np.testing.assert_allclose(ideal[::7, ::7], pattern.evaluate(Xr, Yr), rtol=0, atol=1e-12)


def test_max_stretch_en_las_esquinas():
    dom = (-60.0, 350.0, -40.0, 330.0)
    q = Quadratic(P, center=C)
    m = q.max_stretch(dom)
    XX, YY = np.meshgrid(np.linspace(dom[0], dom[1], 301), np.linspace(dom[2], dom[3], 301))
    s = np.linalg.svd(np.eye(2) + q.grad(XX, YY), compute_uv=False).max(axis=-1)
    assert s.max() <= m and s.max() == pytest.approx(m, abs=1e-15)  # el máximo está en una esquina
    assert m > np.linalg.svd(np.eye(2) + q.grad(*C), compute_uv=False).max()  # mayor que en el centro
    # En una suma, la cota usa el dominio también
    assert (q + Translation(1.0, 0.0)).max_stretch(dom) == m
    with pytest.raises(ValueError, match="dominio"):
        q.max_stretch()


# --- Criterio 7: argumentos -----------------------------------------------------------------------


@pytest.mark.parametrize(
    "kw",
    [
        {"p": P[:11]},
        {"p": np.r_[P[:11], np.nan]},
        {"p": np.r_[0.0, 0.0, -1.0, 0.0, 0.0, 0.0, P[6:]]},  # det F(center) = 0
        {"p": P, "center": (1.0, np.inf)},
        {"p": P, "center": (1.0, 2.0, 3.0)},
    ],
)
def test_quadratic_argumentos(kw):
    with pytest.raises(ValueError):
        Quadratic(**kw)


# --- Criterio 5: SpecklePattern.from_dict -----------------------------------------------------


def _iguales(a: SpecklePattern, b: SpecklePattern):
    for k in ("centers", "sigmas", "amplitudes"):
        x, y = getattr(a, k), getattr(b, k)
        assert y.dtype == np.float64 and np.array_equal(x, y)
    assert a.domain == b.domain and a.i_white == b.i_white and a.i_black == b.i_black


@pytest.mark.parametrize("via", ["listas", "arrays", "json"])
def test_from_dict_imagen_identica(pattern, via):
    d = pattern.to_dict()
    if via == "arrays":
        d = {k: np.asarray(v) for k, v in d.items()}
    elif via == "json":
        d = json.loads(json.dumps(d))
    p2 = SpecklePattern.from_dict(d)
    _iguales(pattern, p2)
    q = Quadratic(P, center=(55.0, 47.0))
    a = render_image(pattern, q, SHAPE, CAM, rng=7)
    b = render_image(p2, q, SHAPE, CAM, rng=7)
    assert np.array_equal(a, b)


def test_from_dict_float32_pasa_a_float64(pattern):
    d = {k: np.asarray(v, dtype=np.float32) for k, v in pattern.to_dict().items()}
    p2 = SpecklePattern.from_dict(d)
    assert p2.centers.dtype == p2.sigmas.dtype == p2.amplitudes.dtype == np.float64
    assert np.array_equal(p2.sigmas, d["sigmas"].astype(np.float64))


def test_from_dict_copia_y_opcionales(pattern):
    d = {k: np.asarray(v) for k, v in pattern.to_dict().items() if k not in ("i_white", "i_black")}
    p2 = SpecklePattern.from_dict(d)
    assert (p2.i_white, p2.i_black) == (SpecklePattern.i_white, SpecklePattern.i_black)
    d["amplitudes"][0] = 99.0  # el patrón no comparte memoria con la entrada
    assert p2.amplitudes[0] == pattern.amplitudes[0]
    vacio = SpecklePattern.from_dict({"centers": [], "sigmas": [], "amplitudes": [], "domain": [0, 1, 0, 1]})
    assert vacio.n == 0 and vacio.centers.shape == (0, 2)


@pytest.mark.parametrize(
    "cambio",
    [
        {"centers": [[0.0, 1.0, 2.0]]},
        {"sigmas": [1.0, 2.0]},
        {"amplitudes": [[1.0]]},
        {"sigmas": [0.0]},
        {"centers": [[np.nan, 0.0]]},
        {"amplitudes": [np.inf]},
        {"domain": [0.0, 1.0, 0.0]},
        {"domain": [1.0, 0.0, 0.0, 1.0]},
        {"domain": [0.0, 1.0, 2.0, 2.0]},
    ],
)
def test_from_dict_invalido(cambio):
    d = {"centers": [[0.5, 0.5]], "sigmas": [1.0], "amplitudes": [2.0], "domain": [0.0, 1.0, 0.0, 1.0]}
    d.update(cambio)
    with pytest.raises(ValueError):
        SpecklePattern.from_dict(d)
