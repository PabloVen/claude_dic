"""Superficie con speckle vista por una cámara (etapa 3, T-14; D-079)."""

from __future__ import annotations

import json

import numpy as np
import pytest

from richelieu_dic.stereo import (
    epipolar_residual_ref,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
)
from richelieu_dic.synthetic import (
    Camera,
    SpecklePattern,
    SurfaceView,
    Translation,
    deformation_from_dict,
    render_irradiance,
)

F, SCALE = 12774.0, 1000.0 / 12774.0
CAM = np.array([F, F + 5.0, 2251.5, 2248.0, -0.1, 0.05, 1e-4, -1e-4, 0.02])
B = np.deg2rad(25.0)
RVEC2 = np.array([0.0, B, 0.0])
T2 = -rotation_matrix_ref(RVEC2) @ [1000 * np.sin(B), 0.0, 1000 * (1 - np.cos(B))]
PARAMS = np.r_[CAM, CAM, RVEC2, T2]
CURVATURAS = {
    "plana": (0.0, 0.0),
    "cilindro": (0.01, 0.0),
    "cóncava": (-0.004, -0.008),
    "silla": (0.006, -0.005),
}


def _vista(
    curvatura=(0.0, 0.0), inclinacion=(0.2, -0.3, 0.1), T=(30.0, -20.0, 1000.0), camara=1, origen=(0.0, 0.0)
):
    R, T = rotation_matrix_ref(inclinacion), np.array(T)
    if camara == 1:
        return SurfaceView(CAM, inclinacion, T, SCALE, curvatura, origen)
    R12 = rotation_matrix_ref(RVEC2)
    return SurfaceView(CAM, rotation_vector_ref(R12 @ R), R12 @ T + T2, SCALE, curvatura, origen)


def _malla(n=9, semi=250.0):
    return np.meshgrid(np.linspace(-semi, semi, n), np.linspace(-semi, semi, n + 1))


@pytest.mark.parametrize("camara", [1, 2])
@pytest.mark.parametrize("curvatura", CURVATURAS.values(), ids=CURVATURAS)
def test_ida_y_vuelta(curvatura, camara):
    v = _vista(curvatura, camara=camara, origen=(1500.0, 1700.0))
    X, Y = _malla()
    Xb, Yb = v.inverse(*v.forward(X, Y))
    np.testing.assert_allclose(Xb, X, rtol=0, atol=1e-9)
    np.testing.assert_allclose(Yb, Y, rtol=0, atol=1e-9)
    x, y = np.meshgrid(np.linspace(900.0, 1100.0, 7), np.linspace(500.0, 700.0, 7))
    xb, yb = v.forward(*v.inverse(x, y))
    assert max(np.abs(xb - x).max(), np.abs(yb - y).max()) <= 1e-9


def test_proyeccion_y_forma():
    v = _vista((0.01, -0.002), origen=(100.0, 200.0))
    X, Y = np.array([0.0, 128.0]), np.array([0.0, -64.0])
    a, b = X * SCALE, Y * SCALE
    P = np.stack([a, b, 0.005 * a**2 - 0.001 * b**2], axis=-1)
    np.testing.assert_allclose(v.points(X, Y), P, rtol=1e-14)
    np.testing.assert_allclose(v.camera_points(X, Y), P @ rotation_matrix_ref(v.rvec).T + v.T, rtol=1e-14)
    esperado = project_ref(P, CAM, v.rvec, v.T) - [100.0, 200.0]
    np.testing.assert_allclose(np.stack(v.forward(X, Y), axis=-1), esperado, atol=1e-10)
    u = np.stack(v.displacement(X, Y), axis=-1)
    np.testing.assert_allclose(u, esperado - np.stack([X, Y], axis=-1), atol=1e-10)


@pytest.mark.parametrize("curvatura", CURVATURAS.values(), ids=CURVATURAS)
def test_gradiente(curvatura):
    v, h = _vista(curvatura), 1e-2
    X, Y = _malla(4)
    G = v.grad(X, Y)
    for j, (a, b) in enumerate(((h, 0.0), (0.0, h))):
        p, m = v.displacement(X + a, Y + b), v.displacement(X - a, Y - b)
        for i in (0, 1):
            np.testing.assert_allclose(G[..., i, j], (p[i] - m[i]) / (2 * h), atol=1e-7)


def test_estiramiento():
    """La cota cubre el estiramiento de cualquier punto del dominio, sin pasarse."""
    v = _vista((0.01, 0.0))
    dominio = (-400.0, 300.0, -200.0, 350.0)
    rng = np.random.default_rng(1)
    X, Y = rng.uniform(*dominio[:2], 500), rng.uniform(*dominio[2:], 500)
    s = np.linalg.svd(v.grad(X, Y) + np.eye(2), compute_uv=False).max()
    assert s <= v.max_stretch(dominio) <= 1.1 * s
    with pytest.raises(ValueError, match="domain"):
        v.max_stretch()


@pytest.mark.parametrize("curvatura", CURVATURAS.values(), ids=CURVATURAS)
def test_correspondencia_exacta(curvatura):
    """Dos vistas de la misma superficie: residuo epipolar nulo y triangulación sobre la superficie."""
    v1, v2 = _vista(curvatura, origen=(2000.0, 1500.0)), _vista(curvatura, camara=2, origen=(1900.0, 1400.0))
    x, y = np.meshgrid(np.linspace(500.0, 900.0, 5), np.linspace(400.0, 700.0, 5))
    X, Y = v1.inverse(x, y)
    x1 = np.stack([x, y], axis=-1) + v1.origin
    x2 = np.stack(v2.forward(X, Y), axis=-1) + v2.origin
    assert np.abs(epipolar_residual_ref(x1, x2, PARAMS)).max() <= 1e-9
    np.testing.assert_allclose(triangulate_ref(x1, x2, PARAMS).X, v1.camera_points(X, Y), atol=1e-7)


def test_render_de_una_mota():
    """Una mota centrada en un punto de la superficie aparece donde lo proyecta la cámara, y con su tamaño."""
    v = SurfaceView([F, F, 0, 0, 0, 0, 0, 0, 0], np.zeros(3), [0, 0, 1000.0], SCALE, origin=(-30.0, -30.0))
    p = SpecklePattern(np.array([[3.3, -4.6]]), np.array([2.0]), np.array([1.0]), (-60.0, 60.0, -60.0, 60.0))
    a = render_irradiance(p, v, (60, 60), Camera())
    b = render_irradiance(
        SpecklePattern(p.centers + 30.0, p.sigmas, p.amplitudes, (-30.0, 90.0, -30.0, 90.0)),
        Translation(0.0, 0.0),
        (60, 60),
        Camera(),
    )
    np.testing.assert_allclose(a, b, atol=1e-12)


def test_descripcion():
    v = _vista((0.01, -0.002), origen=(100.0, 200.0))
    w = deformation_from_dict(json.loads(json.dumps(v.describe())))
    assert isinstance(w, SurfaceView)
    np.testing.assert_array_equal(w.forward(*_malla()), v.forward(*_malla()))


def test_errores():
    frente = SurfaceView(CAM, np.zeros(3), [0, 0, 1000.0], SCALE)
    detras = SurfaceView(CAM, [0.0, np.pi, 0.0], [0, 0, 1000.0], SCALE)
    with pytest.raises(ValueError, match="por detrás"):
        detras.forward(0.0, 0.0)
    with pytest.raises(ValueError, match="por detrás"):
        detras.grad(0.0, 0.0)
    with pytest.raises(ValueError, match="no ve"):
        detras.inverse(2251.0, 2251.0)
    with pytest.raises(ValueError, match="no ve"):  # la superficie está detrás de la cámara
        SurfaceView(CAM, np.zeros(3), [0, 0, -1000.0], SCALE).inverse(2251.0, 2251.0)
    # cilindro de 10 mm de radio: a 40 mm del eje, el rayo no lo toca; más allá del horizonte, no se ve
    tubo = SurfaceView(CAM, [0.0, 1.2, 0.0], [0, 0, 1000.0], SCALE, (0.1, 0.0))
    with pytest.raises(ValueError, match="no ve"):
        tubo.inverse(2251.0 - 40 / SCALE, 2251.0)
    with pytest.raises(ValueError, match="por detrás"):
        tubo.forward(np.array([-40.0, 40.0]) / SCALE, 0.0)
    with pytest.raises(ValueError, match="detrás de la cámara"):
        SurfaceView(CAM, [1.5, 0.0, 0.0], [0, 0, 100.0], SCALE).forward(0.0, np.array([0.0, -150.0]) / SCALE)
    assert np.all(np.isfinite(frente.forward(0.0, 0.0)))
    for cambio in ({"scale": 0.0}, {"T": [0, 0]}, {"curvature": [np.nan, 0]}, {"intrinsics": CAM[:8]}):
        args = {"intrinsics": CAM, "rvec": np.zeros(3), "T": [0, 0, 1000.0], "scale": SCALE} | cambio
        with pytest.raises(ValueError, match=next(iter(cambio))):
            SurfaceView(**args)
