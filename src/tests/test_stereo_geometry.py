"""Modelo de cámara, triangulación y residuo epipolar de referencia (etapa 3, T-04; D-071, D-074).

OpenCV es aquí un contraste independiente de la proyección y de Rodrigues. ``cv2.undistortPoints`` no se usa
como verdad: con sus iteraciones por defecto deja hasta décimas de píxel con distorsión fuerte.
"""

from __future__ import annotations

import cv2
import numpy as np
import pytest

from richelieu_dic.stereo import (
    CAMERA_PARAM_NAMES,
    epipolar_residual_ref,
    pack_camera_params,
    project_jac_ref,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_linear_ref,
    triangulate_ref,
    triangulation_jac_ref,
    undistort_ref,
    unpack_camera_params,
)
from richelieu_dic.stereo.geometry import _rotation_and_jac

SIZE = 4504
C0 = (SIZE - 1) / 2
ANGLE = np.deg2rad(25.0)


def _pair(f1, f2, k1, k2, base=440.0):
    """Par convergente a 25°, con los ejes cruzados a base/(2·tan 12,5°), y todos los parámetros distintos."""
    rvec = np.array([0.012, ANGLE, -0.007])
    centre2 = base * np.array([np.cos(ANGLE / 2), 0.006, np.sin(ANGLE / 2)])
    T = -rotation_matrix_ref(rvec) @ centre2
    return np.r_[f1, f1 * 1.0003, C0 + 7, C0 - 5, k1, f2, f2 * 0.9998, C0 - 9, C0 + 4, k2, rvec, T]


# DMK 38UX541 con 35 mm (12774 px) a 1 m, y focal corta (≈ 12 mm) con distorsión fuerte en barril y en cojín
DMK = _pair(12774.0, 12790.0, [-0.05, 0.03, 3e-4, -2e-4, 0.01], [-0.04, 0.02, -2e-4, 3e-4, -0.02])
WIDE = _pair(4400.0, 4420.0, [-0.35, 0.2, 1e-3, 8e-4, -0.05], [0.08, -0.03, -9e-4, 7e-4, 0.01])
PAIRS = pytest.mark.parametrize("params", [DMK, WIDE], ids=["dmk", "wide"])


def _cloud():
    """147 puntos en 240 × 240 × 60 mm, vistos por las dos cámaras en los dos pares."""
    g = np.linspace(-120.0, 120.0, 7)
    X = np.stack(np.meshgrid(g, g, [-30.0, 0.0, 30.0]), axis=-1).reshape(-1, 3)
    return X + [0.0, 0.0, 1020.0]


def _observe(X, params):
    return project_ref(X, params[:9]), project_ref(X, params[9:18], params[18:21], params[21:24])


def _mtx(q):
    return np.array([[q[0], 0, q[2]], [0, q[1], q[3]], [0, 0, 1.0]])


def _image_grid(n=61):
    g = np.linspace(-0.5, SIZE - 0.5, n)
    return np.stack(np.meshgrid(g, g), axis=-1)


def _derivative(f, p, h):
    """Derivada central de cuarto orden respecto a cada elemento de ``p``; último eje = parámetro."""
    out = []
    for j in range(p.size):
        e = np.zeros(p.size)
        e[j] = h[j]
        out.append((8.0 * (f(p + e) - f(p - e)) - (f(p + 2 * e) - f(p - 2 * e))) / (12.0 * h[j]))
    return np.stack(out, axis=-1)


def _relative_error(a, b):
    """Error máximo de cada columna respecto al mayor valor de esa columna."""
    axes = tuple(range(a.ndim - 1))
    return (np.abs(a - b).max(axis=axes) / np.abs(b).max(axis=axes)).max()


H_INTR = np.r_[np.full(4, 1.0), np.full(5, 1e-3)]
H_POSE = np.r_[np.full(3, 1e-4), np.full(3, 0.1)]


# --------------------------------------------------------------------------- rotación y parámetros
@pytest.mark.parametrize("angle", [0.0, 1e-5, 1e-3, 0.0199, 0.0201, 0.44, 1.7, 3.1, np.pi - 1e-7])
def test_rotation_matches_opencv(angle):
    axis = np.array([0.3, -0.8, 0.52])
    rvec = angle * axis / np.linalg.norm(axis)
    R, dR = _rotation_and_jac(rvec)
    R_cv, J_cv = cv2.Rodrigues(rvec)
    assert np.abs(R - R_cv).max() <= 1e-12
    assert np.abs(dR.reshape(3, 9) - J_cv).max() <= 1e-12


def test_rotation_derivative_at_tiny_angle():
    """A primer orden, ∂R/∂r_i = E_i + ½(E_i·K + K·E_i)."""
    r = np.array([3e-9, -5e-9, 2e-9])
    K = np.cross(np.eye(3), r)
    np.testing.assert_allclose(K @ [1.0, 2.0, 3.0], np.cross(r, [1.0, 2.0, 3.0]), atol=1e-24)
    _, dR = _rotation_and_jac(r)
    for i, e in enumerate(np.eye(3)):
        E = np.cross(np.eye(3), e)
        assert np.abs(dR[i] - (E + 0.5 * (E @ K + K @ E))).max() <= 1e-15


@pytest.mark.parametrize("angle", [0.0, 1e-12, 1e-6, 0.44, 2.0, np.pi - 1e-3, np.pi - 1e-9])
@pytest.mark.parametrize("axis", [(1, 0, 0), (0, -1, 0), (0, 0, 1), (0.6, -0.64, 0.48)])
def test_rotation_vector_round_trip(angle, axis):
    rvec = angle * np.array(axis, dtype=float)
    assert np.abs(rotation_vector_ref(rotation_matrix_ref(rvec)) - rvec).max() <= 1e-12


@pytest.mark.parametrize("axis", [(1.0, 0, 0), (0, 1.0, 0), (0.6, -0.64, 0.48)])
def test_rotation_vector_at_pi(axis):
    """Con giro π el eje queda definido salvo el signo: se compara la matriz."""
    R = rotation_matrix_ref(np.pi * np.array(axis))
    rvec = rotation_vector_ref(R)
    assert np.linalg.norm(rvec) == pytest.approx(np.pi, abs=1e-12)
    assert np.abs(rotation_matrix_ref(rvec) - R).max() <= 1e-12


def test_rotation_vector_rejects_non_rotations():
    for bad in (np.diag([1.0, 1.0, -1.0]), 1.001 * np.eye(3), np.full((3, 3), np.nan)):
        with pytest.raises(ValueError, match="rotación"):
            rotation_vector_ref(bad)
    with pytest.raises(ValueError, match="forma"):
        rotation_vector_ref(np.eye(4))


def test_param_names_follow_the_npz_contract():
    cam = "fx{0} fy{0} cx{0} cy{0} k1_{0} k2_{0} p1_{0} p2_{0} k3_{0}"
    assert " ".join(CAMERA_PARAM_NAMES) == f"{cam.format(1)} {cam.format(2)} rx ry rz tx ty tz"


@PAIRS
def test_pack_unpack_round_trip(params):
    parts = unpack_camera_params(params)
    assert [a.shape for a in parts] == [(3, 3), (1, 5), (3, 3), (1, 5), (3, 3), (3, 1)]
    mtx1, _, _, dist2, R, T = parts
    np.testing.assert_array_equal(mtx1, _mtx(params[:9]))
    np.testing.assert_array_equal(dist2[0], params[13:18])
    np.testing.assert_allclose(R, cv2.Rodrigues(params[18:21])[0], atol=1e-15)
    assert T[0, 0] < 0  # cámara 2 a la derecha
    assert np.abs(pack_camera_params(*parts) - params).max() <= 1e-12


def test_pack_rejects_what_the_model_cannot_represent():
    mtx1, dist1, mtx2, dist2, R, T = unpack_camera_params(DMK)
    skewed = mtx1.copy()
    skewed[0, 1] = 0.5
    with pytest.raises(ValueError, match="sesgo"):
        pack_camera_params(skewed, dist1, mtx2, dist2, R, T)
    with pytest.raises(ValueError, match="dist2"):
        pack_camera_params(mtx1, dist1, mtx2, np.zeros(8), R, T)
    with pytest.raises(ValueError, match="rotación"):
        pack_camera_params(mtx1, dist1, mtx2, dist2, -R, T)
    with pytest.raises(ValueError, match="positivas"):
        pack_camera_params(np.diag([-1.0, 1.0, 1.0]), dist1, mtx2, dist2, R, T)


# --------------------------------------------------------------------------- proyección y distorsión
@PAIRS
@pytest.mark.parametrize("cam", [1, 2])
def test_projection_matches_opencv(params, cam):
    """En toda la imagen y con la pose de la cámara 2."""
    q = params[:9] if cam == 1 else params[9:18]
    rvec, T = params[18:21], params[21:24]
    n = undistort_ref(_image_grid(), q).reshape(-1, 2)
    Xc = np.c_[n, np.ones(len(n))] * np.linspace(900.0, 1100.0, len(n))[:, None]
    X = (Xc - T) @ rotation_matrix_ref(rvec)
    expected = cv2.projectPoints(X, rvec, T, _mtx(q), q[4:])[0].reshape(-1, 2)
    got = project_ref(X, q, rvec, T)
    assert got.min() < 0 and got.max() > SIZE - 1  # cubre los bordes
    assert np.abs(got - expected).max() <= 1e-9
    assert np.abs(project_jac_ref(X, q, rvec, T)[0] - got).max() == 0.0


def test_pixel_origin_is_the_centre_of_the_first_pixel():
    """El eje óptico cae en (cx, cy), sin medio píxel de más (D-016)."""
    q = np.r_[100.0, 200.0, 0.0, 0.0, np.zeros(5)]
    np.testing.assert_array_equal(project_ref([0.0, 0.0, 5.0], q), [0.0, 0.0])
    np.testing.assert_allclose(project_ref([1.0, 1.0, 10.0], q), [10.0, 20.0], rtol=1e-15)


@PAIRS
@pytest.mark.parametrize("cam", [1, 2])
def test_undistort_round_trip(params, cam):
    q = params[:9] if cam == 1 else params[9:18]
    p = _image_grid()
    n = undistort_ref(p, q)
    X = np.concatenate([n, np.ones(n.shape[:-1] + (1,))], axis=-1)
    assert np.abs(project_ref(X, q) - p).max() <= 1e-9
    assert np.abs(n - (p - q[2:4]) / q[:2]).max() * q[0] > 1.0  # hay distorsión que corregir


@PAIRS
def test_projection_derivatives(params):
    q, rvec, T = params[9:18], params[18:21], params[21:24]
    X = _cloud()[::5]
    _, dX, di, dp = project_jac_ref(X, q, rvec, T)
    num_X = _derivative(lambda e: project_ref(X + e, q, rvec, T), np.zeros(3), np.full(3, 0.1))
    num_i = _derivative(lambda v: project_ref(X, v, rvec, T), q, H_INTR)
    pose = np.r_[rvec, T]
    num_p = _derivative(lambda v: project_ref(X, q, v[:3], v[3:]), pose, H_POSE)
    assert dX.shape == (len(X), 2, 3) and di.shape == (len(X), 2, 9) and dp.shape == (len(X), 2, 6)
    assert _relative_error(dX, num_X) <= 1e-6
    assert _relative_error(di, num_i) <= 1e-6
    assert _relative_error(dp, num_p) <= 1e-6


# --------------------------------------------------------------------------- triangulación
@PAIRS
def test_triangulation_without_noise(params):
    X = _cloud()
    x1, x2 = _observe(X, params)
    for x in (x1, x2):
        assert x.min() > 0 and x.max() < SIZE - 1
    assert np.abs(triangulate_linear_ref(x1, x2, params) - X).max() <= 1e-8
    res = triangulate_ref(x1, x2, params)
    assert np.abs(res.X - X).max() <= 1e-8
    assert np.abs(res.residual).max() <= 1e-9


def test_triangulation_uses_opencv_projections():
    """Verdad ajena al módulo: puntos proyectados con ``cv2.projectPoints`` y ``X2 = R·X1 + T``."""
    X = _cloud()
    mtx1, dist1, mtx2, dist2, R, T = unpack_camera_params(DMK)
    x1 = cv2.projectPoints(X, np.zeros(3), np.zeros(3), mtx1, dist1)[0].reshape(-1, 2)
    x2 = cv2.projectPoints((R @ X.T + T).T, np.zeros(3), np.zeros(3), mtx2, dist2)[0].reshape(-1, 2)
    assert np.abs(triangulate_ref(x1, x2, DMK).X - X).max() <= 1e-8
    assert np.abs(epipolar_residual_ref(x1, x2, DMK)).max() <= 1e-9


def test_refined_triangulation_minimizes_reprojection():
    rng = np.random.default_rng(3004)
    X = _cloud()
    x1, x2 = _observe(X, WIDE)
    x1, x2 = x1 + rng.normal(0, 0.5, x1.shape), x2 + rng.normal(0, 0.5, x2.shape)
    res = triangulate_ref(x1, x2, WIDE)

    def cost(Y):
        a, b = _observe(Y, WIDE)
        return ((x1 - a) ** 2 + (x2 - b) ** 2).sum(axis=-1)

    best = cost(res.X)
    np.testing.assert_allclose(best, (res.residual**2).sum(axis=-1), rtol=1e-9)
    assert np.all(best < cost(triangulate_linear_ref(x1, x2, WIDE)))
    for step in 1e-3 * np.r_[np.eye(3), -np.eye(3)]:
        assert np.all(best < cost(res.X + step))


@PAIRS
def test_triangulation_sensitivities(params):
    X = _cloud()[::11]
    x1, x2 = _observe(X, params)
    dobs, dpar = triangulation_jac_ref(X, params)
    obs = np.zeros(4)
    num_obs = _derivative(lambda e: triangulate_ref(x1 + e[:2], x2 + e[2:], params).X, obs, np.full(4, 0.5))
    h = np.r_[H_INTR, H_INTR, H_POSE]
    num_par = _derivative(lambda v: triangulate_ref(x1, x2, v).X, params, h)
    assert dobs.shape == (len(X), 3, 4) and dpar.shape == (len(X), 3, 24)
    assert _relative_error(dobs, num_obs) <= 1e-6
    assert _relative_error(dpar, num_par) <= 1e-6


@PAIRS
def test_noise_dispersion_matches_propagated_covariance(params):
    """20 000 realizaciones: el error estadístico de cada desviación típica es del 0,5 %."""
    rng = np.random.default_rng(3005)
    sigma, n = 0.02, 20000
    X = _cloud()[[0, 73, 146]]
    x1, x2 = _observe(X, params)
    e = rng.normal(0.0, sigma, (n, len(X), 4))
    Y = triangulate_ref(x1 + e[..., :2], x2 + e[..., 2:], params).X
    G, _ = triangulation_jac_ref(X, params)
    for i in range(len(X)):
        C = sigma**2 * G[i] @ G[i].T
        # sobre los ejes propios: comprueba también las correlaciones
        w, V = np.linalg.eigh(C)
        ratio = ((Y[:, i] - Y[:, i].mean(axis=0)) @ V).std(axis=0, ddof=1) / np.sqrt(w)
        assert np.abs(ratio - 1.0).max() <= 0.05
        assert np.abs(Y[:, i].mean(axis=0) - X[i]).max() <= 5e-4  # mm


def test_length_dispersion_with_uncertain_cameras():
    """Longitud de 250 mm: varían los 24 parámetros, con correlaciones, y las observaciones quedan fijas.

    Con 2000 realizaciones, el error estadístico de la desviación típica es del 1,6 %.
    """
    rng = np.random.default_rng(3006)
    sd_camera = [0.2, 0.2, 0.5, 0.5, 1e-4, 1e-3, 1e-6, 1e-6, 1e-3]
    sd = np.r_[sd_camera, sd_camera, [1e-5, 2e-5, 1e-5], [0.01, 0.01, 0.03]]
    A = rng.normal(size=(24, 24)) + 2.0 * np.eye(24)
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    L = sd[:, None] * A
    X = np.array([[-125.0, 20.0, 1010.0], [125.0, -10.0, 1030.0]])
    X[1] = X[0] + 250.0 * (X[1] - X[0]) / np.linalg.norm(X[1] - X[0])
    x1, x2 = _observe(X, DMK)

    def length(Y):
        return np.linalg.norm(Y[1] - Y[0])

    lengths = [length(triangulate_ref(x1, x2, DMK + L @ z).X) for z in rng.normal(size=(2000, 24))]
    _, D = triangulation_jac_ref(X, DMK)
    axis = (X[1] - X[0]) / 250.0
    g = axis @ (D[1] - D[0])
    propagated = np.linalg.norm(g @ L)
    assert np.std(lengths, ddof=1) / propagated == pytest.approx(1.0, abs=0.05)
    # tratar los dos puntos como independientes daría otra cifra: la parte común importa
    independent = np.hypot(np.linalg.norm(axis @ D[0] @ L), np.linalg.norm(axis @ D[1] @ L))
    assert abs(independent / propagated - 1.0) > 0.2


# --------------------------------------------------------------------------- residuo epipolar
@PAIRS
def test_epipolar_residual_without_noise(params):
    assert np.abs(epipolar_residual_ref(*_observe(_cloud(), params), params)).max() <= 1e-9


def test_epipolar_residual_has_the_dispersion_of_the_noise():
    rng = np.random.default_rng(3007)
    sigma = 0.02
    x1, x2 = _observe(_cloud(), DMK)
    e = rng.normal(0.0, sigma, (200, len(x1), 4))
    a, b = x1 + e[..., :2], x2 + e[..., 2:]
    r = epipolar_residual_ref(a, b, DMK)
    assert r.std() / sigma == pytest.approx(1.0, abs=0.05)
    assert abs(r.mean()) <= 4 * sigma / np.sqrt(r.size)
    norm = np.linalg.norm(triangulate_ref(a, b, DMK).residual, axis=-1)
    assert np.abs(np.abs(r) - norm).max() <= 0.05 * sigma


def test_epipolar_residual_sign_and_sensitivity():
    """Una corrección vertical en la cámara 2 cambia el residuo ≈ 1/√2 por píxel, con signo."""
    x1, x2 = _observe(_cloud(), DMK)
    up = epipolar_residual_ref(x1, x2 + [0.0, 0.1], DMK)
    down = epipolar_residual_ref(x1, x2 - [0.0, 0.1], DMK)
    assert np.all(up * down < 0) and np.unique(np.sign(up)).size == 1
    assert np.abs(np.abs(up) - 0.1 / np.sqrt(2)).max() <= 0.003


# --------------------------------------------------------------------------- puntos no calculables y formas
def test_point_behind_the_camera_is_nan_only_there():
    X = np.array([[0.0, 0.0, 1000.0], [10.0, 5.0, -1000.0], [0.0, 0.0, 0.0], [20.0, 5.0, 900.0]])
    p, dX, di, dp = project_jac_ref(X, DMK[:9])
    for a in (project_ref(X, DMK[:9]), p, dX, di, dp):
        bad = np.isnan(a.reshape(4, -1))
        np.testing.assert_array_equal(bad.any(axis=1), [False, True, True, False])
    assert np.isnan(p[[1, 2]]).all()


def test_distortion_fold():
    """Con k1 = −0,3 solo, r·L(r) crece hasta r² = 1/0,9 y su máximo es (2/3)·r: más allá no hay solución."""
    q = np.r_[1000.0, 1000.0, 0.0, 0.0, -0.3, 0, 0, 0, 0]
    r = np.sqrt(1 / 0.9)
    inside, outside = 0.999 * r, 1.001 * r
    X = np.array([[inside, 0, 1.0], [outside, 0, 1.0], [0.1, 0.2, 1.0]])
    np.testing.assert_array_equal(np.isnan(project_ref(X, q)).all(axis=1), [False, True, False])
    limit = 1000.0 * r * 2 / 3
    n = undistort_ref([[0.9999 * limit, 0.0], [1.0001 * limit, 0.0], [3 * limit, limit], [100.0, 0.0]], q)
    np.testing.assert_array_equal(np.isnan(n).all(axis=1), [False, True, True, False])
    assert n[0, 0] < r


def test_untriangulable_points_are_nan_only_there():
    X = _cloud()[:5]
    x1, x2 = _observe(X, DMK)
    good = triangulate_ref(x1, x2, DMK)
    # punto 1: sin dato; punto 3: rayos que se cruzan detrás de las cámaras
    x1, x2 = x1.copy(), x2.copy()
    x1[1] = np.nan
    R, T = rotation_matrix_ref(DMK[18:21]), DMK[21:24]
    behind = np.array([400.0, 0.0, -900.0])
    c2 = R @ behind + T
    x1[3] = DMK[:2] * behind[:2] / behind[2] + DMK[2:4]
    x2[3] = DMK[9:11] * c2[:2] / c2[2] + DMK[11:13]
    res = triangulate_ref(x1, x2, DMK)
    mask = np.array([False, True, False, True, False])
    for a in (triangulate_linear_ref(x1, x2, DMK), res.X, res.residual):
        np.testing.assert_array_equal(np.isnan(a).all(axis=1), mask)
        np.testing.assert_array_equal(np.isnan(a).any(axis=1), mask)
    # el resto no depende de los demás puntos del lote
    np.testing.assert_array_equal(res.X[~mask], good.X[~mask])
    dobs, dpar = triangulation_jac_ref(res.X, DMK)
    np.testing.assert_array_equal(np.isnan(dobs).all(axis=(1, 2)), mask)
    np.testing.assert_array_equal(np.isnan(dpar).any(axis=(1, 2)), mask)
    lost = np.isnan(epipolar_residual_ref(x1, x2, DMK))
    np.testing.assert_array_equal(lost, [False, True, False, False, False])


def test_parallel_rays_are_nan():
    q = np.r_[1000.0, 1000.0, 500.0, 500.0, np.zeros(5)]
    params = np.r_[q, q, np.zeros(3), [-100.0, 0.0, 0.0]]
    x = np.array([[500.0, 500.0], [600.0, 450.0]])
    assert np.isnan(triangulate_ref(x, x, params).X).all()
    assert np.isnan(triangulate_ref(x[0], x[0], params).X).all()


def test_shapes_follow_the_input():
    X = _cloud()[:6]
    x1, x2 = _observe(X, DMK)
    whole = triangulate_ref(x1, x2, DMK)
    grid = triangulate_ref(x1.reshape(2, 3, 2), x2.reshape(2, 3, 2), DMK)
    assert grid.X.shape == (2, 3, 3) and grid.residual.shape == (2, 3, 4) and grid.iterations.shape == (2, 3)
    np.testing.assert_array_equal(grid.X.reshape(-1, 3), whole.X)
    one = triangulate_ref(x1[4], x2[4], DMK)
    assert one.X.shape == (3,) and one.iterations.shape == ()
    np.testing.assert_array_equal(one.X, whole.X[4])
    assert epipolar_residual_ref(x1[4], x2[4], DMK).shape == ()
    assert triangulate_ref(np.empty((0, 2)), np.empty((0, 2)), DMK).X.shape == (0, 3)


def test_invalid_arguments():
    x = np.zeros((4, 2))
    with pytest.raises(ValueError, match="misma forma"):
        triangulate_ref(x, x[:3], DMK)
    with pytest.raises(ValueError, match="24 elementos"):
        triangulate_ref(x, x, DMK[:18])
    with pytest.raises(ValueError, match="no finitos"):
        epipolar_residual_ref(x, x, np.where(np.arange(24) == 3, np.nan, DMK))
    with pytest.raises(ValueError, match="T es nula"):
        epipolar_residual_ref(x, x, np.r_[DMK[:21], 0, 0, 0])
    with pytest.raises(ValueError, match="forma"):
        project_ref(np.zeros((4, 2)), DMK[:9])
    with pytest.raises(ValueError, match="9 elementos"):
        project_ref(np.zeros((4, 3)), DMK[:5])
