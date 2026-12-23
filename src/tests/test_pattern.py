"""Marco de la placa de círculos y centro del píxel de ``cornerSubPix`` (T-06; D-016, D-069, D-075)."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import cv2
import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from richelieu_dic.stereo import (
    CirclePattern,
    check_visible_side,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
)

SVG = Path(__file__).parents[2] / "docs" / "patron" / "patron_calibracion_300x250_produccion.svg"
PLATE = CirclePattern()
C0 = 2251.5
INTR = np.r_[12774.0, 12774.0, C0, C0, np.zeros(5)]
K = np.array([[INTR[0], 0, C0], [0, INTR[1], C0], [0, 0, 1.0]])
COLUMN, ROW = np.arange(357) % 21, np.arange(357) // 21
# índice que se asigna a cada círculo si la rejilla se recorre al revés
MIRRORED = {"columnas": ROW * 21 + 20 - COLUMN, "filas": (16 - ROW) * 21 + COLUMN}
TURNED = (16 - ROW) * 21 + 20 - COLUMN


# --------------------------------------------------------------------------- coordenadas y numeración
def _svg_circles():
    circles = [e for e in ET.parse(SVG).iter() if e.tag.endswith("}circle")]
    return np.array([[float(e.get(k)) for k in ("cx", "cy", "r")] for e in circles])


def test_matches_the_production_drawing():
    circles = _svg_circles()
    assert len(circles) == len(PLATE) == 357
    points = PLATE.from_drawing(circles[:, :2])
    distance = np.linalg.norm(points[:, None] - PLATE.points[None], axis=-1)
    nearest = distance.argmin(axis=1)
    assert np.unique(nearest).size == 357
    assert distance.min(axis=1).max() <= 1e-9
    assert np.abs(2.0 * circles[:, 2] - PLATE.diameters[nearest]).max() <= 1e-9


def test_documented_circles():
    """Tabla de D-069 y de ``requisitos_calibracion.md`` §3."""
    for column, row, index, xyz in [
        (0, 0, 0, (0, 0, 0)),
        (10, 6, 136, (120, 72, 0)),
        (10, 8, 178, (120, 96, 0)),
        (13, 8, 181, (156, 96, 0)),
        (20, 16, 356, (240, 192, 0)),
    ]:
        assert PLATE.index(column, row) == index
        np.testing.assert_array_equal(PLATE.points[index], xyz)
    assert [PLATE.mark_index(m) for m in "OXY"] == [178, 181, 136]
    np.testing.assert_array_equal(PLATE.from_drawing([30.0, 29.0]), [0.0, 0.0, 0.0])


def test_marks_do_not_enter_the_adjustment():
    assert PLATE.used.sum() == 354
    np.testing.assert_array_equal(np.flatnonzero(~PLATE.used), [136, 178, 181])
    np.testing.assert_array_equal(np.flatnonzero(PLATE.diameters == 6.0), [136, 178, 181])


def test_marks_define_the_axes():
    O, X, Y = (PLATE.points[PLATE.mark_index(m)] for m in "OXY")
    np.testing.assert_array_equal(X - O, [36.0, 0.0, 0.0])  # la marca X, en +X
    np.testing.assert_array_equal(Y - O, [0.0, -24.0, 0.0])  # la marca Y, por encima: en −Y


@pytest.mark.parametrize("relabel", [*MIRRORED.values(), TURNED], ids=[*MIRRORED, "giro"])
def test_no_grid_symmetry_keeps_the_marks(relabel):
    marks = set(np.flatnonzero(~PLATE.used))
    assert set(relabel[sorted(marks)]) != marks


def test_index_rejects_circles_outside():
    for column, row in [(21, 0), (0, 17), (-1, 0)]:
        with pytest.raises(ValueError, match="no hay círculo"):
            PLATE.index(column, row)
    with pytest.raises(ValueError, match="marca"):
        PLATE.mark_index("Z")
    with pytest.raises(ValueError, match="forma"):
        PLATE.from_drawing([1.0, 2.0, 3.0])


# --------------------------------------------------------------------------- pose y cara visible
def _pose(tilt_axis, tilt, spin, distance=1000.0):
    """Pose con el centro de la placa en el eje óptico; ``tilt``: inclinación respecto a la vista frontal."""
    a = tilt * np.asarray(tilt_axis, dtype=float) / np.linalg.norm(tilt_axis)
    R = rotation_matrix_ref([a[0], a[1], 0.0]) @ rotation_matrix_ref([0.0, 0.0, spin])
    return R, np.array([0.0, 0.0, distance]) - R @ np.array([120.0, 96.0, 0.0])


def _solve(x, points=PLATE.points):
    ok, rvec, T = cv2.solvePnP(points, x, K, None)
    assert ok
    rvec, T = cv2.solvePnPRefineLM(points, x, K, None, rvec, T)
    rms = np.sqrt(((project_ref(points, INTR, rvec, T) - x) ** 2).sum(axis=1).mean())
    return rotation_matrix_ref(rvec), T.ravel(), rms


def _facing(R, T):
    """Coseno entre Z de la placa y el rayo a su centro: positivo si se ve de frente."""
    c = R @ np.array([120.0, 96.0, 0.0]) + T
    return R[:, 2] @ c / np.linalg.norm(c)


@pytest.mark.parametrize("tilt", [15.0, 30.0])
@pytest.mark.parametrize("axis", [(1, 0), (0, 1), (-1, 0), (0, -1), (1, -1)])
def test_recovered_pose(axis, tilt):
    R, T = _pose(axis, np.deg2rad(tilt), 0.1)
    x = project_ref(PLATE.points, INTR, rotation_vector_ref(R), T)
    check_visible_side(x, PLATE.points)
    Rb, Tb, rms = _solve(x)
    assert rms <= 1e-6
    assert np.linalg.det(Rb) == pytest.approx(1.0, abs=1e-12)
    assert np.linalg.norm(rotation_vector_ref(Rb @ R.T)) <= 1e-6
    assert _facing(Rb, Tb) > 0.8


def test_frontal_plate_axes_are_parallel_to_the_image():
    """De frente, X de la placa va hacia las columnas e Y hacia las filas crecientes."""
    R, T = _pose((1, 0), 0.0, 0.0)
    x = project_ref(PLATE.points, INTR, rotation_vector_ref(R), T)
    step = 12.0 * INTR[0] / 1000.0
    np.testing.assert_allclose(x[1] - x[0], [step, 0.0], atol=1e-9)
    np.testing.assert_allclose(x[21] - x[0], [0.0, step], atol=1e-9)


@pytest.mark.parametrize("relabel", MIRRORED.values(), ids=MIRRORED)
def test_mirrored_numbering_fits_but_is_rejected(relabel):
    """El determinante no basta (D-075): el reflejo ajusta con RMS nulo y det = +1, visto por detrás."""
    R, T = _pose((1, -1), np.deg2rad(25.0), 0.1)
    x = project_ref(PLATE.points, INTR, rotation_vector_ref(R), T)[relabel]
    Rb, Tb, rms = _solve(x)
    assert rms <= 1e-4 and np.linalg.det(Rb) == pytest.approx(1.0, abs=1e-12)
    assert _facing(Rb, Tb) < -0.8
    with pytest.raises(ValueError, match="reflejo"):
        check_visible_side(x, PLATE.points)


def test_half_turn_is_invisible_to_the_geometry():
    """El giro de 180° ajusta y se ve de frente: solo lo resuelven las marcas."""
    R, T = _pose((1, -1), np.deg2rad(25.0), 0.1)
    x = project_ref(PLATE.points, INTR, rotation_vector_ref(R), T)[TURNED]
    check_visible_side(x, PLATE.points)
    Rb, Tb, rms = _solve(x)
    assert rms <= 1e-4 and _facing(Rb, Tb) > 0.8


def test_visible_side_over_random_poses():
    """1000 poses de hasta 80°, a 400 mm (perspectiva fuerte) y con la placa cortada."""
    rng = np.random.default_rng(3601)
    points = PLATE.points
    for _ in range(1000):
        R, T = _pose(rng.normal(size=2), np.deg2rad(rng.uniform(0, 80)), rng.uniform(-np.pi, np.pi), 400.0)
        x = project_ref(points, INTR, rotation_vector_ref(R), T)
        c0, r0 = rng.integers(0, 18), rng.integers(0, 14)  # recorte rectangular de al menos 4 × 4 círculos
        c1, r1 = rng.integers(c0 + 3, 21), rng.integers(r0 + 3, 17)
        cut = (COLUMN >= c0) & (COLUMN <= c1) & (ROW >= r0) & (ROW <= r1)
        x[~cut] = np.nan
        check_visible_side(x, points)
        check_visible_side(x[cut], points[cut, :2])
        for relabel in MIRRORED.values():
            with pytest.raises(ValueError, match="reflejo"):
                check_visible_side(x[relabel], points)


def test_visible_side_needs_a_plane():
    points = PLATE.points
    x = points[:, :2] * 13.0
    with pytest.raises(ValueError, match="alineados"):
        check_visible_side(x[:21], points[:21])
    with pytest.raises(ValueError, match="al menos 3"):
        check_visible_side(np.where(np.arange(357)[:, None] < 2, x, np.nan), points)
    with pytest.raises(ValueError, match="forma"):
        check_visible_side(x[:5], points[:4])


# --------------------------------------------------------------------------- centro del píxel de cornerSubPix
# Los valores de richelieu_calibration: SUBPIX_WINDOW, SUBPIX_ZERO_ZONE y SUBPIX_CRITERIA
CRITERIA = (cv2.TERM_CRITERIA_EPS + cv2.TERM_CRITERIA_MAX_ITER, 100, 1e-5)
N_CORNERS = 200


def _corner_image(cx, cy, a, b, size=41, ss=8, pad=6):
    """Esquina de tablero en ``(cx, cy)``, con lados a ángulos ``a`` y ``b``, integrada en cada píxel.

    El píxel (fila r, columna c) abarca ``[c − ½, c + ½] × [r − ½, r + ½]`` (D-016). Desenfoque de σ = 0,7 px.
    """
    offsets = (np.arange(ss) + 0.5) / ss - 0.5
    g = (np.arange(-pad, size + pad)[:, None] + offsets).ravel()
    X, Y = np.meshgrid(g - cx, g - cy)
    side = (X * np.sin(a) - Y * np.cos(a)) * (X * np.sin(b) - Y * np.cos(b))
    image = gaussian_filter((side > 0).astype(np.float64), 0.7 * ss, truncate=5.0)
    n = size + 2 * pad
    return 300.0 + 2300.0 * image.reshape(n, ss, n, ss).mean(axis=(1, 3))[pad:-pad, pad:-pad]


def _corner_errors(noise, origin=0.0):
    """Error ``(n, 2)`` de ``cornerSubPix``; ``origin`` desplaza la verdad, como si el origen fuera otro."""
    rng = np.random.default_rng(3602)
    errors = np.empty((N_CORNERS, 2))
    for i in range(N_CORNERS):
        c = 20.0 + rng.uniform(-0.5, 0.5, 2)
        a = rng.uniform(0.0, np.pi)
        image = _corner_image(*c, a, a + np.pi / 2 + rng.uniform(-0.35, 0.35))
        image = (image + rng.normal(0.0, noise, image.shape)).astype(np.float32)
        start = (c + rng.uniform(-1.0, 1.0, 2)).astype(np.float32).reshape(1, 1, 2)
        errors[i] = cv2.cornerSubPix(image, start, (11, 11), (-1, -1), CRITERIA).ravel() - (c + origin)
    return errors


@pytest.mark.parametrize("noise", [0.0, 20.0])
def test_cornersubpix_uses_our_pixel_origin(noise):
    """Sesgo medio + 2u ≤ 0,01 px (D-035) con el centro del primer píxel en (0, 0)."""
    e = _corner_errors(noise)
    bias, u = np.abs(e.mean(axis=0)), e.std(axis=0, ddof=1) / np.sqrt(N_CORNERS)
    assert np.all(bias + 2.0 * u <= 0.01)
    assert np.abs(e).max() <= 0.1  # ninguna esquina perdida


def test_cornersubpix_would_reveal_a_half_pixel_origin():
    assert np.abs(_corner_errors(0.0, origin=0.5).mean(axis=0)).min() >= 0.4
