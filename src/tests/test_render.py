"""Exactitud del render: comprobaciones por dos caminos independientes."""

import numpy as np
import pytest

from richelieu_dic.synthetic import (
    Affine,
    Camera,
    SpecklePattern,
    Translation,
    dark_fraction,
    generate_series,
    generate_speckle,
    render_image,
    render_irradiance,
)

SHAPE = (96, 112)
CAM = Camera(supersample=4, psf_sigma=0.6)


@pytest.fixture(scope="module")
def pattern():
    return generate_speckle(SHAPE, diameter=4.0, coverage=0.5, rng=123)


def _moved(p: SpecklePattern, centers: np.ndarray) -> SpecklePattern:
    return SpecklePattern(centers, p.sigmas, p.amplitudes, p.domain, p.i_white, p.i_black)


@pytest.mark.parametrize("t", [(0.0, 0.0), (0.3, -0.7), (2.25, 1.5), (-5.0, 3.0)])
def test_translation_equals_moved_pattern(pattern, t):
    """Deformar la imagen = mover las motas. Dos caminos de cálculo distintos."""
    a = render_irradiance(pattern, Translation(*t), SHAPE, CAM)
    b = render_irradiance(_moved(pattern, pattern.centers + np.array(t)), None, SHAPE, CAM)
    assert np.max(np.abs(a - b)) < 1e-10


def test_rotation_equals_rotated_pattern(pattern):
    c = np.array([55.5, 47.5])
    d = Affine.rotation(np.deg2rad(7.0), center=c)
    a = render_irradiance(pattern, d, SHAPE, CAM)
    fx, fy = d.forward(pattern.centers[:, 0], pattern.centers[:, 1])
    b = render_irradiance(_moved(pattern, np.column_stack([fx, fy])), None, SHAPE, CAM)
    assert np.max(np.abs(a - b)) < 1e-10


def test_integer_shift_is_pixel_shift(pattern):
    a = render_irradiance(pattern, Translation(3.0, 0.0), SHAPE, CAM)
    r = render_irradiance(pattern, None, SHAPE, CAM)
    assert np.max(np.abs(a[:, 3:] - r[:, :-3])) < 1e-10


def test_no_blur_matches_bruteforce(pattern):
    """Sin desenfoque y con 1 subpíxel, el render es la evaluación directa del patrón."""
    cam = Camera(supersample=1, psf_sigma=0.0)
    d = Affine.from_strain(0.01, -0.004, rotation=np.deg2rad(1.0), center=(50, 50))
    img = render_irradiance(pattern, d, SHAPE, cam)
    yy, xx = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]].astype(float)
    Xr, Yr = d.inverse(xx, yy)
    ref = pattern.evaluate(Xr, Yr)
    assert np.max(np.abs(img - ref)) < 1e-12


def test_intensity_range_and_dtype(pattern):
    img = render_image(pattern, None, SHAPE, CAM, rng=1)
    assert img.dtype == np.uint16
    assert img.max() <= CAM.max_dn
    ideal = render_irradiance(pattern, None, SHAPE, CAM)
    assert pattern.i_black - 1e-9 <= ideal.min() and ideal.max() <= pattern.i_white + 1e-9


def test_out_of_domain_raises():
    p = generate_speckle(SHAPE, margin=2.0, rng=0)
    with pytest.raises(ValueError):
        render_irradiance(p, Translation(20.0, 0.0), SHAPE, CAM)


def test_series_is_reproducible(pattern):
    defs = [Translation(0.1 * k, 0.0) for k in range(1, 4)]
    a = generate_series(pattern, defs, SHAPE, CAM, seed=42)
    b = generate_series(pattern, defs, SHAPE, CAM, seed=42)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))
    # la imagen k no depende de la longitud de la serie
    c = generate_series(pattern, defs[:1], SHAPE, CAM, seed=42)
    assert np.array_equal(a[1], c[1])
    # semillas distintas -> ruido distinto
    d = generate_series(pattern, defs, SHAPE, CAM, seed=43)
    assert not np.array_equal(a[1], d[1])


def test_default_speckle_meets_rs2():
    """Con los valores por defecto, la fracción oscura cae en el rango R-S2 (40-60 %)."""
    p = generate_speckle((192, 192), rng=5)
    ideal = render_irradiance(p, None, (192, 192), CAM)
    assert 0.40 <= dark_fraction(ideal, p) <= 0.60
