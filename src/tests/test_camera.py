import numpy as np
import pytest

from richelieu_dic.synthetic import Camera


@pytest.mark.parametrize("level", [0.1, 0.5, 0.85])
def test_noise_statistics_match_model(level):
    cam = Camera()
    img = cam.digitize(np.full((400, 400), level), rng=7).astype(float)
    expected_mean = level * cam.full_well * cam.gain
    expected_std = float(cam.noise_std_dn(level))
    # 160 000 muestras: error relativo de la std ~ 0,2 %; la cuantización añade 1/12 DN^2
    assert img.mean() == pytest.approx(expected_mean, abs=0.05)
    assert img.std() == pytest.approx(np.sqrt(expected_std**2 + 1 / 12), rel=0.01)


def test_saturation_clips_to_max():
    cam = Camera()
    img = cam.digitize(np.full((10, 10), 1.5), noise=False)
    assert np.all(img == cam.max_dn)


def test_noise_free_quantization():
    cam = Camera()
    img = cam.digitize(np.array([[0.0, 0.5, 1.0]]), noise=False)
    assert img.tolist() == [[0, int(np.rint(0.5 * cam.full_well * cam.gain)), cam.max_dn]]
