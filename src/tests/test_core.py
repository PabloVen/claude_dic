import numpy as np
import pytest

from richelieu_dic import core


def test_reference_affine_invariance():
    rng = np.random.default_rng(0)
    f = rng.normal(size=(21, 21))
    assert core.znssd_ref(f, 3.0 * f + 50.0) == pytest.approx(0.0, abs=1e-14)
    assert core.znssd_ref(f, -f) == pytest.approx(4.0)


def test_reference_value():
    f = np.array([1, 5, 2, 8, 3, 9, 4, 7.0])
    g = np.array([2, 4, 3, 7, 3, 8, 6, 6.0])
    assert core.znssd_ref(f, g) == pytest.approx(0.14181298666350162, rel=1e-13)


def test_constant_subset_rejected():
    with pytest.raises(ValueError):
        core.znssd_ref(np.ones(9), np.arange(9.0))


@pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")
def test_cpp_matches_reference():
    rng = np.random.default_rng(1)
    for _ in range(20):
        f = rng.uniform(0, 4095, size=(31, 31))
        g = f + rng.normal(0, 20, size=f.shape)
        assert core._core.znssd(f, g) == pytest.approx(core.znssd_ref(f, g), rel=1e-12, abs=1e-15)


@pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")
def test_cpp_rejects_size_mismatch():
    with pytest.raises(ValueError):
        core._core.znssd(np.ones(4), np.ones(5))
