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


# ---- Forma de las entradas (DE-4, D-023): cuenta el número de elementos, no la forma ----

SHAPE_PAIRS = [((4, 4), (16,)), ((16,), (2, 8)), ((2, 2, 4), (4, 4))]


def _pair(shape_f, shape_g):
    rng = np.random.default_rng(7)
    f = rng.uniform(0, 4095, size=16)
    g = f + rng.normal(0, 30, size=16)
    return f.reshape(shape_f), g.reshape(shape_g), f, g


@pytest.mark.parametrize("name", ["znssd", "zncc"])
@pytest.mark.parametrize(("shape_f", "shape_g"), SHAPE_PAIRS)
def test_reference_accepts_different_shapes(name, shape_f, shape_g):
    f, g, f_flat, g_flat = _pair(shape_f, shape_g)
    ref = getattr(core, f"{name}_ref")
    assert ref(f, g) == ref(f_flat, g_flat)


@pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")
@pytest.mark.parametrize("name", ["znssd", "zncc"])
@pytest.mark.parametrize(("shape_f", "shape_g"), SHAPE_PAIRS)
def test_cpp_accepts_different_shapes(name, shape_f, shape_g):
    f, g, f_flat, g_flat = _pair(shape_f, shape_g)
    cpp = getattr(core._core, name)
    ref = getattr(core, f"{name}_ref")
    assert cpp(f, g) == cpp(f_flat, g_flat)
    assert cpp(f, g) == pytest.approx(ref(f, g), rel=1e-12, abs=1e-15)


@pytest.mark.parametrize("name", ["znssd", "zncc"])
@pytest.mark.parametrize(("shape_f", "shape_g"), [((4, 4), (15,)), ((4, 4), (4, 5)), ((3,), (2, 2))])
def test_size_mismatch_rejected_everywhere(name, shape_f, shape_g):
    f = np.arange(np.prod(shape_f), dtype=np.float64).reshape(shape_f)
    g = np.arange(np.prod(shape_g), dtype=np.float64).reshape(shape_g) ** 2
    funcs = [getattr(core, f"{name}_ref"), getattr(core, name)]
    if core.HAVE_CORE:
        funcs.append(getattr(core._core, name))
    for func in funcs:
        with pytest.raises(ValueError):
            func(f, g)
