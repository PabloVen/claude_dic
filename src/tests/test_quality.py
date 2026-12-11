"""T-17: gradiente medio de intensidad (``dic2d.mig``, D-052)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from richelieu_dic.dic2d import mig, mig_12bit


def _rampa(shape, a, gx, gy):
    Y, X = np.mgrid[0 : shape[0], 0 : shape[1]].astype(np.float64)
    return a + gx * X + gy * Y


def _mig_bucle(f, roi=None):
    """Ec. 5 de Pan et al. (2010) con diferencias centrales, escrita píxel a píxel."""
    f = np.asarray(f, dtype=np.float64)
    h, w = f.shape
    s, n = 0.0, 0
    for i in range(1, h - 1):
        for j in range(1, w - 1):
            if roi is not None and not (
                roi[i, j] and roi[i, j - 1] and roi[i, j + 1] and roi[i - 1, j] and roi[i + 1, j]
            ):
                continue  # fmt: skip
            fx = (f[i, j + 1] - f[i, j - 1]) / 2
            fy = (f[i + 1, j] - f[i - 1, j]) / 2
            s += math.sqrt(fx * fx + fy * fy)
            n += 1
    return s / n


# --- Criterio 1: rampa --------------------------------------------------------------------------


@pytest.mark.parametrize(("gx", "gy"), [(0.7, 0.0), (0.0, 3.0), (25.5 * 0.6, -25.5 * 0.8), (-3.0, 0.0)])
def test_rampa(gx, gy):
    f = _rampa((40, 50), 1000.0, gx, gy)
    assert abs(mig(f) - math.hypot(gx, gy)) <= 1e-9
    roi = np.zeros(f.shape, dtype=bool)
    roi[5:30, 10:45] = True
    assert abs(mig(f, roi) - math.hypot(gx, gy)) <= 1e-9


# --- Criterio 2: definición, ROI ------------------------------------------------------------------


def test_igual_a_la_definicion():
    f = np.random.default_rng(3).uniform(0, 4095, (7, 9))
    assert abs(mig(f) - _mig_bucle(f)) <= 1e-12


def test_roi_irregular_igual_a_la_definicion():
    rng = np.random.default_rng(4)
    f = rng.uniform(0, 255, (20, 24))
    roi = rng.uniform(size=f.shape) < 0.8
    assert abs(mig(f, roi) - _mig_bucle(f, roi)) <= 1e-12


def test_roi_rectangular_igual_al_recorte():
    f = np.random.default_rng(5).normal(2000, 300, (60, 70))
    roi = np.zeros(f.shape, dtype=bool)
    roi[10:40, 15:55] = True
    # el recorte de la ROI: sus píxeles interiores son los de la ROI erosionada
    assert abs(mig(f, roi) - mig(f[10:40, 15:55])) <= 1e-12


def test_escalon_fuera_de_la_roi_no_cuenta():
    f = np.random.default_rng(6).normal(2000, 300, (50, 50))
    roi = np.zeros(f.shape, dtype=bool)
    roi[10:40, 10:40] = True
    base = mig(f, roi)
    g = f.copy()
    g[:, :10] += 3000.0  # escalón justo en el borde izquierdo de la ROI (columnas 9 → 10)
    g[45:, :] -= 1500.0
    assert mig(g, roi) == base
    assert mig(g) > mig(f)  # sin ROI, el escalón sí cuenta


def test_borde_no_envuelve():
    # si las diferencias envolvieran el borde, la primera y la última columna se mezclarían
    f = _rampa((10, 12), 0.0, 100.0, 0.0)
    assert mig(f) == pytest.approx(100.0, abs=1e-12)


# --- Criterio 3: escala, tipos y 12 bit -------------------------------------------------------------


def test_escala_y_desplazamiento():
    f = np.random.default_rng(7).uniform(0, 255, (30, 40))
    for a, b in ((2.5, 100.0), (-0.3, 7.0), (16.0, 0.0)):
        assert abs(mig(a * f + b) - abs(a) * mig(f)) <= 1e-12 * max(1.0, abs(a) * mig(f))


def test_tipos_de_imagen():
    f = np.random.default_rng(8).integers(0, 256, (30, 40)).astype(np.uint8)
    base = mig(f)
    for t in (np.uint16, np.float32, np.float64):
        assert mig(f.astype(t)) == base


def test_mig_12bit():
    assert mig_12bit(10.0, 8) == pytest.approx(10.0 * 4095 / 255, rel=1e-15)
    assert mig_12bit(10.0, 12) == 10.0
    assert mig_12bit(10.0, 16) == pytest.approx(10.0 * 4095 / 65535, rel=1e-15)


# --- Criterio 4: argumentos inválidos ----------------------------------------------------------------


IMG = np.ones((10, 10))


@pytest.mark.parametrize(
    ("caso", "exc", "args"),
    [
        ("int32", TypeError, (IMG.astype(np.int32),)),
        ("bool", TypeError, (IMG > 0,)),
        ("3D", ValueError, (np.ones((3, 10, 10)),)),
        ("2 × 10", ValueError, (np.ones((2, 10)),)),
        ("10 × 2", ValueError, (np.ones((10, 2)),)),
        ("NaN", ValueError, (np.where(np.eye(10) > 0, np.nan, 1.0),)),
        ("roi de otra forma", ValueError, (IMG, np.ones((9, 10), dtype=bool))),
        ("roi no booleana", ValueError, (IMG, np.ones((10, 10)))),
        ("roi sin interior", ValueError, (IMG, np.eye(10, dtype=bool))),
        ("roi vacía", ValueError, (IMG, np.zeros((10, 10), dtype=bool))),
    ],
    ids=lambda v: v if isinstance(v, str) else "",
)
def test_mig_invalido(caso, exc, args):
    with pytest.raises(exc):
        mig(*args)


@pytest.mark.parametrize("bits", [0, 17, -8, 8.0, True])
def test_mig_12bit_invalido(bits):
    with pytest.raises(ValueError):
        mig_12bit(1.0, bits)
