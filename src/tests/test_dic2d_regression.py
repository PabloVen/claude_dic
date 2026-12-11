"""T-18: regresión rápida de la correlación 2D completa (``dic2d.correlate``) para la CI.

Cinco casos pequeños (128–192 px, semilla fija) con cotas holgadas frente a lo medido, para que un cambio que
estropee el IC-GN, la propagación, las semillas o la API falle en segundos. Las cifras finas son de las campañas.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from richelieu_dic.dic2d import correlate
from richelieu_dic.synthetic import Affine, Camera, Quadratic, Translation, generate_speckle, render_image

CAM = Camera()
SEMILLA = 5


def _par(size, deformation, noise=True):
    shape = (size, size)
    pattern = generate_speckle(shape, 4.0, rng=SEMILLA)
    ref = render_image(pattern, None, shape, CAM, rng=1, noise=noise)
    cur = render_image(pattern, deformation, shape, CAM, rng=2, noise=noise)
    return ref, cur


def _errores(r, deformation):
    if deformation is None:
        u = v = np.zeros(r.x.size)
    else:
        u, v = deformation.displacement(r.x, r.y)
    return r.u - u, r.v - v


def _informe(nombre, eu, ev):
    e = np.hypot(eu, ev)
    rms = math.sqrt(float(np.mean(e**2)))
    print(f"{nombre}: media ({eu.mean():+.4f}, {ev.mean():+.4f}) px, RMS {rms:.4f}, máx. {e.max():.4f}")
    return rms, float(e.max())


def test_traslacion_subpixel_sin_ruido():
    d = Translation(0.37, -0.62)
    r = correlate(*_par(128, d, noise=False))
    assert np.all(r.status == 0)
    eu, ev = _errores(r, d)
    _, emax = _informe("traslación sin ruido", eu, ev)
    assert abs(eu.mean()) <= 0.01 and abs(ev.mean()) <= 0.01
    assert emax <= 0.005


def test_afin_con_rotacion_orden1():
    c = (79.5, 79.5)
    d = Affine.from_strain(exx=0.005, eyy=-0.002, rotation=math.radians(3.0), center=c, t=(1.2, -0.8))
    r = correlate(*_par(160, d))
    assert np.all(r.status == 0)
    rms, emax = _informe("afín con rotación de 3°", *_errores(r, d))
    assert rms <= 0.02 and emax <= 0.05
    H = np.asarray(d.F) - np.eye(2)  # gradiente constante de la afín; p[2:6] = (ux, uy, vx, vy)
    dH = r.p[:, 2:6].mean(axis=0) - H.ravel()
    print(f"  media de p[2:6] − H: {dH}")
    assert np.all(np.abs(dH) <= 5e-4)


def test_cuadratica_orden2():
    c = (79.5, 79.5)
    p = np.array([0.8, -0.5, 0.004, 0.001, -0.002, 0.003, 4e-5, -3e-5, 2e-5, 3e-5, -2e-5, 1e-5])
    d = Quadratic(p, c)
    r = correlate(*_par(160, d), order=2)
    assert np.all(r.status == 0) and r.p.shape[1] == 12
    rms, emax = _informe("cuadrática, orden 2", *_errores(r, d))
    assert rms <= 0.03 and emax <= 0.08


def test_ruido_estatico():
    r = correlate(*_par(128, None))
    assert np.all(r.status == 0)
    eu, ev = _errores(r, None)
    _informe("estático", eu, ev)
    print(f"  σ ({eu.std():.4f}, {ev.std():.4f}) px")
    assert eu.std() <= 0.03 and ev.std() <= 0.03
    assert abs(eu.mean()) <= 0.01 and abs(ev.mean()) <= 0.01


def test_propagacion_con_agujero():
    n = 192
    Y, X = np.mgrid[0:n, 0:n]
    r2 = (X - 95.5) ** 2 + (Y - 95.5) ** 2
    roi = (r2 <= 85**2) & (r2 >= 30**2)
    d = Translation(2.3, -1.4)
    r = correlate(*_par(n, d), roi)
    dentro = roi[r.y.astype(int), r.x.astype(int)]
    assert dentro.sum() > 200 and (~dentro).sum() > 0
    assert np.all(r.status[dentro] == 0) and np.all(r.status[~dentro] == 6)
    eu, ev = _errores(r, d)
    rms, _ = _informe("corona", eu[dentro], ev[dentro])
    assert rms <= 0.02
    semillas = r.parameters["auto_seeds"]
    assert len(semillas) >= 1
    for s in semillas:
        assert roi[s["y"], s["x"]], s


@pytest.mark.parametrize("caso", ["traslación", "estático"])
def test_reproducible(caso):
    d = Translation(0.37, -0.62) if caso == "traslación" else None
    a = correlate(*_par(128, d))
    b = correlate(*_par(128, d))
    assert np.array_equal(a.p, b.p, equal_nan=True) and np.array_equal(a.status, b.status)
