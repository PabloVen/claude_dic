"""Campaña E-10 (T-10): las piezas de ``validacion/convergencia.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

cv = pytest.importorskip("validacion.convergencia", reason="sin la carpeta validacion/ del repositorio")

needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión compilada")

MINIMA = {
    "size": 160,
    "patrones": 1,
    "semilla": 3,
    "paso": 16,
    "margen": 40,
    "subsets": (25,),
    "ordenes": (1,),
    "grados": (3,),
    "tols": (1e-2, 1e-4),
    "errores": (0.0, 1.0, 2.0),
    "angulos": (0.0, 2.0),
}


# --- Reglas ------------------------------------------------------------------------------------


def test_elegir_tol():
    assert cv.elegir_tol({1e-2: 2e-3, 1e-3: 5e-4, 1e-4: 1e-5}) == 1e-3
    assert cv.elegir_tol({1e-2: 1e-3, 1e-3: 5e-4}) == 1e-2  # el umbral es ≤
    assert cv.elegir_tol({1e-2: 2e-3, 1e-3: 2e-3}) is None


@pytest.mark.parametrize(
    ("p999", "esperado"), [(0.0, 5), (2.0, 5), (2.6, 10), (5.0, 10), (5.1, 15), (13.0, 30)]
)
def test_elegir_max_iter(p999, esperado):
    assert cv.elegir_max_iter(p999) == esperado


def test_radio_de():
    e = (0.0, 0.5, 1.0, 1.5, 2.0)
    assert cv.radio_de(e, (100, 100, 98.9, 100, 100)) == 0.5  # el primero que baja, aunque luego suba
    assert cv.radio_de(e, (100, 99.0, 99.0, 99.0, 99.0)) == 2.0  # nunca baja: cota inferior
    assert cv.radio_de(e, (50, 100, 100, 100, 100)) is None
    with pytest.raises(ValueError):
        cv.radio_de(e, (100, 100))


def test_convergido():
    truth = np.array([[1.0, 2.0], [1.0, 2.0], [1.0, 2.0], [1.0, 2.0]])
    p = np.array([[1.05, 2.05], [1.5, 2.0], [1.0, 2.0], [np.nan, np.nan]])
    st = np.array([0, 0, 1, 2])
    ok, falsa = cv.convergido(p, st, truth)
    assert ok.tolist() == [True, False, False, False]
    assert falsa.tolist() == [False, True, False, False]


def test_percentiles_vacio():
    assert cv.percentiles(np.array([], dtype=np.int64))["p999"] is None
    assert cv.percentiles(np.array([3, 4]))["max"] == 4


def test_rejilla_y_verdad():
    X, Y = cv.rejilla((160, 160), 16, 40)
    assert X.min() == 40 and X.max() < 120 and X.size == Y.size == 25
    d = cv.estados((79.5, 79.5))["afin"]
    t = cv.verdad(d, X, Y)
    assert t.shape == (25, 6)
    u, v = d.displacement(X, Y)
    np.testing.assert_allclose(t[:, :2], np.column_stack([u, v]), atol=1e-12)
    np.testing.assert_allclose(t[:, 2:6], np.tile([1e-3, 3e-4, 3e-4, -5e-4], (25, 1)), atol=1e-12)


# --- Ejecución mínima --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def minima():
    return cv.campana(**MINIMA)


@needs_core
def test_campana_minima(minima):
    r = minima
    assert set(r) >= {"estudio_tol", "efecto_max_px", "tol_elegido", "radio", "max_iter_elegido", "entorno"}
    assert len(r["estudio_tol"]) == 2  # dos estados
    t = r["radio"]["traslacion"]["s25_o1"]
    assert t["convergido_pct"][0] == 100.0 and t["falsas_pct"][0] == 0.0
    assert r["radio"]["rotacion"]["s25_o1"]["convergido_pct"][0] == 100.0
    # el efecto de tol decrece al bajar tol y no pasa de 0,001 px en este par
    assert r["efecto_max_px"]["0.0001"] <= r["efecto_max_px"]["0.01"] <= 1e-3
    assert r["tol_elegido"] == 1e-2
    assert r["max_iter_elegido"] % 5 == 0
    json.dumps(r)  # serializable


@needs_core
def test_campana_reproducible(minima):
    otra = cv.campana(**MINIMA)
    assert json.dumps(cv.sin_tiempos(otra), sort_keys=True) == json.dumps(
        cv.sin_tiempos(minima), sort_keys=True
    )


@needs_core
def test_verdad_equivocada_no_converge():
    """Error introducido: con la verdad de signo cambiado, nada «converge a la verdad»."""
    size = 160
    centro = (0.5 * (size - 1),) * 2
    d = cv.estados(centro)["afin"]
    seq = cv.semillas(5, 1)[0].spawn(3)
    from richelieu_dic.synthetic import Camera, generate_speckle

    cam = Camera()
    pat = generate_speckle((size, size), cv.DIAMETRO, rng=np.random.default_rng(seq[0]))
    B = core._core.BSplineImage
    fa = B(cv.imagen(pat, None, (size, size), cam, seq[1]), 3)
    fb = B(cv.imagen(pat, d, (size, size), cam, seq[2]), 3)
    X, Y = cv.rejilla((size, size), 16, 40)
    truth = cv.verdad(d, X, Y)
    res = cv.radio_traslacion(fa, fb, X, Y, truth, 25, 1, (0.0, 1.0), np.zeros(X.size), 1e-4)
    assert [r[0] for r in res] == [X.size, X.size]
    mala = truth.copy()
    mala[:, :2] *= -1.0
    res = cv.radio_traslacion(fa, fb, X, Y, mala, 25, 1, (0.0,), np.zeros(X.size), 1e-4)
    assert res[0][0] == 0
