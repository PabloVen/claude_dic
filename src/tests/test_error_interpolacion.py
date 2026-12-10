"""Campaña E-11 (T-06): las piezas de ``validacion/error_interpolacion.py`` sobre imágenes pequeñas."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.synthetic import Camera
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

ei = pytest.importorskip("validacion.error_interpolacion", reason="sin la carpeta validacion/ del repositorio")

needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión compilada")

SHAPE = (64, 64)
INTERIOR = 12


@pytest.fixture(scope="module")
def escena():
    seq = ei.semillas(7, 1, 1)[0][0]
    pat = ei.patron(SHAPE, 4.0, seq)
    cam = Camera()
    R = render_irradiance(pat, None, SHAPE, cam)
    return pat, cam, R, float(np.ptp(R))


def _rms(escena, s, eje, grado, usar_core=None):
    pat, cam, R, rango = escena
    D = render_irradiance(pat, ei.traslacion(s, eje), SHAPE, cam)
    err = ei.mapa_error(ei.Interpolador(R, grado, usar_core), D, s, eje)
    return ei.rms_interior(err, rango, INTERIOR)[0]


@pytest.mark.parametrize("eje", ["x", "y"])
@pytest.mark.parametrize("grado", [3, 5])
@pytest.mark.parametrize("s", [0.0, 1.0])
def test_traslacion_entera_sin_error(escena, s, eje, grado):
    # Con s entero las muestras coinciden: valida la convención (x = columna) y el signo de x − s.
    assert _rms(escena, s, eje, grado) <= 1e-12


@pytest.mark.parametrize("eje", ["x", "y"])
def test_signo_contrario_da_error(escena, eje):
    pat, cam, R, rango = escena
    D = render_irradiance(pat, ei.traslacion(1.0, eje), SHAPE, cam)
    err = ei.mapa_error(ei.Interpolador(R, 3), D, -1.0, eje)  # signo equivocado
    assert ei.rms_interior(err, rango, INTERIOR)[0] > 1e-2


def test_quintica_mejor_que_cubica(escena):
    c, q = _rms(escena, 0.5, "x", 3), _rms(escena, 0.5, "x", 5)
    assert 0 < q < c < 1e-2


def test_error_maximo_en_medio_pixel(escena):
    r = [_rms(escena, s, "x", 3) for s in (0.1, 0.25, 0.5)]
    assert r[0] < r[1] < r[2]


@needs_core
@pytest.mark.parametrize("grado", [3, 5])
def test_core_igual_que_referencia(escena, grado):
    a = _rms(escena, 0.35, "y", grado, usar_core=True)
    b = _rms(escena, 0.35, "y", grado, usar_core=False)
    assert abs(a - b) <= 1e-12 * b


@pytest.mark.parametrize("eje", ["x", "y"])
def test_exceso_de_borde(escena, eje):
    pat, cam, R, _ = escena
    forma = (SHAPE[0], SHAPE[1] + ei.MARGEN) if eje == "x" else (SHAPE[0] + ei.MARGEN, SHAPE[1])
    R_amp = render_irradiance(pat, None, forma, cam)
    # La imagen ampliada contiene la de referencia: es la misma escena.
    assert np.array_equal(R_amp[: SHAPE[0], : SHAPE[1]], R)
    exc = ei.perfil_exceso(ei.Interpolador(R, 3), ei.Interpolador(R_amp, 3), SHAPE, 0.5, eje, 20, INTERIOR)
    rms = np.sqrt(exc[:, 0] / exc[:, 1])
    assert np.all(exc[:, 1] == SHAPE[0] - 2 * INTERIOR)
    assert rms[0] > 10 * rms[5] > 0
    assert rms[20] < 1e-6 * rms[0]  # decae como |z|^k, z = √3 − 2


def test_distancia_umbral():
    razon = np.array([np.nan, 5.0, 0.5, 0.2, 0.05, 0.3, 0.01])
    assert ei._distancia_umbral(razon, 0.4) == 3
    assert ei._distancia_umbral(razon, 0.25) == 6
    assert ei._distancia_umbral(razon, 1e-3) is None


def test_campana_reproducible():
    kw = {"size": 64, "patrones": 1, "s_valores": np.array([0.0, 0.5]), "control": False, "k_max": 6,
          "interior": INTERIOR, "diametros": (4.0,)}
    a, b = ei.campana(**kw), ei.campana(**kw)
    assert a["diametros"] == b["diametros"]
    g = a["diametros"]["4"]["grados"]
    assert g["3"]["rms"][0] <= 1e-12 and g["3"]["rms"][1] > g["5"]["rms"][1] > 0
    assert "s = 0.5 px" in ei.tabla_markdown(a)
    with pytest.raises(ValueError):
        ei.campana(**{**kw, "s_valores": np.array([0.0, 0.25])})
