"""Campaña de emparejamiento izquierda-derecha (etapa 3, T-14; D-079)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.stereo import epipolar_residual_ref, project_ref, rotation_matrix_ref

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import correspondencias_estereo as ce

PARAMS = ce.par()


@pytest.mark.parametrize("posicion", ce.POSICIONES)
@pytest.mark.parametrize("nombre", ce.SUPERFICIES)
def test_escenas(nombre, posicion):
    """La superficie pasa por donde se pide, con su inclinación, y las ventanas miran al mismo punto."""
    grados, eje, _ = ce.SUPERFICIES[nombre]
    v = ce.vistas(ce.SUPERFICIES[nombre], ce.POSICIONES[posicion], PARAMS, ventana=200)
    x = np.array([np.array(f.forward(0.0, 0.0)) for f in v])
    assert np.abs(x - 100.0).max() <= 0.5
    # la distorsión desplaza el punto unos píxeles en la esquina
    assert np.abs(x[0] + v[0].origin - ce.POSICIONES[posicion]).max() < 20.0
    normal = (rotation_matrix_ref(v[0].rvec) @ [0, 0, 1.0]) @ rotation_matrix_ref(-0.5 * PARAMS[18:21])
    esperada = rotation_matrix_ref(np.deg2rad([grados, 0, 0] if eje == "x" else [0, grados, 0])) @ [0, 0, 1.0]
    np.testing.assert_allclose(normal, esperada, atol=1e-12)
    x2 = np.stack(ce.correspondencia(v, 90.0, 120.0)) + v[1].origin
    assert abs(epipolar_residual_ref(np.array([90.0, 120.0]) + v[0].origin, x2, PARAMS)) <= 1e-9


def test_poi_comunes():
    """Solo cuentan los POI cuyo subset cabe, con margen, en la segunda ventana."""
    v = ce.vistas(ce.SUPERFICIES["plana a 0°"], ce.POSICIONES["centro"], PARAMS, ventana=200)
    x, y = np.array([100.0, 18.0, 100.0, 181.0]), np.array([100.0, 100.0, 185.0, 100.0])
    assert ce.comunes(v, x, y, ventana=200).tolist() == [True, False, False, False]


@pytest.mark.parametrize(
    ("nombre", "posicion"), [("plana a +45°", "centro"), ("cilindro convexo, 100 mm", "esquina")]
)
def test_par_sintetico(nombre, posicion):
    """De principio a fin: superficie, dos imágenes con ruido, ``correlate`` y residuo epipolar."""
    f1, f2 = ce.caso_sintetico((nombre, ce.SUPERFICIES[nombre], posicion, 0, 200, (1, 2)))
    assert (f1["orden"], f2["orden"]) == (1, 2)
    for f in (f1, f2):
        assert f["poi"] > 150 and f["validos"] == 1.0
        assert ce.cumple(f)
    assert f1["sd_epipolar"] < 0.75 * f2["sd_epipolar"] < 0.02
    assert abs(f2["sesgo_u"][0]) < 0.004
    if "cilindro" in nombre:  # el orden 1 no sigue la curvatura
        assert 0.007 < f1["sesgo_u"][0] < 0.019


def test_criterio():
    f = {"validos": 0.96, "sesgo_epipolar": [-0.006, 0.0015]}
    assert ce.cumple(f)
    assert not ce.cumple(f | {"validos": 0.94})
    assert not ce.cumple(f | {"sesgo_epipolar": [-0.006, 0.0025]})
    assert not ce.cumple({"validos": 0.0})


def test_ajustar_pose():
    """Recupera el giro y la dirección de la base con puntos de un plano inclinado, y no toca los intrínsecos."""
    q = np.array([-0.001, 0.37, 0.007, -0.0013, 0.2])
    params = ce._params_nominales(q)
    assert np.linalg.norm(params[21:]) == pytest.approx(ce.BASE_B1)
    rng = np.random.default_rng(1)
    P = np.c_[rng.uniform(-100, 100, (400, 2)), np.full(400, 1000.0)]
    P[:, 2] += 0.2 * P[:, 0]
    x1 = project_ref(P, params[:9])
    x2 = project_ref(P, params[9:18], params[18:21], params[21:])
    obtenido = ce.ajustar_pose(x1, x2 + rng.normal(0, 0.005, x2.shape))
    np.testing.assert_array_equal(obtenido[:18], params[:18])
    np.testing.assert_allclose(obtenido[18:21], params[18:21], atol=3e-4)
    np.testing.assert_allclose(obtenido[21:], params[21:], atol=0.2)
    assert epipolar_residual_ref(x1, x2, obtenido).std() < 0.001


def test_parte_suave():
    x1 = np.random.default_rng(2).uniform(900, 3300, (500, 2))
    e = 1e-3 * ((x1[:, 0] - 2000) / 1000) ** 2 - 2e-3 * x1[:, 1] / 1000
    np.testing.assert_allclose(ce._parte_suave(x1, e), e, atol=1e-12)


def test_consola(tmp_path, monkeypatch, capsys):
    """La campaña corta escribe el JSON y la tabla; el código de salida dice si cumple."""
    fila = {"superficie": "plana a 0°", "posicion": "centro", "poi": 10, "validos": 1.0, "semillas": ["fft"]}
    medido = {"sesgo_epipolar": [0.001, 0.001], "sd_epipolar": 0.01, "sesgo_u": [0.0, 0.0]}
    monkeypatch.setattr(ce, "caso_sintetico", lambda a: [fila | medido | {"orden": o} for o in a[5]])
    orden = ["--rapido", "--procesos", "1", "--out", str(tmp_path)]
    assert ce.main(orden) == 0
    res = json.loads((tmp_path / "resultados.json").read_text(encoding="utf-8"))
    assert res["cumple"] is True and len(res["sinteticas"]) == 6 and res["reales"] == []
    assert "+0.0010 ± 0.0020" in capsys.readouterr().out
    medido["sesgo_epipolar"] = [0.02, 0.001]
    assert ce.main(orden) == 1


@pytest.mark.data
@pytest.mark.skipif(
    not (ce.camara_real.carpeta() / "B1").is_dir(), reason="sin las series de la cámara (datasets/)"
)
def test_par_real():
    """Un par de B1 a tamaño completo, con el orden que usará la T-15."""
    r = ce.caso_real((0, 1))
    assert r["poi"] > 6000 and r["validos"] > 0.99 and r["zncc_mediana"] > 0.99
    assert r["disparidad_u"][0] > 90 and r["disparidad_u"][1] < 180
    assert r["angulo_grados"] == pytest.approx(21.2, abs=0.3)
    assert r["residuo_suave"]["rms"] < 0.02 and r["residuo_resto"] < 0.006
    assert set(r["mapa"]) == {"1", "2", "3"}
