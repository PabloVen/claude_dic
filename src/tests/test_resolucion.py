"""Campaña E-6 (T-21): las piezas de ``validacion/resolucion.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.dic2d import correlate
from richelieu_dic.synthetic import Camera, Sinusoidal, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

rz = pytest.importorskip("validacion.resolucion", reason="sin la carpeta validacion/ del repositorio")


@pytest.fixture(scope="module")
def rapida():
    return rz.campana(rz.RAPIDA, procesos=1)


# --- Teoría ---


@pytest.mark.parametrize("subset", [15, 25, 41])
@pytest.mark.parametrize("lam", [10.0, 17.0, 40.0, 150.0])
def test_teoria_orden1_es_la_media_de_la_ventana(subset, lam):
    w = math.pi / lam
    dirichlet = math.sin(subset * w) / (subset * math.sin(w))
    assert rz.razon_teorica(subset, 1, lam) == pytest.approx(dirichlet, abs=1e-12)


@pytest.mark.parametrize("subset", [15, 21, 41])
@pytest.mark.parametrize("lam", [12.0, 30.0, 100.0])
def test_teoria_orden2_es_savitzky_golay_1d(subset, lam):
    # El campo solo depende de ξ: la proyección 2D se reduce al ajuste cuadrático 1D (Savitzky-Golay)
    k = np.arange(subset) - (subset - 1) / 2.0
    pesos = np.linalg.pinv(np.vander(k, 3, increasing=True))[0]
    assert rz.razon_teorica(subset, 2, lam) == pytest.approx(
        float(pesos @ np.cos(2 * np.pi * k / lam)), abs=1e-12
    )


def test_teoria_limites_y_orden():
    for subset in (15, 25, 41):
        assert rz.razon_teorica(subset, 1, 1e6) == pytest.approx(1.0, abs=1e-6)
        assert rz.razon_teorica(subset, 2, 1e6) == pytest.approx(1.0, abs=1e-6)
        assert rz.razon_teorica(subset, 1, subset) == pytest.approx(0.0, abs=1e-12)  # primer cero
        for lam in (subset, 1.5 * subset, 3 * subset, 10 * subset):
            assert rz.razon_teorica(subset, 2, lam) > rz.razon_teorica(subset, 1, lam)
    with pytest.raises(ValueError):
        rz.razon_teorica(25, 3, 50.0)


def test_lambda_10():
    for subset in (15, 25):
        for order in (1, 2):
            lam = rz.lambda_10(subset, order)
            assert rz.razon_teorica(subset, order, lam) == pytest.approx(0.9, abs=1e-9)
    # orden 1: la media de la ventana pierde un 10 % hacia λ ≈ 4·L; el orden 2 resuelve unas 3 veces más fino
    assert rz.lambda_10(25, 1) / 25 == pytest.approx(4.0, abs=0.05)
    assert rz.lambda_10(25, 2) < rz.lambda_10(25, 1) / 2.5


# --- Medida ---


def test_ajuste_recupera_amplitud_y_desfase():
    rng = np.random.default_rng(3)
    s = rng.uniform(0, 400, 3000)
    lam, fase = 37.0, 1.1
    w = 2 * np.pi / lam
    val = 0.083 * np.sin(w * s + fase) - 0.004 * np.cos(w * s + fase) + 0.02 + rng.normal(0, 0.002, s.size)
    a, b, c = rz.ajuste_sinusoide(s, val, lam, fase)
    assert a == pytest.approx(0.083, abs=3e-4)
    assert b == pytest.approx(-0.004, abs=3e-4)
    assert c == pytest.approx(0.02, abs=3e-4)


def test_correlacion_real_sigue_la_teoria():
    shape, lam, fase = (96, 256), 75.0, 0.7
    cam = Camera()
    pat = generate_speckle(shape, 4.0, rng=np.random.default_rng(11))
    ref = cam.digitize(render_irradiance(pat, None, shape, cam), noise=False)
    d = Sinusoidal(amplitude=rz.AMPLITUD, wavelength=lam, component="y", along="x", phase=fase)
    cur = cam.digitize(render_irradiance(pat, d, shape, cam), noise=False)
    for order in (1, 2):
        m = rz.medir(correlate(ref, cur, subset=15, step=4, order=order), lam, fase)
        assert m["validos"] == 1.0
        assert abs(m["razon"] - rz.razon_teorica(15, order, lam)) <= 0.015
        assert abs(m["desfase"]) <= 0.01


def test_validos_sobre_observables_con_holgura_nula_en_el_margen():
    # Subset 21 y paso 4: la primera fila y la primera columna de POI quedan justo en el margen de D-041 (holgura 0);
    # un desplazamiento hacia el borde las saca (estado 3). No son fallos de correlación: se excluyen por no
    # observables (D-055), como en E-4 y E-13.
    shape, lam, fase = (96, 256), 40.0, 0.3
    cam = Camera()
    pat = generate_speckle(shape, 4.0, rng=np.random.default_rng(5))
    ref = cam.digitize(render_irradiance(pat, None, shape, cam), noise=False)
    d = Sinusoidal(amplitude=rz.AMPLITUD, wavelength=lam, component="y", along="x", phase=fase)
    cur = cam.digitize(render_irradiance(pat, d, shape, cam), noise=False)
    r = correlate(ref, cur, subset=21, step=4)
    m = rz.medir(r, lam, fase, obs=rz.mr.observables(d, r, shape, subset=21, holgura=rz.HOLGURA))
    assert np.any(r.status == 3)
    assert m["validos"] < 0.99
    assert m["validos_obs"] >= 0.99
    assert m["observables"] < m["poi"]
    # sin holgura, la columna izquierda (u verdadero = 0, holgura nula) cuenta como observable y falla a medias
    m0 = rz.medir(r, lam, fase, obs=rz.mr.observables(d, r, shape, subset=21))
    assert m0["observables"] > m["observables"]


# --- Agregación ---


def test_caso_aplica_la_regla_y_el_umbral():
    teo = rz.razon_teorica(25, 1, 40.0)
    c = rz.caso([teo + 0.01, teo + 0.012, teo + 0.008], [1.0, 1.0, 1.0], 25, 1, 40.0)
    assert c["criterio"]  # 40 ≥ 1,5·25 = 37,5
    assert c["desviacion"] == pytest.approx(0.01)
    assert c["valor"] == pytest.approx(0.01 + 2 * 0.002 / math.sqrt(3))
    assert c["cumple"]
    malo = rz.caso([teo - 0.03, teo - 0.031], [1.0, 1.0], 25, 1, 40.0)
    assert malo["valor"] > rz.LIMITE and malo["cumple"] is False  # el signo no importa
    poco = rz.caso([teo, teo], [1.0, 0.98], 25, 1, 40.0, validos=[0.9, 1.0])
    assert poco["cumple"] is False  # válidos observables < 99 %
    assert poco["validos_obs_min"] == 0.98 and poco["validos_min"] == 0.9
    assert rz.caso([teo, teo], [1.0, 1.0], 25, 1, 40.0, validos=[0.9, 0.9])[
        "cumple"
    ]  # cuenta sobre observables
    fuera = rz.caso([0.5, 0.5], [1.0, 1.0], 25, 1, 37.0)
    assert not fuera["criterio"] and fuera["cumple"] is None


def test_rapida(rapida):
    res = rapida
    r = res["resumen"]
    cfg = rz.RAPIDA
    principales = [v for v in r.values() if v["modo"] == "t" and not v["ruido"]]
    assert len(principales) == len(cfg["subsets"]) * len(cfg["orders"])
    assert {k for k in r if not k.startswith("trans-sin")} == {
        "trans-ruido-s25-o1",
        "trans-ruido-s25-o2",
        "long-sin-s25-o1",
        "long-sin-s25-o2",
    }
    for v in r.values():
        assert [c["lam"] for c in v["casos"]] == list(cfg["lambdas"])
        for c in v["casos"]:
            assert c["criterio"] == (c["lam"] >= 1.5 * v["subset"])
    assert res["c8"]["cumple"]
    assert res["c8"]["max_valor"] <= 0.015
    assert len(res["filas"]) == cfg["patrones"] * len(cfg["lambdas"]) * (
        len(cfg["subsets"]) * len(cfg["orders"]) + 2 * len(cfg["orders"])
    )
    txt = rz.tabla(res)
    assert "C-8" in txt and "L = 15" in txt


def test_rapida_determinista_y_sin_nan(rapida):
    otra = rz.campana(rz.RAPIDA, procesos=2)
    a = json.dumps(rapida["resumen"], sort_keys=True)
    assert a == json.dumps(otra["resumen"], sort_keys=True)
    assert "NaN" not in json.dumps(rapida)


def test_linea_base_conserva_las_demas(tmp_path, rapida):
    path = tmp_path / "lb.json"
    path.write_text(json.dumps({"E-1": {"x": 1}, "E-5": {"y": 2}}), encoding="utf-8")
    datos = rz.guardar_linea_base(path, rapida)
    assert datos["E-1"] == {"x": 1} and datos["E-5"] == {"y": 2}
    e6 = json.loads(path.read_text(encoding="utf-8"))["E-6"]
    assert e6["lambdas"] == list(rz.RAPIDA["lambdas"])
    assert set(e6["razon"]) == {
        "trans-sin-s15-o1",
        "trans-sin-s15-o2",
        "trans-sin-s25-o1",
        "trans-sin-s25-o2",
    }
    assert e6["cumple"] is True
