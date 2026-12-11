"""Campañas E-3, E-4 y E-5 (T-20): las piezas de ``validacion/deformacion.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.dic2d import correlate
from richelieu_dic.synthetic import Affine, Camera, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

df = pytest.importorskip("validacion.deformacion", reason="sin la carpeta validacion/ del repositorio")
rs = pytest.importorskip("validacion.ruido_sesgo", reason="sin la carpeta validacion/ del repositorio")


@pytest.fixture(scope="module")
def rapida():
    return df.campana(df.RAPIDA, procesos=1)


# --- Piezas ---


def test_componentes_tensorial_e_ingenieril():
    H = np.array([[[0.001, 0.0004], [0.0002, -0.0003]], [[0.0, -0.001], [0.001, 0.0]]])
    c = df.componentes(H)
    np.testing.assert_allclose(c["exx"], [0.001, 0.0])
    np.testing.assert_allclose(c["eyy"], [-0.0003, 0.0])
    np.testing.assert_allclose(c["exy"], [0.0003, 0.0])  # rotación pura: sin cizallamiento
    np.testing.assert_allclose(c["gamma"], 2.0 * c["exy"])


def test_formula_etapa0():
    # n = 7, s = 8: √(49·48/12) = 14 → σ_u/112
    assert df.formula_etapa0(0.005, 8, 7) == pytest.approx(0.005 / 112.0)
    assert df.formula_etapa0(0.01, 8, 7) * 1e6 == pytest.approx(89.3, abs=0.1)  # los ≈ 90 µε de la Etapa 0


def test_mayor_convergente():
    es = [0.05, 0.1, 0.15, 0.2]
    assert df.mayor_convergente(es, [1.0, 0.995, 0.95, 1.0]) == 0.1  # se corta en el primero que no llega
    assert df.mayor_convergente(es, [0.98, 1.0, 1.0, 1.0]) is None
    assert df.mayor_convergente(es, [1.0] * 4) == 0.2


def test_sesgo_teorico_orden1():
    tu, tv = df.sesgo_teorico_orden1(1e-3, 25)
    assert tu == pytest.approx(0.5e-3 * 0.5 * 52.0)  # ½·k·(1 − 0,5)·(625 − 1)/12
    assert tv == pytest.approx(0.5e-3 * -0.3 * 52.0)


def test_resumen_e3_criterio_en_cizallamiento_tensorial():
    # εxy = 150 µε cumple los 200 de R-E1; γ = 300 µε no cumpliría: el criterio es el tensorial (D-054)
    est = {"sigma_exx": 120.0, "sigma_eyy": 110.0, "sigma_exy": 150.0, "sigma_gamma": 300.0}
    fina = {"sigma_exx": 400.0, "sigma_eyy": 410.0, "sigma_exy": 290.0, "sigma_gamma": 580.0}
    comun = {"sigma_u": 0.005, "sigma_v": 0.005, "validos": 1.0, "puntos": 10}
    por_par = [{"estandar": {**est, **comun, "vsg": 73}, "fina": {**fina, **comun, "vsg": 37}}] * 3
    r = df.resumen_e3(por_par)
    assert r["estandar"]["cumple"] and r["fina"]["cumple"]
    assert r["estandar"]["valor_ue"] == pytest.approx(150.0)
    assert r["fina"]["valor_ue"] == pytest.approx(410.0)
    assert r["estandar"]["componentes"]["gamma"]["valor"] == pytest.approx(300.0)
    assert not r["estandar"]["cumple_objetivo"]
    peor = [
        {"estandar": {**est, **comun, "sigma_exx": 201.0, "vsg": 73}, "fina": {**fina, **comun, "vsg": 37}}
    ] * 3
    assert not df.resumen_e3(peor)["estandar"]["cumple"]


def test_caso_regla_d035():
    base = {"b_u": 0.001, "b_v": -0.001, "s_H": [100.0] * 4, "vsg": 73}
    assert df._caso([{**base, "b_H": [90.0, 0.0, 0.0, 0.0]}] * 3)["cumple"]
    assert not df._caso([{**base, "b_H": [0.0, -110.0, 0.0, 0.0]}] * 3)["cumple"]
    assert not df._caso([{**base, "b_H": [0.0] * 4, "b_u": 0.011}] * 3)["cumple"]


# --- Tareas ---


def test_e3_usa_los_pares_de_e1():
    sem = [rs.SEMILLA, 1, 40, 0]
    r = df.tarea_e3({"size": 128, "semilla": sem})
    irr = render_irradiance(rs._patron(128, 4.0, tuple(sem)), None, (128, 128), Camera())
    e1 = rs.par_estatico(irr, Camera(), (*sem, 10))
    assert r["estandar"]["sigma_u"] == e1["sigma_u"]  # bit a bit: mismas imágenes y misma correlación
    assert r["estandar"]["sigma_v"] == e1["sigma_v"]
    assert r["estandar"]["vsg"] == 73 and r["fina"]["vsg"] == 37
    for n in ("estandar", "fina"):
        assert r[n]["sigma_exy"] == pytest.approx(0.5 * r[n]["sigma_gamma"], rel=1e-12)
        assert r[n]["puntos"] > 0


def test_afin_sin_ruido_sesgo_de_H_pequeno():
    cam, n = Camera(), 128
    pat = generate_speckle((n, n), 4.0, rng=np.random.default_rng(7))
    d = Affine.from_strain(
        exx=0.01, eyy=-0.0033, rotation=math.radians(2.0), center=((n - 1) / 2, (n - 1) / 2)
    )
    ref = cam.digitize(render_irradiance(pat, None, (n, n), cam), noise=False)
    cur = cam.digitize(render_irradiance(pat, d, (n, n), cam), noise=False)
    r = correlate(ref, cur)
    g, dH = df._errores_H(r, d)
    assert g.valid.sum() >= 16
    assert np.max(np.abs(dH.reshape(-1, 4).mean(axis=0))) * 1e6 <= 50.0


def test_e5_orden2_recupera_segundas_derivadas_y_orden1_sigue_la_teoria():
    k = 1e-3
    filas = df.tarea_e5({"size": 128, "semilla": [rs.SEMILLA, 5, 40, 0], "k": [k], "orders": [1, 2]})
    sin = {f["order"]: f for f in filas if not f["ruido"]}
    rel = np.array(sin[2]["d2"]) / (k * np.array(df.D2))
    np.testing.assert_allclose(rel, 1.0, atol=0.05)
    tu, _ = df.sesgo_teorico_orden1(k, 25)
    assert sin[1]["b_u"] == pytest.approx(tu, rel=0.2)
    assert abs(sin[2]["b_u"]) < 0.1 * abs(sin[1]["b_u"])  # el orden 2 quita el sesgo
    assert sin[2]["vsg"] == 73
    assert len(sin[1]["poi_u"]) == len(sin[2]["poi_u"])


def test_convergencia_estiramiento_pequeno():
    filas = df.tarea_conv(
        {
            "size": 128,
            "semilla": [rs.SEMILLA, 6, 40, 0],
            "familia": "aniso",
            "e": [0.02],
            "indices": [0],
            "orders": [1],
        }
    )
    assert filas[0]["observables"] > 0
    assert filas[0]["validos"] == filas[0]["observables"]


# --- Campaña ---


def test_campana_rapida(rapida):
    r = rapida
    assert set(r["c5"]) == {"ruido_estandar", "ruido_fina", "sesgo_e4", "e5_orden2", "vsg", "cumple"}
    assert r["c5"]["vsg"] == [73, 37]
    cfg = df.RAPIDA
    assert len(r["e3"]["por_par"]) == cfg["e3"]["pares"]
    assert len(r["e4"]["resumen"]["casos"]) == len(cfg["e4"]["exx"]) * len(cfg["e4"]["grados"]) * 2
    assert all(c["vsg"] == 73 for c in r["e4"]["resumen"]["casos"] + r["e5"]["resumen"]["casos"])
    assert r["e3"]["resumen"]["estandar"]["cumple"]  # incluso con 128 px y 2 pares
    texto = json.dumps(r, ensure_ascii=False)
    assert "NaN" not in texto
    t = df.tabla(r)
    for clave in ("E-3", "εxy", "E-4", "E-5", "Convergencia", "C-5"):
        assert clave in t


def test_reproducible_con_1_y_2_procesos():
    cfg = df.RAPIDA["e5"]
    a = df.campana_e5(cfg, 1)
    b = df.campana_e5(cfg, 2)
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def test_linea_base_conserva_e1_y_e2(rapida, tmp_path):
    path = tmp_path / "linea_base.json"
    previas = {"E-1": {"sigma_u": 0.005}, "E-2": {"max_valor_px": 0.0007}}
    path.write_text(json.dumps(previas), encoding="utf-8")
    datos = df.guardar_linea_base(path, rapida)
    leido = json.loads(path.read_text(encoding="utf-8"))
    assert leido == datos
    assert leido["E-1"] == previas["E-1"] and leido["E-2"] == previas["E-2"]
    assert {"E-3", "E-4", "E-5"} <= set(leido)
    assert leido["E-3"]["estandar"]["vsg"] == 73 and leido["E-3"]["fina"]["vsg"] == 37
    assert leido["E-3"]["semilla"] == rs.SEMILLA
