"""Campañas E-1 y E-2 (T-19): las piezas de ``validacion/ruido_sesgo.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.synthetic import Camera, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

rs = pytest.importorskip("validacion.ruido_sesgo", reason="sin la carpeta validacion/ del repositorio")


# --- Estadística de D-035 ---


def test_ruido_media_cuadratica_y_u():
    s = np.array([0.003, 0.004, 0.005, 0.006])
    r = rs.ruido(s)
    assert r["sigma"] == pytest.approx(math.sqrt(np.mean(s**2)))
    assert r["u"] == pytest.approx(np.std(s, ddof=1) / 2.0)  # √N con N = 4
    assert r["valor"] == pytest.approx(r["sigma"] + 2 * r["u"]) and r["n"] == 4
    # la media cuadrática no es la aritmética
    assert r["sigma"] > np.mean(s) + 1e-5


def test_sesgo_media_y_u():
    b = np.array([0.001, -0.002, 0.0005, 0.0015, -0.0005])
    r = rs.sesgo(b)
    assert r["b"] == pytest.approx(np.mean(b))
    assert r["u"] == pytest.approx(np.std(b, ddof=1) / math.sqrt(5))
    assert r["valor"] == pytest.approx(abs(np.mean(b)) + 2 * r["u"])
    assert rs.sesgo([-0.003, -0.003])["valor"] == pytest.approx(0.003)  # |b̂|: el signo no cuenta


def test_criterios_en_la_frontera():
    assert rs.cumple_ruido({"valor": 0.02}) and not rs.cumple_ruido({"valor": 0.02 + 1e-12})
    assert rs.cumple_sesgo({"valor": 0.01}) and not rs.cumple_sesgo({"valor": 0.0100001})
    assert rs.cumple_ruido({"valor": 0.0099}, rs.OBJETIVO_RUIDO)
    assert not rs.cumple_sesgo({"valor": 0.006}, rs.OBJETIVO_SESGO)


def test_una_realizacion_no_tiene_u():
    assert math.isnan(rs.ruido([0.004])["u"]) and math.isnan(rs.sesgo([0.001])["u"])


# --- Realizaciones ---


@pytest.fixture(scope="module")
def irr128():
    pat = generate_speckle((128, 128), 4.0, rng=5)
    return render_irradiance(pat, None, (128, 128), Camera())


def test_par_estatico(irr128):
    f = rs.par_estatico(irr128, Camera(), (1, 2, 3))
    assert 0.001 < f["sigma_u"] < 0.02 and 0.001 < f["sigma_v"] < 0.02
    assert abs(f["media_u"]) <= 0.01 and abs(f["media_v"]) <= 0.01
    assert f["validos"] == 1.0 and f["poi"] == 121
    assert 0.7 < f["formal_u"] < 1.5 and 0.7 < f["formal_v"] < 1.5
    # semillas distintas → otro ruido; las mismas → el mismo resultado
    assert rs.par_estatico(irr128, Camera(), (1, 2, 3)) == f
    assert rs.par_estatico(irr128, Camera(), (1, 2, 4))["sigma_u"] != f["sigma_u"]


def test_par_estatico_con_mas_ruido(irr128):
    a = rs.par_estatico(irr128, Camera(full_well=rs.POZOS[0.5]), (7,))
    b = rs.par_estatico(irr128, Camera(full_well=rs.POZOS[2.0]), (7,))
    assert b["sigma_u"] > 2 * a["sigma_u"]  # ruido ×2 frente a ×0,5


def _tarea_t(configs, ejes=("x",), s=(0.0, 0.5, 1.0)):
    return {"size": 128, "diametro": 4.0, "semilla": [9, 9], "s": list(s), "ejes": ejes, "configs": configs}


def test_traslacion_sin_ruido():
    r = rs.tarea_traslacion(_tarea_t([[3, 1, 25, False]], ejes=("x", "y")))
    for eje in ("x", "y"):
        o = r["g3-o1-s25-sin"][eje]
        assert abs(o["b_mov"][0]) <= 1e-6 and abs(o["b_mov"][2]) <= 1e-6  # s = 0 y s = 1
        assert abs(o["b_mov"][1]) <= 1e-3 and all(abs(c) <= 1e-4 for c in o["b_cruz"])
        assert o["validos"] == [1.0, 1.0, 1.0]


def test_traslacion_signo_de_s():
    r = rs.tarea_traslacion(_tarea_t([[3, 1, 25, False]], s=(0.3,)))
    assert abs(r["g3-o1-s25-sin"]["x"]["b_mov"][0]) <= 1e-3  # u − s; con u + s saldría 0,6


def test_curva_sesgo_agrega():
    pp = [
        {
            "k": {
                "x": {
                    "b_mov": [0.001, 0.002],
                    "b_cruz": [0.0, 0.0],
                    "sigma": [0.003, 0.004],
                    "validos": [1, 1],
                }
            }
        },
        {
            "k": {
                "x": {
                    "b_mov": [0.003, -0.002],
                    "b_cruz": [0.0, 0.001],
                    "sigma": [0.005, 0.004],
                    "validos": [1, 0.9],
                }
            }
        },
    ]
    c = rs.curva_sesgo(pp, "k", "x")
    assert c["mov"][0]["b"] == pytest.approx(0.002) and c["mov"][1]["b"] == pytest.approx(0.0)
    assert c["sigma"][0] == pytest.approx(math.sqrt((0.003**2 + 0.005**2) / 2))
    assert c["validos_min"] == 0.9
    assert c["max_valor"] == pytest.approx(max(m["valor"] for m in c["mov"] + c["cruz"]))


def test_eleccion():
    def fila(g, sb, ruido, cumple, d=4.0):
        return {"degree": g, "order": 1, "subset": sb, "ruido": ruido, "cumple": cumple, "diametro": d}

    filas = [
        fila(3, 25, True, True),
        fila(3, 25, False, True, 3.0),
        fila(5, 25, True, True),
        fila(3, 21, True, True),
    ]
    assert rs.eleccion(filas, (3.0, 4.0)) == {
        "degree": 3,
        "subset_25_cumple": True,
        "subsets_que_cumplen": [21, 25],
    }
    filas[1]["cumple"] = False  # la cúbica falla sin ruido con 3 px → la quíntica
    filas.append(fila(5, 25, False, True, 3.0))
    assert rs.eleccion(filas, (3.0, 4.0))["degree"] == 5


# --- Campaña y línea base ---


@pytest.fixture(scope="module")
def rapida():
    return rs.campana(rs.RAPIDA, procesos=1)


def test_campana_rapida(rapida):
    res = json.loads(json.dumps(rapida))
    assert set(res) >= {"parametros", "e1", "e2", "matriz", "c4", "entorno", "tiempos_s"}
    v = res["e1"]["resumen"]["variantes"]
    assert set(v) == {"referencia", "ruido x0.5", "ruido x2", "mota 3 px", "subset 21"}
    assert v["referencia"]["u"]["n"] == 3 and v["ruido x2"]["u"]["sigma"] > v["ruido x0.5"]["u"]["sigma"]
    e2 = res["e2"]
    assert e2["s"] == [0.0, 0.25, 0.5, 0.75, 1.0] and set(e2["curvas"]) == {
        "g3-o1-s25-ruido",
        "g3-o1-s25-sin",
    }
    assert len(res["matriz"]["filas"]) == 6
    assert res["c4"]["cumple"] is True and res["c4"]["aviso_a7"] is False
    assert res["matriz"]["eleccion"]["degree"] == 3


def test_campana_independiente_de_los_procesos(rapida):
    otra = rs.campana(rs.RAPIDA, procesos=2)
    for k in ("e1", "e2", "matriz", "c4"):
        assert json.dumps(otra[k]) == json.dumps(rapida[k])


def test_tabla(rapida):
    t = rs.tabla(rapida)
    assert "| referencia |" in t and "| 0.50 |" in t and "Elección" in t and "C-4" in t


def test_linea_base_conserva_otras_claves(tmp_path, rapida):
    p = tmp_path / "linea_base.json"
    p.write_text(json.dumps({"E-3": {"x": 1}, "E-1": {"viejo": True}}), encoding="utf-8")
    nuevas = rs.linea_base(rapida)
    assert set(nuevas) == {"E-1", "E-2"}
    datos = rs.escribir_linea_base(p, nuevas)
    leido = json.loads(p.read_text(encoding="utf-8"))
    assert leido == json.loads(json.dumps(datos))
    assert leido["E-3"] == {"x": 1} and "viejo" not in leido["E-1"]
    assert leido["E-1"]["sigma_u"]["sigma"] == pytest.approx(
        rapida["e1"]["resumen"]["variantes"]["referencia"]["u"]["sigma"]
    )
    assert leido["E-2"]["semilla"] == rs.SEMILLA and leido["E-2"]["commit"] == rapida["entorno"]["commit"]
    assert not p.with_suffix(".tmp").exists()
    # sin fichero previo, lo crea
    q = tmp_path / "nuevo.json"
    rs.escribir_linea_base(q, nuevas)
    assert set(json.loads(q.read_text(encoding="utf-8"))) == {"E-1", "E-2"}
