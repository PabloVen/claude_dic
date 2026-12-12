"""T-24: lector de ``Results/`` y comparación con los códigos publicados (``validacion/comparacion_codigos.py``)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

cc = pytest.importorskip(
    "validacion.comparacion_codigos", reason="sin la carpeta validacion/ del repositorio"
)
datos = cc.datos

sin_datos = pytest.mark.skipif(
    not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)"
)


# --- Lector: un CSV por formato ---


def _csv(tmp_path, texto: str) -> dict:
    p = tmp_path / "x.csv"
    p.write_text(texto, encoding="utf-8")
    return datos.resultados_challenge_2(p)


def test_lector_bloques_con_columna_vacia(tmp_path):
    d = _csv(
        tmp_path,
        "Subset,9,13,,9,13\nPixel,Noise,Noise,,Deformed,Deformed\n1,.01,.02,,.1,.2\n2,.03,NaN,,.3,.4\n",
    )
    assert list(d["ruido"]) == list(d["deformada"]) == ["9", "13"]
    assert d["pixel"].tolist() == [1, 2]
    assert d["ruido"]["9"].tolist() == [0.01, 0.03] and d["deformada"]["13"].tolist() == [0.2, 0.4]
    assert np.isnan(d["ruido"]["13"][1])


def test_lector_alternadas_con_filas_previas(tmp_path):
    d = _csv(
        tmp_path,
        "Row 251,Note\nType,Local,(Or similar description)\n\nSubset,subset_09,subset_09,subset_19,subset_19\n"
        "Pixel,v-noise,v-disp,v-noise,v-disp\n0,.01,.1,.02,.2\n1,.03,.3,.04,.4\n",
    )
    assert list(d["ruido"]) == ["9", "19"] and d["pixel"][0] == 0
    assert d["ruido"]["19"].tolist() == [0.02, 0.04] and d["deformada"]["9"].tolist() == [0.1, 0.3]


def test_lector_alternadas_sin_rotular_y_en_porcentaje(tmp_path):
    d = _csv(tmp_path, "Subset,VSG,VSG,VSG,VSG\nPixel,33,33,43,43\n1,.1,5,.2,4\n2,.3,4.5,.4,4.2\n")
    assert list(d["ruido"]) == ["33", "43"]  # la longitud está en la fila Pixel
    np.testing.assert_allclose(d["ruido"]["33"], [0.001, 0.003])
    np.testing.assert_allclose(d["deformada"]["43"], [0.04, 0.042])


def test_lector_tipo_entre_subset_y_pixel(tmp_path):
    d = _csv(
        tmp_path,
        "Subset,9x9 [px],,,,\n,V-vNoise,V-vNoise,,v-deformed,v-deformed\nPixel,R=1px,R=2px,,R=1px,R=2px\n"
        "1,.01,.02,,.1,.2\n2,.03,.04,,.3,.4\n",
    )
    assert list(d["ruido"]) == ["1", "2"] and d["deformada"]["2"].tolist() == [0.2, 0.4]


def test_lector_longitudes_repetidas_y_sin_numero(tmp_path):
    d = _csv(tmp_path, "Subset,9,9,,9,9\nPixel,noise,noise,,def,def\n1,.1,.2,,.3,.4\n")
    assert list(d["ruido"]) == ["9#1", "9#2"]
    d = _csv(tmp_path, "Subset,a,b,,a,b\nPixel,noise,noise,,def,def\n1,.1,.2,,.3,.4\n")
    assert list(d["ruido"]) == ["#1", "#2"]


def test_lector_ceros_de_borde_y_pixel_redondeado(tmp_path):
    filas = [(3.98e3, 0, 0), (3.98e3, 0.1, 0.2), (3.98e3, 0, 0.3), (3.98e3, 0.2, 0.1), (3.98e3, 0, 0)]
    d = _csv(tmp_path, "Subset,9,9\nPixel,noise,def\n" + "".join(f"{a},{b},{c}\n" for a, b, c in filas))
    assert d["pixel"].tolist() == [3980, 3981, 3982, 3983, 3984]
    np.testing.assert_array_equal(
        d["ruido"]["9"], [np.nan, 0.1, 0.0, 0.2, np.nan]
    )  # el cero interior se queda
    np.testing.assert_array_equal(d["deformada"]["9"], [np.nan, 0.2, 0.3, 0.1, np.nan])


def test_lector_vacio_y_errores(tmp_path):
    d = _csv(tmp_path, "")
    assert d["pixel"].size == 0 and d["ruido"] == {} and d["deformada"] == {}
    with pytest.raises(ValueError, match="Pixel"):
        _csv(tmp_path, "Subset,9\n1,2\n")
    with pytest.raises(ValueError, match="deformadas"):
        _csv(tmp_path, "Subset,9,13,9\nPixel,noise,noise,def\n1,.1,.2,.3\n")


# --- Juicio ---


def test_juicio_es_un_limite_superior():
    pub = [1.0, 2.0, 3.0, 10.0, math.nan]
    assert cc.intervalo(pub) == {"min": 1.0, "mediana": 2.5, "max": 10.0, "n": 4}
    assert cc.juicio(0.5, pub)["cumple"] and cc.juicio(0.5, pub)["objetivo"]  # mejor que el mejor
    q = cc.juicio(3.0, pub)
    assert q["cumple"] and not q["objetivo"]
    assert not cc.juicio(10.1, pub)["cumple"]
    assert not cc.juicio(math.nan, pub)["cumple"] and not cc.juicio(math.nan, pub)["objetivo"]
    with pytest.raises(ValueError):
        cc.intervalo([math.nan])


def test_interpolar_subset_en_log_log():
    s = np.array([49.0, 9.0, 19.0, 29.0])
    assert cc.interpolar_subset(s, 0.2 / s, 25) == pytest.approx(0.2 / 25, rel=1e-12)
    assert math.isnan(cc.interpolar_subset(s, 0.2 / s, 60))  # sin extrapolar
    assert math.isnan(cc.interpolar_subset([9, 19], [math.nan, 1.0], 19))


def test_grupo_excluye_repetidos_y_atipicos():
    cod = ["Local.Affine.A", "Local.Affine.D", "Local.Affine.G", "Local.B", "Local.Quad.C", "Global.A"]
    assert cc.grupo("Star5", "Local.Affine", cod) == ["Local.Affine.A", "Local.Affine.D", "Local.Affine.G"]
    assert cc.grupo("Star5", "Local.Affine", cod, sin_atipicos=True) == ["Local.Affine.A", "Local.Affine.D"]
    assert cc.grupo("Star6", "Local.Affine", cod) == ["Local.Affine.A"]


def test_repetidos():
    x = {
        "pixel": np.arange(3.0),
        "ruido": {"9": np.array([1, np.nan, 2])},
        "deformada": {"9": np.arange(3.0)},
    }
    y = {**x, "deformada": {"9": np.array([0, 1, 2.1])}}
    assert cc.repetidos({"a": x, "b": y, "c": dict(x)}) == [("a", "c")]


def test_tablas_2018_completas():
    for t in cc.TABLAS_2018.values():
        assert all(len(v) == len(cc.CODIGOS_2018) == 11 for v in t.values())


def _2018(subset, ruido):
    return {"muestra": "Sample14", "subset": subset, "ruido": ruido, "sesgo_max": 0.02, "rmse": 0.014}


def test_juzgar_separa_criterio_e_informacion():
    c = {"mei_codigo": 0.6, "sigma_subset": 0.006, "l10_subset": 100.0}
    g = {"mei_codigo": 1.0, "sigma_subset": 0.012, "l10_subset": 98.0}
    pub = {
        "Star5": {"codigos": {"Local.Affine.A": c, "Local.Affine.G": g}},
        "Star6": {"codigos": {"Local.Affine.A": {"mei_codigo": 4.5}, "Local.Affine.D": {"mei_codigo": 99.0}}},
    }
    p5 = [
        {
            "conjunto": "Star5",
            "order": 1,
            "puntos": [{"longitud": s, "l10": 4.0 * s, "sigma": 0.2 / s, "mei": 0.8}],
        }
        for s in (17, 25, 33)
    ]
    p6 = {"conjunto": "Star6", "order": 1, "subset": 25, "puntos": [{"mei": 5.0}] * 3}
    j = cc.juzgar([_2018(25, 0.016), _2018(31, 0.0125)], [*p5, p6], pub)
    crit, info = j["criterio"], j["informacion"]
    assert set(crit) == {
        "Sample14/L31/ruido", "Sample14/L31/sesgo_max", "Star5/o1/mei", "Star5/o1/sigma_L25", "Star5/o1/l10_L25",
        "Star6/o1/L25/mei",
    }  # fmt: skip
    assert crit["Sample14/L31/ruido"]["cumple"] and not info["Sample14/L25/ruido"]["cumple"]
    assert "Sample14/L31/rmse" in info
    q = crit["Star5/o1/mei"]
    assert q["max"] == 0.6 and not q["cumple"]  # el atípico G no amplía el intervalo
    assert q["mediana"] == pytest.approx(0.8)  # pero cuenta en la mediana
    assert not crit["Star6/o1/L25/mei"]["cumple"]  # D, repetido, no cuenta


# --- Con los datos ---


@pytest.mark.data
@sin_datos
def test_se_leen_los_54_csv():
    ficheros = sorted((datos.carpeta_datos() / datos.C2 / "Results").rglob("*.csv"))
    assert len(ficheros) == 54
    for f in ficheros:
        d = datos.resultados_challenge_2(f)
        if f.stem.endswith("_None"):
            assert d["ruido"] == {}
            continue
        assert list(d["ruido"]) == list(d["deformada"]) and len(d["ruido"]) >= 2, f.name
        tope = 1.5 if "Displacement" in f.parent.name else 0.5
        for k, v in d["deformada"].items():
            assert np.nanmedian(np.abs(v)) < tope, (f.name, k)


@pytest.mark.data
@sin_datos
@pytest.mark.parametrize("sid", ["Sample14", "Sample15"])
def test_codigo_a_reproduce_las_tablas(sid):
    q = cc.codigo_a(sid)
    assert q["cumple"], q
    assert q["calculado"]["rmse"] == pytest.approx(q["tabla"]["rmse"], abs=0.001)  # informativo (D-059)


@pytest.mark.data
@sin_datos
def test_publicados_fig11_y_repetidos():
    pub = cc.publicados()
    assert cc.validar_fig11(pub["Star5"]["codigos"])["cumple"]
    assert pub["Star5"]["repetidos"] == [("Local.Affine.C", "Local.B")]
    assert pub["Star6"]["repetidos"] == [("Local.Affine.D", "Local.Quad.C")]


@pytest.fixture(scope="module")
def rapida():
    if not datos.hay_datos():
        pytest.skip("sin datos del DIC Challenge")
    return cc.campana(cc.RAPIDA, procesos=1)


@pytest.mark.data
@sin_datos
def test_rapida_cumple(rapida):
    assert rapida["cumple"] and rapida["validacion"]["cumple"]
    assert not rapida["juicio"]["informacion"]["Sample14/L25/ruido"]["cumple"]  # se publica al lado (D-059)
    assert rapida["juicio"]["criterio"]["Star5/o1/mei"]["n"] == 7
    assert rapida["juicio"]["criterio"]["Star6/o1/L25/mei"]["n"] == 5
    json.dumps(cc.c2.limpio(rapida), allow_nan=False)
    assert "C-7: True" in cc.tabla(rapida)


@pytest.mark.data
@sin_datos
def test_rapida_determinista(rapida):
    otra = cc.campana(cc.RAPIDA, procesos=2)
    for k in ("propio_2018", "propio_star", "juicio"):
        a, b = (json.dumps(cc.c2.limpio(r[k]), sort_keys=True) for r in (rapida, otra))
        assert a == b


@pytest.mark.data
@sin_datos
def test_linea_base_conserva_las_demas(tmp_path, rapida):
    p = tmp_path / "lb.json"
    p.write_text(json.dumps({"E-8": {"x": 1}}), encoding="utf-8")
    d = cc.guardar_linea_base(p, rapida)
    assert d["E-8"] == {"x": 1} and d["T-24"]["cumple"] is True
