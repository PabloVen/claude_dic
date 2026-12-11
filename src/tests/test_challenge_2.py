"""Campaña E-8 (T-23): las piezas de ``validacion/challenge_2.py`` y, con los datos, una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.dic2d import Dic2DResult

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

c2 = pytest.importorskip("validacion.challenge_2", reason="sin la carpeta validacion/ del repositorio")
datos = c2.datos
rz = c2.rz

con_datos = [
    pytest.mark.data,
    pytest.mark.skipif(
        not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)"
    ),
]


# --- ℓ₁₀% con el ajuste de orden 12 ---


def test_l10_de_la_teoria_muestreada_es_la_exacta():
    lam = np.linspace(10.0, 150.0, 500)
    for subset, exacto in ((25, rz.lambda_10(25, 1)), (21, rz.lambda_10(21, 1))):
        teo = c2.razon_teorica_corte(lam, subset, 1, "desplazamiento")
        # el ajuste de orden 12 del artículo tiene su propio sesgo (≈ −1,5 % con 500 puntos): por eso el criterio
        # compara con el mismo ajuste sobre la teoría, no con el valor exacto
        assert c2.l10(lam, teo) == pytest.approx(exacto, rel=0.02)
        assert c2.l10_exacto(subset, 1, "desplazamiento") == pytest.approx(exacto, abs=1e-6)


def test_l10_recta_exacta():
    lam = np.linspace(10.0, 150.0, 300)
    assert c2.l10(lam, lam / 100.0) == pytest.approx(90.0, abs=0.01)


def test_l10_el_primer_cruce_desde_el_mayor_periodo():
    lam = np.linspace(10.0, 150.0, 400)
    razon = 0.9 + 1e-6 * (lam - 60.0) * (lam - 100.0) * (lam - 130.0)  # cruza en 60, 100 y 130
    assert c2.l10(lam, razon) == pytest.approx(130.0, abs=0.05)


def test_l10_fuera_de_rango_y_sin_cruce():
    lam = np.linspace(10.0, 150.0, 100)
    assert math.isinf(c2.l10(lam, np.full(lam.size, 0.5)))  # atenuada ya en el mayor periodo
    assert math.isnan(c2.l10(lam, np.full(lam.size, 1.0)))  # no se atenúa en el rango
    assert math.isnan(c2.l10(lam[:12], lam[:12] / 100.0))  # menos puntos que grado + 1
    con_nan = lam / 100.0
    con_nan[::3] = np.nan
    assert c2.l10(lam, con_nan) == pytest.approx(90.0, abs=0.01)


# --- Deformación: transferencia del ajuste de plano ---


def _resultado_seno(lam: float, amplitud: float = 0.05, paso: int = 8) -> Dic2DResult:
    """``v`` con ``∂v/∂Y = A cos(2π(Y − 250)/λ)`` en una rejilla de paso ``paso`` con una fila en y = 250."""
    xs = np.arange(0.0, 20 * paso, paso)
    ys = c2.FILA + paso * np.arange(-5.0, 6.0)
    X, Y = np.meshgrid(xs, ys)
    n = X.size
    p = np.zeros((n, 6))
    p[:, 1] = (amplitud * lam / (2 * np.pi) * np.sin(2 * np.pi * (Y - c2.FILA) / lam)).ravel()
    return Dic2DResult(
        x=X.ravel(),
        y=Y.ravel(),
        p=p,
        znssd=np.zeros(n),
        iterations=np.ones(n, dtype=np.int64),
        status=np.zeros(n, dtype=np.uint8),
        sigma_formal=np.zeros((n, 6)),
        grid_shape=X.shape,
        parameters={"subset": 25, "step": paso},
        roi=None,
    )


@pytest.mark.parametrize("lam", [30.0, 73.0, 150.0, 300.0])
@pytest.mark.parametrize("ventana", [5, 7])
def test_transferencia_del_plano_igual_al_ajuste(lam, ventana):
    r = _resultado_seno(lam)
    cr = c2.corte(r, ventana)
    e = cr["eyy"][np.isfinite(cr["eyy"])]
    assert e.size == 20 - (ventana - 1)
    np.testing.assert_allclose(e, 0.05 * c2.transferencia_plano(lam, ventana, 8)[0], rtol=1e-10)
    assert np.all(cr["estado"] == 0) and np.allclose(cr["v"], 0.0)


def test_corte_sin_la_fila_central():
    r = _resultado_seno(100.0)
    r.y = r.y + 1.0
    with pytest.raises(ValueError, match="fila 250"):
        c2.corte(r, 7)


# --- Métricas a partir de un corte ---


def _corte_teorico(verdad, subset=25, step=8, deformar=1.0):
    """Corte cuya razón es la teórica evaluada en ``deformar·λ`` (1: igual a la teoría)."""
    x = np.arange(16.0, 1984.0, step)
    lam = verdad.periodo(x)
    teo = c2.razon_teorica_corte(lam * deformar, subset, 1, verdad.tipo, 7, step)
    med = verdad.amplitud * teo
    nan = np.full(x.size, np.nan)
    return {
        "x": x,
        "v": med if verdad.tipo == "desplazamiento" else nan,
        "eyy": med if verdad.tipo == "deformacion" else nan,
        "estado": np.zeros(x.size, dtype=np.uint8),
    }


P_REF = c2.CONFIGS["referencia"]


def test_medir_deformada_igual_a_la_teoria():
    verdad = datos.Estrella("desplazamiento", 0.5, 10.0, 150.0, 2000)
    m = c2.medir_deformada(_corte_teorico(verdad), verdad, P_REF)
    assert m["l10_medido"] == pytest.approx(m["l10_teo_ajuste"], rel=1e-9)
    assert m["coherente"] and abs(m["desviacion"]) < 1e-9 and m["validos_corte"] == 1.0
    assert m["l10_teo_exacto"] == pytest.approx(rz.lambda_10(25, 1), abs=1e-6)


def test_medir_deformada_detecta_una_resolucion_peor():
    verdad = datos.Estrella("desplazamiento", 0.5, 10.0, 150.0, 2000)
    m = c2.medir_deformada(_corte_teorico(verdad, deformar=1 / 1.08), verdad, P_REF)  # ℓ₁₀% un 8 % mayor
    assert m["desviacion"] == pytest.approx(0.08, abs=0.01)
    assert not m["coherente"]


def test_medir_deformacion_fuera_de_rango():
    verdad = datos.Estrella("deformacion", 0.05, 10.0, 150.0, 2000)
    m = c2.medir_deformada(_corte_teorico(verdad), verdad, P_REF)
    assert math.isinf(m["l10_medido"]) and math.isinf(m["l10_teo_ajuste"]) and m["coherente"]
    assert m["l10_teo_exacto"] > 150.0


def test_coherente():
    assert c2.coherente(98.0, 100.0) and c2.coherente(104.9, 100.0) and not c2.coherente(105.1, 100.0)
    assert c2.coherente(math.inf, math.inf)
    assert not c2.coherente(140.0, math.inf) and not c2.coherente(math.inf, 140.0)
    assert not c2.coherente(math.nan, 100.0)


# --- Ruido y MEI ---


def test_mei():
    assert c2.mei(0.01, 100.0, "desplazamiento") == pytest.approx(1.0)
    assert c2.mei(1e-4, 200.0, "deformacion") == pytest.approx(4.0)
    assert c2.mei_codigo([5.0, 1.0, 3.0, 2.0, None, math.nan]) == pytest.approx(2.0)
    assert math.isnan(c2.mei_codigo([1.0, 2.0]))


def test_ruido_corte_con_ddof_1():
    assert c2.ruido_corte([1.0, 2.0, 3.0, np.nan]) == pytest.approx(1.0)
    assert math.isnan(c2.ruido_corte([np.nan, 1.0]))


def test_limpio():
    d = c2.limpio({"a": math.inf, "b": (1, np.float64(math.nan)), "c": np.int64(3), "d": np.bool_(True)})
    assert d == {"a": None, "b": [1, None], "c": 3, "d": True}
    json.dumps(d, allow_nan=False)


# --- Verdad (sin datos: fórmulas del artículo) ---


def test_estrella_periodo_y_deformacion():
    e = datos.Estrella("deformacion", 0.05, 10.0, 150.0, 2000)
    assert e.periodo(np.array([0.0, 1999.0])) == pytest.approx([10.07, 150.0])  # 10 + 140·x/2000
    e5 = datos.Estrella("desplazamiento", 0.5, 10.0, 300.0, 4000, origen=1)
    assert e5.periodo(np.array([0.0, 3999.0])) == pytest.approx([10.0, 299.9275])  # 10 + 290·(x − 1)/4000
    y = np.array([c2.FILA - 1e-4, c2.FILA + 1e-4])
    _, v = e.desplazamiento(np.full(2, 1000.0), y)
    assert (v[1] - v[0]) / 2e-4 == pytest.approx(0.05, rel=1e-6)  # ∂v/∂Y = A en la fila central


# --- Con los datos ---


@pytest.fixture(scope="module")
def rapida():
    if not datos.hay_datos():
        pytest.skip("sin datos del DIC Challenge")
    return c2.campana(c2.RAPIDA, procesos=1)


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
@pytest.mark.parametrize("sid", ["Star1", "Star3"])
def test_verdad_confirmada_con_las_imagenes_sin_ruido(sid):
    v = c2.verdad_columnas(sid)
    assert len(v["columnas"]) >= 200
    assert v["cumple"] is True, v


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_rapida_cumple(rapida):
    assert rapida["c8"]["cumple"] is True and not rapida["c8"]["faltan"]
    casos = rapida["c8"]["casos"]
    assert abs(casos["Star1/referencia"]["desviacion"]) <= c2.TOL_COHERENCIA
    assert math.isinf(casos["Star3/referencia"]["l10_medido"])  # VSG 73: fuera del rango de 150 px
    m = rapida["mei"]["Star2/referencia"]
    assert 0.003 < m["sigma"] < 0.01  # σ del corte de la imagen de ruido, no de la deformada
    assert m["mei"] == pytest.approx(m["sigma"] * m["l10"])
    json.dumps(c2.limpio(rapida), allow_nan=False)


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_rapida_determinista(rapida):
    otra = c2.campana(c2.RAPIDA, procesos=2)
    sin_t = [{k: v for k, v in f.items() if k != "tiempo_s"} for f in rapida["filas"]]
    sin_t2 = [{k: v for k, v in f.items() if k != "tiempo_s"} for f in otra["filas"]]
    assert json.dumps(c2.limpio(sin_t), sort_keys=True) == json.dumps(c2.limpio(sin_t2), sort_keys=True)


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_linea_base_conserva_las_demas(tmp_path, rapida):
    path = tmp_path / "lb.json"
    path.write_text(json.dumps({"E-1": {"x": 1}, "E-7": {"y": 2}}), encoding="utf-8")
    d = c2.guardar_linea_base(path, rapida)
    assert d["E-1"] == {"x": 1} and d["E-7"] == {"y": 2}
    e8 = json.loads(path.read_text(encoding="utf-8"))["E-8"]
    assert e8["cumple"] is True and "Star1/referencia" in e8["c8"]
