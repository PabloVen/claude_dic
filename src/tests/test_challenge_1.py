"""Campaña E-7 (T-22): las piezas de ``validacion/challenge_1.py`` y, con los datos, una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.dic2d import correlate
from richelieu_dic.synthetic import Camera, Translation, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

c1 = pytest.importorskip("validacion.challenge_1", reason="sin la carpeta validacion/ del repositorio")
datos = c1.datos

con_datos = [
    pytest.mark.data,
    pytest.mark.skipif(
        not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)"
    ),
]


# --- Incertidumbres ---


def test_n_independientes():
    assert c1.n_independientes(1000, 25, 8) == pytest.approx(1000 * (8 / 25) ** 2)
    assert c1.n_independientes(1000, 25, 5) == pytest.approx(40.0)
    assert c1.n_independientes(100, 25, 30) == 100  # sin solape: cada POI es independiente


def test_sesgo_imagen_media_e_incertidumbre():
    rng = np.random.default_rng(1)
    e = -0.004 + 0.01 * rng.standard_normal(4000)
    s = c1.sesgo_imagen(e, 25, 8)
    n_ind = 4000 * (8 / 25) ** 2
    assert s["b"] == pytest.approx(np.mean(e))
    assert s["b"] < 0  # conserva el signo
    assert s["u"] == pytest.approx(np.std(e) / math.sqrt(n_ind))
    assert s["valor"] == pytest.approx(abs(s["b"]) + 2 * s["u"])
    con = c1.sesgo_imagen(e, 25, 8, u_verdad=0.00084)
    assert con["u"] == pytest.approx(math.sqrt(s["u"] ** 2 + 0.00084**2))


def test_ruido_una_imagen():
    r = c1.ruido_una(0.003, 51.0)
    assert r["u"] == pytest.approx(0.003 / math.sqrt(100.0))
    assert r["valor"] == pytest.approx(0.003 + 2 * r["u"])


# --- Adaptador y métricas sobre un par sintético ---


def test_adaptador_de_verdades():
    X, Y = np.array([10.0, 300.0]), np.array([20.0, 100.0])
    for v in (datos.Traslacion(0.3, -0.2), datos.Rotacion(-0.1, (256.0, 256.0)), datos.Escalon(0.5, 50.0)):
        a, b = c1.Verdad2Def(v).displacement(X, Y)
        ea, eb = v.desplazamiento(X, Y)
        assert np.array_equal(a, ea) and np.array_equal(b, eb)


@pytest.fixture(scope="module")
def par():
    shape, cam = (128, 128), Camera()
    pat = generate_speckle(shape, 4.0, margin=8.0, rng=np.random.default_rng(3))
    ref = cam.digitize(render_irradiance(pat, None, shape, cam), rng=np.random.default_rng(4))
    cur = cam.digitize(
        render_irradiance(pat, Translation(0.3, -0.6), shape, cam), rng=np.random.default_rng(5)
    )
    return ref, cur, correlate(ref, cur)


def test_medir_par_trasladado(par):
    ref, _, r = par
    m = c1.medir(r, datos.Traslacion(0.3, -0.6), ref.shape)
    assert m["validos"] >= 0.99
    assert abs(m["sesgo_u"]["b"]) < 0.01 and abs(m["sesgo_v"]["b"]) < 0.01
    assert 0 < m["sigma_u"] < 0.02 and 0 < m["sigma_v"] < 0.02
    assert m["rmse"] < 0.03
    assert m["n_ind"] == pytest.approx(m["n_obs"] * m["validos"] * (8 / 25) ** 2)


def test_medir_detecta_el_signo_de_la_verdad(par):
    ref, _, r = par
    m = c1.medir(r, datos.Traslacion(0.3, 0.6), ref.shape)
    assert m["sesgo_v"]["b"] == pytest.approx(-1.2, abs=0.02)


def test_medir_con_roi_y_sin_verdad(par):
    ref, cur, _ = par
    roi = np.zeros(ref.shape, dtype=bool)
    roi[:, 40:] = True
    r = correlate(ref, cur, roi)
    m = c1.medir(r, datos.Traslacion(0.3, -0.6), ref.shape, roi)
    assert m["n_poi"] == int((r.x >= 40).sum())  # solo los POI con el centro en la ROI
    assert m["validos"] >= 0.99
    s = c1.medir(r, datos.SinVerdad("prueba"), ref.shape, roi)
    assert "sesgo_u" not in s and s["validos"] == s["validos_todos"]


# --- Cortes de las muestras 14 y 15 ---


def _campo(muestra, c, d, paso):
    """Campo (filas = coordenada promediada, columnas = la que varía) con ``verdad + c`` y ±d alternado en las
    filas que promedia el corte; las filas fuera de toda región llevan +100 (no deben contar)."""
    k = c1.CORTES[muestra]
    a0, a1 = k["promedio"]
    v0, v1 = k["rmse_var"]
    p0, p1 = k["rmse_prom"]
    t = np.arange(20.0, v1 + 30.0, paso)  # coordenada en la que varía el desplazamiento
    s = np.arange(20.0, max(a1, p1) + 30.0, paso)  # coordenada promediada

    def verdad(x):
        return 0.1 * np.sin(np.asarray(x) / 50.0)

    campo = np.tile(verdad(t) + c, (s.size, 1))
    sel = (s >= a0) & (s <= a1)
    if paso == 5:
        sel &= (s - a0) % 10 == 0
    filas = np.flatnonzero(sel)
    campo[filas[0::2]] += d
    campo[filas[1::2]] -= d
    campo[(s < min(a0, p0)) | (s > max(a1, p1))] += 100.0
    reg = np.ix_((s >= p0) & (s <= p1), (t >= v0) & (t <= v1))
    return t, s, campo, verdad, filas.size, reg


def _corte(muestra, t, s, campo, verdad, paso):
    if c1.CORTES[muestra]["eje"] == "x":
        return c1.corte(campo, t, s, verdad, muestra, paso)
    return c1.corte(campo.T, s, t, verdad, muestra, paso)  # la 15: v(y), filas = y


@pytest.mark.parametrize("muestra", ["Sample14", "Sample15"])
@pytest.mark.parametrize("paso", [5, 8])
def test_corte(muestra, paso):
    c, d = -0.002, 0.01
    t, s, campo, verdad, n, reg = _campo(muestra, c, d, paso)
    k = _corte(muestra, t, s, campo, verdad, paso)
    if paso == 5:
        assert n == {"Sample14": 50, "Sample15": 189}[muestra]
    assert k["n_promedio"] == n
    vals = np.r_[np.full(n - n // 2, c + d), np.full(n // 2, c - d)]
    assert k["sesgo_max"] == pytest.approx(abs(np.mean(vals)), abs=1e-12)
    assert k["ruido"] == pytest.approx(np.std(vals, ddof=c1.CORTES[muestra]["ddof"]))
    err = campo[reg] - verdad(t[reg[1].ravel()])
    assert k["rmse"] == pytest.approx(math.sqrt(np.mean(err**2)))


def test_corte_std_con_n_en_la_15_y_con_n_menos_1_en_la_14():
    assert c1.CORTES["Sample14"]["ddof"] == 1 and c1.CORTES["Sample15"]["ddof"] == 0


def test_region_de_los_cortes_es_la_del_articulo():
    """Artículo de 2018: RMSE de (50, 50) a (545, 1995), 39 000 puntos, y a (940, 1925), 67 304 (D-059)."""
    for sid, var, prom, n in (
        ("Sample14", (50, 1995), (50, 545), 39000),
        ("Sample15", (50, 940), (50, 1925), 67304),
    ):
        c = c1.CORTES[sid]
        assert (c["rmse_var"], c["rmse_prom"]) == (var, prom)
        assert len(range(var[0], var[1] + 1, 5)) * len(range(prom[0], prom[1] + 1, 5)) == n
    assert c1.CORTES["Sample14"]["promedio"] == (50, 540)  # 11:2:110, 50 filas
    assert c1.CORTES["Sample15"]["promedio"] == (50, 1930)  # 11:2:387, 189 columnas


def test_corte_rmse_divide_entre_todos_los_puntos():
    t, s, campo, verdad, _, reg = _campo("Sample14", 0.002, 0.0, 5)
    total = campo[reg].size
    campo[np.flatnonzero((s >= 55) & (s <= 550))[1], 30] = np.nan
    k = c1.corte(campo, t, s, verdad, "Sample14", 5)
    assert k["faltan"] == pytest.approx(1 / total)
    assert k["rmse"] == pytest.approx(0.002 * math.sqrt((total - 1) / total))


# --- Criterio de C-7 ---


def _fila(sid, k, b=0.002, s=0.005, validos=1.0, config="referencia"):
    t = {"b": b, "u": 0.0002, "valor": abs(b) + 0.0004}
    return {
        "conjunto": sid,
        "k": k,
        "config": config,
        "imagen": f"{sid}-{k}",
        "validos": validos,
        "n_ind": 400.0,
        "sesgo_u": t,
        "sesgo_v": t,
        "sigma_u": s,
        "sigma_v": s,
        "rmse": s,
        "tiempo_s": 0.1,
    }


def _filas(cambios=None):
    f = [_fila(sid, k) for sid in c1.LISTA for k in range(4)]
    for (sid, k), kw in (cambios or {}).items():
        i = next(i for i, x in enumerate(f) if x["conjunto"] == sid and x["k"] == k)
        f[i] = _fila(sid, k, **kw)
    return f


def test_c7_cumple_y_umbrales():
    assert c1.c7(_filas())["cumple"] is True
    assert c1.c7(_filas({("Sample3", 2): {"b": 0.0096}}))["cumple"] is False  # 0,0096 + 2·0,00025 > 0,01
    assert c1.c7(_filas({("Sample3", 2): {"b": -0.0094}}))["cumple"] is True
    assert c1.c7(_filas({("Sample6", 1): {"validos": 0.989}}))["cumple"] is False
    assert c1.c7(_filas({("Sample6", 1): {"s": 0.04}}))["cumple"] is False  # σ̂ + 2u > 0,02


def test_c7_muestra16_usa_solo_el_primer_paso():
    f = _filas({("Sample16", 3): {"s": 0.1}})  # distorsión en el último paso: no cuenta para R-U1
    r = c1.c7(f)
    assert r["Sample16"]["cumple"] is True and "primer paso" in r["Sample16"]["ruido_metodo"]
    assert c1.c7(_filas({("Sample16", 0): {"s": 0.03}}))["cumple"] is False


def test_c7_sesgo_con_la_sigma_de_ruido_del_conjunto():
    # σ espacial grande en un paso (distorsión): no infla u(b) del criterio, que usa la σ de ruido (D-056).
    f = _filas({("Sample16", 3): {"s": 0.05, "b": 0.008}})
    r = c1.c7(f)["Sample16"]
    u = math.sqrt(0.005**2 / 400.0 + 0.00084**2)
    assert r["sesgo_valor"] == pytest.approx(0.008 + 2 * u)
    assert r["cumple"] is True
    s = c1.sesgo_criterio(-0.004, 0.01, 100.0, 0.001)
    assert s["u"] == pytest.approx(math.sqrt(1e-6 + 1e-6)) and s["valor"] == pytest.approx(0.004 + 2 * s["u"])


def test_c7_falta_un_conjunto():
    f = [x for x in _filas() if x["conjunto"] != "Sample6"]
    assert c1.c7(f)["cumple"] is False


def test_limpio_json_estricto():
    x = c1.limpio({"a": np.float64("nan"), "b": [1.0, np.inf], "c": np.int64(3), "d": np.bool_(True)})
    assert x == {"a": None, "b": [1.0, None], "c": 3, "d": True}
    json.dumps(x, allow_nan=False)


# --- Con los datos del DIC Challenge ---


@pytest.fixture(scope="module")
def rapida():
    if not datos.hay_datos():
        pytest.skip("sin datos del DIC Challenge")
    return c1.campana(c1.RAPIDA, procesos=1)


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_roi_de_la_muestra16_son_las_columnas_que_se_mueven():
    c = {c.id: c for c in datos.catalogo_challenge_1(con_verdad_tabular=False)}["Sample16"]
    ref = c.cargar_referencia().astype(np.float64)
    medio = c.cargar(c.imagenes[4].nombre).astype(np.float64)  # 0,5 px
    se_mueven = np.flatnonzero((ref - medio).std(axis=0) > 5.0)
    assert se_mueven.tolist() == list(range(*c.roi_columnas))
    roi = c.roi(ref.shape)
    assert roi.sum() == ref.shape[0] * (c.roi_columnas[1] - c.roi_columnas[0])


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_rapida_cumple_c7_y_tiene_cortes(rapida):
    assert rapida["c7"]["cumple"] is True
    for sid in c1.LISTA:
        assert rapida["c7"][sid]["validos_min"] >= 0.99
    k = rapida["resumen"]["Sample14|referencia"]["cortes"]["Sample14 L5 Amp0.1.tif"]
    assert 0.005 < k["ruido"] < 0.05 and k["sesgo_max"] < 0.05
    json.dumps(c1.limpio(rapida), allow_nan=False)


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_rapida_determinista(rapida):
    otra = c1.campana(c1.RAPIDA, procesos=2)
    sin_t = [{k: v for k, v in f.items() if k != "tiempo_s"} for f in rapida["filas"]]
    sin_t2 = [{k: v for k, v in f.items() if k != "tiempo_s"} for f in otra["filas"]]
    assert json.dumps(c1.limpio(sin_t), sort_keys=True) == json.dumps(c1.limpio(sin_t2), sort_keys=True)
    assert rapida["c7"] == otra["c7"]


@pytest.mark.data
@pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)")
def test_linea_base_conserva_las_demas(tmp_path, rapida):
    path = tmp_path / "lb.json"
    path.write_text(json.dumps({"E-1": {"x": 1}, "E-6": {"y": 2}}), encoding="utf-8")
    d = c1.guardar_linea_base(path, rapida)
    assert d["E-1"] == {"x": 1} and d["E-6"] == {"y": 2}
    e7 = json.loads(path.read_text(encoding="utf-8"))["E-7"]
    assert e7["cumple"] is True
    assert set(e7["c7"]) == set(c1.LISTA)
