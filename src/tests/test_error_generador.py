"""Campaña E-14 (T-29): las piezas de ``validacion/error_generador.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.synthetic import Affine, Camera, Translation, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

eg = pytest.importorskip("validacion.error_generador", reason="sin la carpeta validacion/ del repositorio")

N = 128
SHAPE = (N, N)


@pytest.fixture(scope="module")
def patron():
    return generate_speckle(SHAPE, 4.0, rng=3)


@pytest.fixture(scope="module")
def tras(patron):
    deformaciones = [Translation(s, 0.0) for s in (0.0, 0.25, 0.5, 0.75, 1.0)]
    return eg.curva(patron, SHAPE, Camera(supersample=3), deformaciones)


def test_imagen(patron):
    cam = Camera(supersample=3)
    d = Translation(0.3, -0.2)
    irr = render_irradiance(patron, d, SHAPE, cam)
    a = eg.imagen(patron, d, SHAPE, cam)
    assert a.dtype == np.float64 and np.array_equal(a, irr * cam.max_dn)
    q = eg.imagen(patron, d, SHAPE, cam, cuantizar=True)
    assert q.dtype == np.uint16 and np.array_equal(q, cam.digitize(irr, noise=False))
    assert 0 < np.max(np.abs(q - a)) <= 0.5 + 1e-9  # redondeo, sin ruido


def test_traslaciones_y_afines():
    t = eg.traslaciones(0.25)
    assert [(d.ux, d.uy) for d in t] == [(s, 0.0) for s in (0, 0.25, 0.5, 0.75, 1)] + [
        (0.0, s) for s in (0, 0.25, 0.5, 0.75, 1)
    ]
    assert len(eg.traslaciones()) == 42
    a = eg.afines((256, 256))
    assert len(a) == 2 and all(isinstance(x, Affine) for x in a)
    H = np.asarray(a[1].F) - np.eye(2)
    th = math.radians(10.0)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    assert np.allclose(np.asarray(a[1].F), R @ np.diag([1.05, 1 - 0.33 * 0.05]), atol=1e-12)
    assert np.allclose(a[1].displacement(127.5, 127.5), 0.0, atol=1e-12)  # centro en el centro de la imagen
    assert H.shape == (2, 2)


def test_curva_traslacion(tras):
    assert tras["sesgo"].shape == (5, 2) and tras["dH_p"].shape == (5, 4) and tras["dH_pf"].shape == (5, 4)
    assert tras["eu"].shape[0] == 5 and tras["eH_p"].shape[2] == 4
    assert np.all(tras["validos"] == 1.0)
    b = tras["sesgo"][:, 0]
    assert abs(b[0]) <= 1e-6 and abs(b[-1]) <= 1e-6  # s = 0 y s = 1: sin interpolación
    assert abs(b[1] + b[3]) <= 5e-5  # antisimetría s ↔ 1 − s
    assert abs(b[2]) <= 5e-5
    assert 1e-4 <= abs(b[1]) <= 1e-3  # sesgo de interpolación de la cúbica, signo opuesto en 0,25 y 0,75
    assert np.all(np.abs(tras["sesgo"][:, 1]) <= 1e-5)
    assert np.all(np.abs(tras["dH_p"]) <= 2e-5) and np.all(np.abs(tras["dH_pf"]) <= 2e-5)


def test_curva_afin(patron):
    c = (63.5, 63.5)
    d = Affine.from_strain(exx=0.01, eyy=-0.0033, rotation=math.radians(2.0), center=c)
    r = eg.curva(patron, SHAPE, Camera(supersample=3), [d])
    assert r["validos"][0] > 0.9
    assert np.all(np.abs(r["sesgo"]) <= 0.002)
    assert np.all(np.abs(r["dH_p"]) <= 50e-6)  # frente a H = F − I (≈ 0,03): sin restar H fallaría
    assert np.all(np.abs(r["dH_pf"]) <= 50e-6)


def test_diferencia_consigo_misma(tras):
    d = eg.diferencia(tras, tras)
    assert all(v == 0.0 for v in d.values())
    assert eg.cumple(d)


def _falsa(sesgo=0.0, dh=0.0, dpf=0.0):
    n, m = 3, 4
    eu = np.zeros((n, m))
    eu[0, 1] = np.nan
    return {
        "sesgo": np.full((n, 2), sesgo),
        "dH_p": np.full((n, 4), dh),
        "dH_pf": np.full((n, 4), dpf),
        "eu": eu + sesgo,
        "ev": np.zeros((n, m)),
        "eH_p": np.zeros((n, m, 4)) + dh,
        "eH_pf": np.zeros((n, m, 4)),
    }


def test_diferencia_fabricada():
    d = eg.diferencia(_falsa(0.002), _falsa())
    assert d["sesgo_px"] == pytest.approx(0.002) and d["poi_px"] == pytest.approx(0.002)
    assert not eg.cumple(d)
    d = eg.diferencia(_falsa(0.0009, 9e-6, 9.9e-6), _falsa())
    assert d["H_p_ue"] == pytest.approx(9.0) and d["H_pf_ue"] == pytest.approx(9.9)
    assert d["poi_H_p_ue"] == pytest.approx(9.0) and d["poi_H_pf_ue"] == 0.0
    assert eg.cumple(d)
    assert not eg.cumple(eg.diferencia(_falsa(dh=11e-6), _falsa()))
    assert not eg.cumple(eg.diferencia(_falsa(dpf=-11e-6), _falsa()))


def test_tiempos():
    t = eg.tiempos((48, 64, 96), objetivo=200)
    assert [f["n"] for f in t["filas"]] == [48, 64, 96]
    assert all(f["s"] > 0 and f["pico_gib"] > 0 and f["motas"] > 0 for f in t["filas"])
    picos = [f["pico_gib"] for f in t["filas"]]
    assert picos[0] < picos[1] < picos[2]
    for k in ("segundos", "pico_gib"):
        a = t[k]
        assert a["extrapolado"] == pytest.approx(a["pendiente"] * 200**2 + a["ordenada"])
    assert t["pico_gib"]["r2"] > 0.95
    assert "extrapolado" in t["nota"]


def test_ajuste_exacto():
    n = np.array([1.0, 4.0, 9.0])
    a = eg._ajuste(n, 2.0 * n + 1.0, 16.0)
    assert a["pendiente"] == pytest.approx(2.0) and a["ordenada"] == pytest.approx(1.0)
    assert a["r2"] == pytest.approx(1.0) and a["extrapolado"] == pytest.approx(33.0)


@pytest.fixture(scope="module")
def rapida():
    return eg.campana(
        size=128, patrones=1, semilla=11, supersamples=(3, 5), paso=0.5, tamanos_tiempo=(48, 64)
    )


def test_campana_rapida(rapida):
    res = json.loads(json.dumps(rapida))  # serializable
    p = res["parametros"]
    assert p["base"] == 3 and p["fino"] == 5 and p["s"] == [0.0, 0.5, 1.0]
    r = res["resumen"]
    assert set(r) == {"3-5", "cuantizacion", "sesgo_max_px", "cumple"}
    assert r["cumple"] is True and r["3-5"]["cumple"] is True
    d = r["3-5"]
    # comparan imágenes distintas (ss 3 frente a 5): diferencias pequeñas pero no nulas
    assert 0 < d["traslacion"]["sesgo_px"] <= 1e-3 and 0 < d["afin"]["poi_px"]
    assert 0 < r["cuantizacion"]["sesgo_px"] <= 1e-3
    pat = res["patrones"][0]
    assert len(pat["traslacion"]["3"]["sesgo"]) == 6 and len(pat["afin"]["5"]["dH_p_ue"]) == 2
    assert set(pat["dif_traslacion"]) == {"3"}
    assert len(res["tiempos"]["filas"]) == 2


def test_campana_reproducible(rapida):
    otra = eg.campana(size=128, patrones=1, semilla=11, supersamples=(3, 5), paso=0.5, tamanos_tiempo=())
    assert otra["tiempos"] is None
    for k in ("resumen", "patrones"):
        assert json.dumps(otra[k]) == json.dumps(rapida[k])  # bit a bit; sin NaN (nan != nan)
        assert "NaN" not in json.dumps(otra[k])


def test_tabla(rapida):
    t = eg.tabla(rapida)
    assert "| 0.50 |" in t and "ss 3-5" in t and "Cuantización" in t and "(extrapolado)" in t
    assert t.count("| ss 3-5 |") == 2
