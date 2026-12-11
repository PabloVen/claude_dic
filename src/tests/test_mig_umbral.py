"""Campaña E-9 (T-17): las piezas de ``validacion/mig_umbral.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.dic2d import correlate

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

mu = pytest.importorskip("validacion.mig_umbral", reason="sin la carpeta validacion/ del repositorio")


def test_sigma_ruido():
    rng = np.random.default_rng(0)
    base = rng.uniform(500, 3500, (300, 300))
    a = base + rng.normal(0, 20.0, base.shape)
    b = base + rng.normal(0, 20.0, base.shape)
    assert mu.sigma_ruido(a, b) == pytest.approx(20.0, rel=0.01)
    # con una imagen sin ruido, el ruido equivalente por imagen del par es σ/√2
    assert mu.sigma_ruido(base, b) == pytest.approx(20.0 / math.sqrt(2), rel=0.01)


def test_sigma_u_respecto_a_la_media_y_a_la_verdad():
    class R:
        u = np.array([1.0, 1.2, 0.8, np.nan])
        v = np.array([-2.0, -2.1, -1.9, np.nan])
        status = np.array([0, 0, 0, 3], dtype=np.uint8)

    su, frac = mu.sigma_u(R)
    assert frac == 0.75
    assert su == pytest.approx(math.sqrt(0.5 * (np.var([1.0, 1.2, 0.8]) + np.var([-2.0, -2.1, -1.9]))))
    su0, _ = mu.sigma_u(R, 1.0, -2.0)
    assert su0 == pytest.approx(math.sqrt(0.5 * (0.08 / 3 + 0.02 / 3)))


def test_conforme():
    assert mu.conforme(4.0, 0.5, 0.75)
    assert mu.conforme(5.0, 0.40, 0.50)
    assert not mu.conforme(7.0, 0.5, 0.75)
    assert not mu.conforme(4.0, 0.39, 0.75)
    assert not mu.conforme(4.0, 0.5, 0.25)


@pytest.fixture(scope="module")
def rapida():
    return mu.campana(size=192, patrones=1, semilla=7, challenge=False, rapido=True)


def test_campana_rapida(rapida):
    res = rapida
    s = rapida["resumen"]
    assert len(res["sinteticas"]) == 3 and s["n_conformes"] == 3
    for f in res["sinteticas"]:
        assert all(np.isfinite(f[k]) for k in ("mig", "sigma_ruido", "sigma_u", "k"))
        assert 0.05 <= f["k"] <= 0.09, f
        assert f["validos"] == 1.0
    # el ruido ×2 duplica σ_ruido (pozo ÷4) y σ_u, con MIG casi igual
    por_ruido = {f["ruido"]: f for f in res["sinteticas"]}
    assert por_ruido[2.0]["sigma_ruido"] / por_ruido[0.5]["sigma_ruido"] == pytest.approx(4.0, rel=0.05)
    assert s["k_p5"] <= s["k_mediana"] <= s["k_p95"]
    u = s["umbral"]["0.02"]
    assert u["mig_sobre_sigma"] == pytest.approx(s["k_p95"] / 0.02)
    assert u["mig_dn_px_camara_defecto"] == pytest.approx(u["mig_sobre_sigma"] * s["sigma_ruido_referencia"])
    assert s["umbral"]["0.01"]["mig_sobre_sigma"] == pytest.approx(2 * u["mig_sobre_sigma"])
    json.dumps(res)  # serializable


def test_campana_reproducible(rapida):
    otra = mu.campana(size=192, patrones=1, semilla=7, challenge=False, rapido=True)
    assert otra["sinteticas"] == rapida["sinteticas"]


def test_tabla(rapida):
    t = mu.tabla(rapida)
    assert "| 4 | 0.75 |" in t and "3/3" in t


@pytest.mark.data
@pytest.mark.skipif(
    not mu.datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)"
)
def test_challenge_sample6():
    filas = mu.campana_challenge((0.05, 0.09), solo={"Sample6"})
    assert len(filas) == 1
    f = filas[0]
    assert f["id"] == "Sample6" and np.isfinite(f["k"]) and 0.03 <= f["k"] <= 0.3
    assert f["mig_12bit"] == pytest.approx(f["mig"] * 4095 / 255)


def test_par_coincide_con_correlate():
    from richelieu_dic.synthetic import Camera, generate_speckle
    from richelieu_dic.synthetic.render import render_irradiance

    pat = generate_speckle((128, 128), 4.0, rng=3)
    ideal = render_irradiance(pat, None, (128, 128), Camera())
    a = Camera().digitize(ideal, rng=1)
    b = Camera().digitize(ideal, rng=2)
    f = mu.par(a, b)
    su, frac = mu.sigma_u(correlate(a, b))
    assert f["sigma_u"] == su and f["validos"] == frac
    assert f["k"] == pytest.approx(f["sigma_u"] * f["mig"] / f["sigma_ruido"], rel=1e-15)
