"""Campaña E-13 (T-11 y T-12): las piezas de ``validacion/movimiento_rigido.py`` y una ejecución mínima."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import propagation as pr
from richelieu_dic.synthetic import Affine, Translation

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

mr = pytest.importorskip("validacion.movimiento_rigido", reason="sin la carpeta validacion/ del repositorio")

needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión compilada")
MINIMA = {"size": 192, "realizaciones": 3, "semilla": 7, "extremos": False}


def test_movimiento_por_tipo():
    rng = np.random.default_rng(0)
    for k in range(9):
        tipo, d, desc = mr.movimiento(k, rng, 512)
        assert tipo == mr.TIPOS[k % 3] == desc["tipo"]
        assert all(abs(t) <= 128 for t in desc["t"]) and abs(desc["grados"]) <= 10
        assert (desc["t"] == [0.0, 0.0]) == (tipo == "rotacion")
        assert (desc["grados"] == 0.0) == (tipo == "traslacion")
        assert np.allclose(d.F, [[math.cos(math.radians(desc["grados"])), -math.sin(math.radians(desc["grados"]))],
                                 [math.sin(math.radians(desc["grados"])), math.cos(math.radians(desc["grados"]))]])  # fmt: skip


def test_extremos():
    assert len(mr.EXTREMOS) == len(set(mr.EXTREMOS)) == 14
    rng = np.random.default_rng(0)
    vistos = set()
    for f in mr.EXTREMOS:
        tipo, d, desc = mr.movimiento(0, rng, 512, f)
        assert tipo == "extremo" and abs(desc["grados"]) in (0.0, 10.0)
        assert all(abs(t) in (0.0, 128.0) for t in desc["t"])
        u, v = d.displacement(255.5, 255.5)  # el centro de la imagen solo se traslada
        assert np.allclose([u, v], desc["t"], atol=1e-12)
        vistos.add((desc["grados"], *desc["t"]))
    assert (10.0, 128.0, -128.0) in vistos and (-10.0, 0.0, 0.0) in vistos and (0.0, -128.0, 128.0) in vistos


def test_observables():
    grid = pr.make_grid((192, 192))
    assert np.all(mr.observables(Translation(0.0, 0.0), grid, (192, 192)))
    # Con 10 px a la derecha salen las columnas cuyo subset deformado pasa de 191 − 6.
    obs = mr.observables(Translation(10.0, 0.0), grid, (192, 192))
    assert np.array_equal(obs, grid.x + 12 + 10 <= 185)
    # Una rotación saca también las esquinas (más de lo que daría el centro del subset).
    d = Affine.from_strain(rotation=math.radians(10), center=(95.5, 95.5))
    obs = mr.observables(d, grid, (192, 192))
    u, v = d.displacement(grid.x, grid.y)
    centro_dentro = (grid.x + u - 18 >= 0) & (grid.x + u + 18 <= 191) & (grid.y + v - 18 >= 0)
    assert obs.sum() < (centro_dentro & (grid.y + v + 18 <= 191)).sum()


def test_resumen_y_cumple():
    base = {"observables": 100, "validos_observables": 100, "falsos": 0, "validos_fuera": 0}
    sem = {"correcta": True, "metodo": "fft", "error_p0_px": 0.1}
    r = mr.resumen([{**base, "semillas": [sem]}, {**base, "semillas": [{**sem, "metodo": "features"}]}])
    assert r["cumple"] and r["validos_pct"] == 100.0 and r["metodos"] == {"fft": 1, "features": 1}
    assert not mr.resumen([{**base, "semillas": [{**sem, "correcta": False}]}])["cumple"]
    assert not mr.resumen([{**base, "validos_observables": 99, "semillas": [sem]}])["cumple"]  # 99 % < 99,9 %
    assert not mr.resumen([{**base, "semillas": []}])["cumple"]  # realización sin semilla


@pytest.fixture(scope="module")
def minima():
    return mr.campana(**MINIMA)


@needs_core
def test_campana_minima(minima):
    r = minima
    assert r["resumen"]["cumple"], r["resumen"]
    assert [x["tipo"] for x in r["realizaciones"]] == list(mr.TIPOS)
    assert r["resumen"]["semillas_correctas_pct"] == 100.0 and r["resumen"]["falsos"] == 0
    json.dumps(r)


@needs_core
def test_campana_reproducible(minima):
    otra = mr.campana(**MINIMA)
    assert json.dumps(mr.sin_tiempos(otra), sort_keys=True) == json.dumps(
        mr.sin_tiempos(minima), sort_keys=True
    )


@needs_core
def test_verdad_equivocada_no_cuenta(monkeypatch):
    """Error introducido: con la verdad de signo cambiado, ningún POI es válido y la campaña no cumple."""
    original = mr.errores

    def mal(res, deformation, grid):
        u, v = deformation.displacement(grid.x, grid.y)
        return np.hypot(res.p[:, 0] + u, res.p[:, 1] + v)

    monkeypatch.setattr(mr, "errores", mal)
    r = mr.campana(size=192, realizaciones=1, semilla=7, extremos=False)
    assert r["resumen"]["validos_pct"] == 0.0 and not r["resumen"]["cumple"]
    assert mr.errores is not original
