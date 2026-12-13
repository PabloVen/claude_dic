"""T-27: campaña E-12 (``validacion/tiempos.py``) y semilla por características en 4504 × 4504 px (D-062)."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.synthetic import Camera, render_irradiance

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

ti = pytest.importorskip("validacion.tiempos", reason="sin la carpeta validacion/ del repositorio")

needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")


@pytest.mark.parametrize("escena", list(ti.ESCENAS))
def test_teselas_igual_que_la_imagen_entera(escena):
    n = 130
    f = ti.ESCENAS[escena]
    entera = render_irradiance(ti._patron(n), None if f is None else f(n), (n, n), Camera())
    t = ti.tarea_tesela({"n": n, "escena": escena, "x0": 70, "y0": 25, "forma": (40, 60)})
    assert np.abs(t - entera[25:65, 70:130]).max() <= 1e-12


def test_imagen_no_depende_de_la_tesela():
    a, b = (ti.imagen(130, "traccion", t) for t in (130, 50))
    assert a.dtype == np.uint16 and a.shape == (130, 130)
    assert np.abs(a.astype(int) - b.astype(int)).max() <= 1 and np.mean(a != b) < 1e-3


def test_pico_de_memoria_crece():
    """En otro proceso: el pico de este ya puede ser mayor que lo que se reserva aquí."""
    script = (
        "import sys; sys.path.insert(0, sys.argv[1])\n"
        "import numpy as np\nfrom validacion import tiempos as t\n"
        "a = t.pico_memoria(); x = np.ones(2**25); b = t.pico_memoria(); del x; print(a, b, t.pico_memoria())"
    )
    r = subprocess.run([sys.executable, "-c", script, str(RAIZ)], check=True, capture_output=True, text=True)
    a, b, c = (float(v) for v in r.stdout.split())
    assert 0.01 < a < 1.0 and 0.2 <= b - a <= 0.35  # 2²⁵ float64 = 0,25 GiB
    assert c >= b - 0.01  # es un pico: no baja al liberar (Linux lo cuenta con un error de ≈ 0,0002 GiB)


def test_resumen_y_dispersion():
    r = ti.resumen([1.0, 1.3, 1.1])
    assert (r["s"], r["min"], r["max"], r["rep"]) == (1.1, 1.0, 1.3, 3)
    assert r["dispersion"] == pytest.approx(0.3 / 1.1)
    assert ti.dispersas({"a": [r, ti.resumen([1.0, 1.05])]}) == ["a[0] (27 %)"]


def test_roi_central_al_50_por_ciento():
    for n in (600, 4504):
        roi = ti.roi_central(n)
        assert roi.mean() == pytest.approx(0.5, abs=2e-3)
        assert np.array_equal(roi, roi.T)


@needs_core
def test_rapida(tmp_path):
    res = ti.campana(ti.RAPIDA, procesos=1, out=tmp_path)
    json.dumps(res, allow_nan=False)
    e = res["equipo"]
    assert e["procesador"] and e["core"] == core._core.version() and res["commit"]
    n = res["nucleo"]
    assert [p["grado"] for p in n["prefiltro"]] == [3, 5]
    assert [(p["grado"], p["orden"]) for p in n["icgn"]] == [(3, 1), (3, 2), (5, 1), (5, 2)]
    assert all(p["validos"] == 1.0 and 1 <= p["iteraciones"] <= 35 and p["us_por_poi"] > 0 for p in n["icgn"])
    assert [h["hilos"] for h in n["hilos"]] == [1, 2] and n["hilos"][0]["aceleracion"] == 1.0
    for k, order in (("orden1", 1), ("orden2", 2)):
        r = res[k]
        assert r["orden"] == order and r["elegibles"] > 2000 and r["validos"] >= 0.999 and r["rms"] <= 0.02
        assert r["correlate"]["rep"] == 2 and r["correlate"]["s"] > r["propagacion"]["min"] > 0
        assert r["pico_gib"] > r["pico_antes_gib"] > 0  # leído después de correlacionar
    g = res["giro"]
    assert g["metodo"] == "features" and g["error"] <= 0.1 and g["pico_gib"] >= g["pico_antes_gib"]
    t = ti.tabla(res)
    assert "µs/POI" in t and "Dispersión" in t


@needs_core
@pytest.mark.slow
def test_semilla_por_caracteristicas_en_4504_px():
    """El caso que fallaba con ``cv2.error``: ≈ 540 000 descriptores en la imagen deformada (D-062)."""
    from richelieu_dic.dic2d import estimate_seed

    n, c = 4504, 2252
    ref, cur = (ti.imagen(n, e, 563, procesos=4) for e in ("referencia", "giro"))
    r = estimate_seed(ref, cur, c, c)
    u, v = ti.giro(n).displacement(np.array([float(c)]), np.array([float(c)]))
    assert r.method == "features"
    assert math.hypot(r.p[0] - u[0], r.p[1] - v[0]) <= 0.1
