"""Campaña E-20, corrección de extrínsecos (etapa 3, T-15; D-080)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.stereo import epipolar_residual_ref, project_ref, triangulate_ref

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import correccion_extrinsecos as ex

P, COV = ex.calibracion()


def test_girar():
    """Girar la cámara alrededor de su centro equivale a girar los puntos en su marco."""
    w1, w2 = np.array([1e-3, -2e-3, 5e-4]), np.array([-1e-3, 3e-4, 2e-3])
    q = ex.girar(P, w1, w2)
    X = ex.superficie("campo", 60.0, 10.0, 400.0)
    R1, R2 = ex.rotation_matrix_ref(w1), ex.rotation_matrix_ref(w2)
    X2 = (X @ ex.rotation_matrix_ref(P[18:21]).T + P[21:]) @ R2.T
    np.testing.assert_allclose(
        project_ref(X @ R1.T, q[9:18], q[18:21], q[21:]), project_ref(X2, P[9:18]), atol=1e-8
    )
    w = ex.giros(0.5, np.random.default_rng(1))
    np.testing.assert_allclose(np.linalg.norm(w, axis=1), 5e-4)


def test_escena():
    X = ex.superficie("franja", 2.0, 0.0, np.inf)
    assert X.shape == (2400, 3)
    np.testing.assert_allclose(np.ptp(X, axis=0)[1], 238.0)
    np.testing.assert_allclose(np.linalg.norm(X[0] - X[19]), 38.0)
    e = np.array([ex.calibracion_con_error(np.random.default_rng(i)) - P for i in range(400)])
    np.testing.assert_allclose(e.std(axis=0), np.sqrt(np.diag(COV)), rtol=0.15)
    np.testing.assert_allclose(
        np.corrcoef(e[:, 2], e[:, 19])[0, 1], COV[2, 19] / np.sqrt(COV[2, 2] * COV[19, 19]), atol=0.15
    )


def test_longitudes():
    """Una base un 100 ppm mayor alarga 100 ppm; la incertidumbre de esa escala es la que se le da."""
    x1, x2 = ex.ac._proyecta(ex.superficie("campo", 30.0, 5.0, np.inf), P)
    m = ex.Longitudes(x1, x2, P, np.random.default_rng(0))
    assert m.largo.min() > 150.0 and len(m.largo) > 100
    q = P.copy()
    q[21:] *= 1 + 1e-4
    np.testing.assert_allclose(m.error_ppm(q), 100.0, atol=1e-3)
    g = np.r_[np.zeros(21), P[21:]]
    np.testing.assert_allclose(m.u_ppm(P, np.outer(g, g) * 1e-10), 10.0, rtol=1e-3)


@pytest.mark.parametrize("caso", ["campo, 0,5 mrad", "campo, 0,5 mrad y 3 % de atípicos", "franja, 0,5 mrad"])
def test_repeticion(caso):
    r = ex.repeticion(caso, 0)
    assert r["aplicada"] is caso.startswith("campo") and r["significativa"]
    assert r["residuo_antes"] > 0.1 and r["residuo_despues"] < 0.005 and r["residuo_exacto"] < 0.005
    assert r["escala_antes_ppm"] > 60.0 > r["escala_despues_ppm"] * (1 if r["aplicada"] else 0)
    if "atípicos" in caso:
        assert 0.02 < r["descartados"] / r["puntos"] < 0.04
    assert ex.repeticion(caso, 0) == r != ex.repeticion(caso, 1)


def test_variantes():
    """Cada variante cambia lo que dice: la base no se ve y el punto principal parece un giro."""
    base = ex.repeticion("campo, base +10 µm", 1)
    assert base["escala_antes_ppm"] == pytest.approx(23.0, abs=5.0) and base["residuo_antes"] < 0.003
    pp = ex.repeticion("campo, punto principal +0,5 px", 1)
    assert pp["significativa"] and pp["escala_antes_ppm"] > 60.0
    cuatro = ex.repeticion("franja, 0,5 mrad, 4 pares", 1)
    assert cuatro["puntos"] == 4 * ex.repeticion("franja, 0,5 mrad", 1)["puntos"]


def test_resumen_y_motivos():
    fila = {
        "aplicada": True, "significativa": False, "puntos": 100, "descartados": 3, "correlacion": 1.0,
        "residuo_antes": 0.005, "residuo_despues": 0.004, "residuo_exacto": 0.001, "u_anadida_ppm": 9.0,
        "escala_antes_ppm": 1.0, "escala_despues_ppm": 6.0, "z2": 0.9,
    }  # fmt: skip
    r = ex.resumen([fila, fila | {"escala_despues_ppm": 8.0, "z2": 1.1, "significativa": True}])
    assert r["escala_rms_ppm"] == pytest.approx(np.sqrt(50.0)) and r["escala_max_ppm"] == 8.0
    assert r["z2"] == pytest.approx([1.0, 0.1]) and r["significativas"] == 0.5 and r["descartados"] == 0.03
    bien = r | {"significativas": 0.05, "repeticiones": 200}

    def motivos(caso, z2=(1.0, 0.1), **cambio):
        return ex.motivos_puntos({"casos": {caso: bien | cambio}, "z2_campo": z2})

    quieto, mueve = "campo, sin movimiento", "campo, 0,5 mrad"
    assert motivos(quieto) == motivos(mueve) == []
    assert "alarmas" in motivos(quieto, significativas=0.12)[0] and motivos(mueve, significativas=1.0) == []
    assert "no se aplica" in motivos(mueve, aplicadas=0.99)[0]
    assert "residuo" in motivos(mueve, residuo_despues=0.011)[0]
    assert "residuo" in motivos(mueve, residuo_exacto=0.011)[0]
    assert "escala" in motivos(mueve, u_anadida_ppm=[9.0, 21.0])[0]
    assert "escala" in motivos(mueve, escala_rms_ppm=21.0)[0]
    assert "declarada" in motivos(mueve, z2=(0.7, 0.1))[0] and "declarada" in motivos(mueve, z2=(1.3, 0.1))[0]
    assert "sin datos" in motivos("franja, 0,5 mrad", aplicadas=0.5, u_anadida_ppm=[30.0, 40.0])[0]
    assert motivos("campo, base +10 µm", escala_rms_ppm=25.0) == []

    img = fila | {"motivos": []}
    assert ex.motivos_imagenes({"casos": {mueve: img, "franja, 0,5 mrad": img | {"aplicada": False}}}) == []
    assert "no se aplica" in ex.motivos_imagenes({"casos": {mueve: img | {"aplicada": False}}})[0]
    assert "ppm" in ex.motivos_imagenes({"casos": {mueve: img | {"u_anadida_ppm": 21.0}}})[0]
    assert "residuo" in ex.motivos_imagenes({"casos": {mueve: img | {"residuo_exacto": 0.02}}})[0]


def test_ejes():
    """El giro alrededor de Y casi no deja residuo y es el que cambia la escala (D-074)."""
    r = ex.campana_ejes(0.1)["ejes"]
    assert abs(r["X"]["residuo_medio"]) > 0.8
    assert abs(r["Y"]["residuo_medio"]) < 0.005 and r["Y"]["residuo_max"] < 0.1
    assert abs(r["Y"]["escala_ppm"]) > 200.0 and 20.0 > max(
        abs(r["X"]["escala_ppm"]), abs(r["Z"]["escala_ppm"])
    )


def test_ventana():
    """Una ventana de imágenes: puntos medidos junto a los exactos, y dos pares con distinto ruido."""
    ciertos = ex.girar(P, [2e-4, 0, 0], [0, 3e-4, -2e-4])
    y1, y2, x2 = ex.ventana((ciertos, (100.0, -80.0), 128, 3, 2))
    n = len(y1) // 2
    assert n > 40 and np.array_equal(y1[:n], y1[n:]) and np.array_equal(x2[:n], x2[n:])
    assert not np.array_equal(y2[:n], y2[n:])
    assert np.abs(y2 - x2).max() < 0.05
    assert np.abs(epipolar_residual_ref(y1, x2, ciertos)).max() < 1e-8
    centro = (triangulate_ref(y1, x2, ciertos).X.mean(axis=0) - [0, 0, 1000]) @ ex.ac._bisectriz(P)
    np.testing.assert_allclose(centro[:2], [100.0 * np.cos(np.deg2rad(10)), -80.0], atol=2.5)


def test_consola(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(ex, "CASOS", {k: ex.CASOS[k] for k in ("campo, 0,5 mrad", "franja, 0,5 mrad")})
    corto = {k: ex.CASOS[k] for k in ex.CASOS}
    original = ex.campana_puntos
    monkeypatch.setattr(
        ex, "campana_puntos", lambda **k: original(casos=tuple(corto), **k) | {"z2_campo": None}
    )
    monkeypatch.setattr(ex, "campana_imagenes", lambda **k: {"casos": {}})
    orden = ["--procesos", "1", "--repeticiones", "2", "--out", str(tmp_path)]
    assert ex.main(orden) == 0
    res = json.loads((tmp_path / "todo.json").read_text(encoding="utf-8"))
    assert res["cumple"] is True and set(res) >= {"puntos", "imagenes", "ejes", "entorno"}
    assert "Cumple: True" in capsys.readouterr().out
    monkeypatch.setattr(ex, "ESCALA_MAX", 1.0)
    assert ex.main(["puntos", *orden]) == 1
    assert "No cumple" in capsys.readouterr().out and (tmp_path / "puntos.json").is_file()
