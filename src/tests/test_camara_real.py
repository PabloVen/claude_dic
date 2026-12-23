"""Campañas E-15 y E-16 (T-26): las piezas de ``validacion/camara_real.py`` y la hoja de speckle impresa."""

from __future__ import annotations

import itertools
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

from validacion import camara_real as cr
from validacion import hoja_speckle as hs

K, LECTURA, NEGRO = 0.42, 2.1, 240
CAMARA = Camera(full_well=4095 / K, read_noise=LECTURA, black_level=NEGRO)

con_datos = [
    pytest.mark.data,
    pytest.mark.skipif(not (cr.carpeta() / "B1").is_dir(), reason="sin las series de la cámara (datasets/)"),
]


def _oscuro(n=10, size=256):
    rng = np.random.default_rng(1)
    return [CAMARA.digitize(np.zeros((size, size)), rng=rng) for _ in range(n)]


def _uniforme(nivel, rng, size=512):
    """Hoja desenfocada: rampa suave alrededor de ``nivel`` (fracción del pozo)."""
    y, x = np.mgrid[:size, :size] / size
    return CAMARA.digitize(nivel * (0.7 + 0.4 * x + 0.2 * y), rng=rng)


@pytest.fixture(scope="module")
def sintetica():
    rng = np.random.default_rng(2)
    media, var, n = cr.media_y_varianza(_oscuro())
    osc = {"negro": float(media.mean()), "v0": float(var.mean()), "n": n}
    pares = {}
    for t in (20, 40, 60, 80, 100, 160):
        a, b = _uniforme(0.0035 * t, rng), _uniforme(0.0035 * t, rng)
        m, v = cr.par_uniforme(a, b)
        pares[str(t)] = {
            "exposicion": str(t), "m": m, "v": v, "rho": cr.correlacion_vecinos(a, b),
            "max": int(a.max()), "saturados": 0,
        }  # fmt: skip
    return osc, pares


# --- Criterio 2: transferencia de fotones ---------------------------------------------------------------------


def test_recupera_la_camara(sintetica):
    osc, pares = sintetica
    r = cr.resumen_camara([osc], list(pares.values()), None)
    assert r["negro"] == pytest.approx(NEGRO, abs=0.02)
    assert r["K"] == pytest.approx(K, rel=0.01)
    assert abs(r["K"] - K) <= 4 * r["u_K"]
    assert r["lectura_e"] == pytest.approx(LECTURA, rel=0.05)
    assert r["pozo_e"] == pytest.approx((4094 - NEGRO) / K, rel=0.01)
    assert r["rho_max"] < 0.01
    assert r["codo_dn"] is None  # el generador es lineal
    cam = cr.camara_medida(r)
    assert cam.gain == pytest.approx(K, rel=0.01) and cam.black_level == NEGRO


def test_lectura_sin_la_cuantizacion():
    """Con 1,7 e⁻ (0,71 DN), la cuantización es el 14 % de la varianza: sin quitarla, la lectura sale un 8 % alta."""
    cam = Camera(full_well=4095 / K, read_noise=1.7, black_level=NEGRO)
    rng = np.random.default_rng(3)
    _, var, _ = cr.media_y_varianza(cam.digitize(np.zeros((256, 256)), rng=rng) for _ in range(10))
    assert cr.ruido_lectura(float(var.mean()), K) == pytest.approx(1.7, rel=0.02)


def test_media_y_varianza():
    a = np.random.default_rng(4).integers(0, 4096, (7, 5, 6), dtype=np.uint16)
    m, v, n = cr.media_y_varianza(a)
    assert n == 7
    assert np.allclose(m, a.mean(0), rtol=1e-12) and np.allclose(v, a.var(0, ddof=1), rtol=1e-12)
    with pytest.raises(ValueError, match="dos imágenes"):
        cr.media_y_varianza(a[:1])


def test_correlacion_vecinos_detecta_ruido_filtrado():
    rng = np.random.default_rng(5)
    a, b = rng.normal(0, 10, (2, 256, 256))
    assert max(map(abs, cr.correlacion_vecinos(a, b))) < 0.02
    f = lambda z: (z + np.roll(z, 1, axis=1)) / 2
    h, v = cr.correlacion_vecinos(f(a), f(b))
    assert h == pytest.approx(0.5, abs=0.03) and abs(v) < 0.03


def test_linealidad_y_codo():
    """Respuesta recta hasta 2500 DN y con pendiente 0,8 después: el codo del 1 % sale de la geometría."""
    base = np.linspace(400.0, 2000.0, 4000)
    niveles = {}
    for t, luz in (("40", 1.01), ("100", 1.0), ("200", 0.98)):  # la luz cambia algo entre imágenes
        m = NEGRO + (base - NEGRO) * float(t) / 100 * luz
        niveles[t] = np.where(m > 2500, 2500 + 0.8 * (m - 2500), m)
    filas = cr.linealidad(niveles, NEGRO, paso=100.0)
    assert all(abs(f["desvio"]) < 1e-6 for f in filas if f["nivel"] < 2400)
    # desvío d en el nivel y: s = (y − 2500)/0,8 + 2500 − negro es la señal ideal; (y − negro)/s = 0,99
    s = 0.2 * (2500 - NEGRO) / 0.19
    assert cr.codo(filas) == pytest.approx(0.99 * s + NEGRO, abs=25)


# --- Criterio 6: umbral -----------------------------------------------------------------------------------------


def test_regla_del_umbral():
    ks = np.linspace(0.06, 0.08, 101)  # P95 = 0,079
    u = cr.umbral_rs5(ks)
    assert u["k_p95"] == pytest.approx(0.079) and u["medido"] == pytest.approx(3.95)
    assert u["umbral"] == 4.0  # hacia arriba
    assert cr.umbral_rs5(ks * 0.5)["umbral"] == 3.9  # no baja del previo
    assert cr.umbral_rs5([0.082] * 5)["umbral"] == 4.1  # exacto: no sube otra décima


def _fila(serie, k, razon, par=0, **kw):
    s = k / razon
    return {
        "camara": 1, "serie": serie, "zona": "1", "par": par, "mig": 10.0 * razon, "sigma_ruido": 10.0, "razon": razon,
        "k": k, "sigma_uv": s, "sigma_u": s, "sigma_v": s, "validos": 1.0, "saturados": 0, "poi": 9, "oscura": 0.5,
        "contraste": 0.6, "p99": 3000.0, "sigma_u_sin_plano": s, "sigma_v_sin_plano": s, **kw,
    }  # fmt: skip


def test_resumen_speckle():
    filas = [
        _fila(s, k, r, i)
        for s, k, r in (("B1", 0.10, 18.0), ("B2", 0.07, 8.0), ("B4", 0.07, 3.0), ("B5", 0.09, 17.0))
        for i in range(3)
    ]
    r = cr.resumen_speckle([*filas, _fila("B1-B2", 0.07, 1.0)])
    assert r["cumple_ru1"] and r["peor_ru1"] == pytest.approx(0.10 / 18)
    assert r["umbral"]["n"] == 6 and r["umbral"]["k_p95"] == pytest.approx(
        0.07
    )  # ni B1, ni B5, ni el cruzado
    assert r["comprobacion"]["n_sobre"] == 9 and r["comprobacion"]["cumple"]
    assert r["comprobacion"]["sigma_min_bajo"] == pytest.approx(0.07 / 3)
    assert not cr.resumen_speckle([*filas, _fila("B1", 0.10, 18.0, 3, validos=0.999)])["cumple_ru1"]
    malo = cr.resumen_speckle([*filas, _fila("B1", 0.10, 4.5, 3)])
    assert not malo["comprobacion"]["cumple"]


# --- Speckle: un par con la geometría de una zona ----------------------------------------------------------------


def test_medir_par_sintetico():
    img = render_irradiance(generate_speckle((224, 256), 4.0, rng=6), None, (224, 256), CAMARA)
    a, b = CAMARA.digitize(img, rng=7), CAMARA.digitize(img, rng=8)
    zona = (40, 216, 30, 190)
    f = cr.medir_par(cr.recortar(a, zona), cr.recortar(b, zona))
    assert cr.recortar(a, zona).shape == (160 + 24, 176 + 24)
    assert f["validos"] == 1.0 and f["poi"] == 19 * 17
    assert f["k"] == pytest.approx(f["sigma_uv"] * f["razon"]) and 0.05 < f["k"] < 0.09
    assert f["sigma_u_sin_plano"] <= f["sigma_u"] < 0.02
    assert 0.4 < f["oscura"] < 0.6 and f["saturados"] == 0


def test_sin_plano():
    y, x = np.mgrid[:9, :11].astype(float)
    z = np.random.default_rng(9).normal(size=99)
    r = cr.sin_plano(x.ravel(), y.ravel(), 3 + 0.2 * x.ravel() - 0.1 * y.ravel() + z)
    assert np.allclose(r, cr.sin_plano(x.ravel(), y.ravel(), z), atol=1e-12)
    assert abs(r.mean()) < 1e-12


def test_zonas_dentro_de_la_imagen():
    for zs in cr.ZONAS.values():
        assert set(zs) == set(cr.MOTAS_MM)
        for x0, x1, y0, y1 in zs.values():
            assert cr.MARGEN <= x0 < x1 <= 4504 - cr.MARGEN and cr.MARGEN <= y0 < y1 <= 4504 - cr.MARGEN
        filas = sorted((y0, y1) for _, _, y0, y1 in zs.values())
        assert all(a[1] < b[0] for a, b in itertools.pairwise(filas))


# --- Ficheros y ajustes --------------------------------------------------------------------------------------------


def test_nombres_y_pares(tmp_path):
    assert cr.leer_nombre("camera2_A3_62.5_7.tiff") == {
        "camara": 2, "serie": "A3", "exposicion": "62.5", "numero": 7,
    }  # fmt: skip
    with pytest.raises(ValueError, match="no reconocido"):
        cr.leer_nombre("camera3_A3_62.5_7.tiff")
    (tmp_path / "A3").mkdir()
    for n in (10, 9, 2, 11, 3):
        (tmp_path / "A3" / f"camera1_A3_{'100' if n > 8 else '20'}_{n}.tiff").touch()
    (tmp_path / "A3" / "camera2_A3_20_2.tiff").touch()
    numeros = [cr.leer_nombre(p.name)["numero"] for p in cr.ficheros(tmp_path, 1, "A3")]
    assert numeros == [2, 3, 9, 10, 11]  # orden numérico, no alfabético
    assert cr.exposiciones(tmp_path, 1, "A3") == ["20", "100"]
    assert cr.pares_disjuntos([0, 1, 2, 3, 4]) == [(0, 1), (2, 3)]
    assert cr.pares_disjuntos([0, 1, 2, 3], 1) == [(0, 1)]
    (tmp_path / "A3" / "camera1_A4_20_5.tiff").touch()
    with pytest.raises(ValueError, match="carpeta de la serie A3"):
        cr.ficheros(tmp_path, 1, "A3")


def test_ajustes():
    bien = {"devices": [{"state": dict(cr.AJUSTES)}, {"state": dict(cr.AJUSTES)}]}
    assert cr.comprobar_ajustes(bien) == []
    mal = json.loads(json.dumps(bien))
    mal["devices"][1]["state"]["Gamma"] = 0.8
    assert cr.comprobar_ajustes(mal) == ["cámara 2: Gamma = 0.8, se esperaba 1.0"]
    assert cr.comprobar_ajustes({"devices": bien["devices"][:1]})


def test_inventario_completo():
    inv = cr.cargar_inventario()
    assert len(inv) == 254 == len({v["sha256"] for v in inv.values()})
    for c in cr.CAMARAS:
        for s, n in cr.SERIES.items():
            assert sum(v["camara"] == c and v["serie"] == s for v in inv.values()) == n, (c, s)
    assert all(v["shape"] == [4504, 4504] and v["max"] <= cr.SATURACION for v in inv.values())


# --- Hoja impresa ----------------------------------------------------------------------------------------------------


def test_hoja_de_speckle():
    q = hs.discos(20.0, 10.0, 0.30, np.random.default_rng(1))
    d = np.hypot(q[:, None, 0] - q[None, :, 0], q[:, None, 1] - q[None, :, 1]) - q[:, None, 2] - q[None, :, 2]
    assert d[~np.eye(len(q), dtype=bool)].min() >= 0  # no se tocan
    assert math.pi * (q[:, 2] ** 2).sum() / 200 == pytest.approx(hs.COBERTURA, abs=0.001)
    t = hs.trama(20.0, 10.0, q)
    assert t.shape == (round(10 * hs.MM), round(20 * hs.MM)) and t.mean() == pytest.approx(0.42, abs=0.003)
    assert hs.pdf([t, t, t]).startswith(b"%PDF-1.6")


# --- Con los datos -----------------------------------------------------------------------------------------------------


class TestDatos:
    pytestmark = con_datos

    def test_huellas(self):
        inv = cr.cargar_inventario()
        en_disco = {f"{s}/{p.name}" for s in cr.SERIES for p in (cr.carpeta() / s).glob("*.tiff")}
        assert en_disco == set(inv)
        for nombre, meta in inv.items():
            assert cr.datos.sha256(cr.carpeta() / nombre) == meta["sha256"], nombre

    def test_ajustes_reales(self):
        fs = sorted(cr.carpeta().glob("config_cam*.json"))
        assert len(fs) == 2
        for p in fs:
            assert cr.comprobar_ajustes(json.loads(p.read_text(encoding="utf-8-sig"))) == []

    def test_un_par_real(self):
        x0, _, y0, _ = cr.ZONAS[1]["2"]
        zona = (x0, x0 + 400, y0, y0 + 300)
        a, b = (cr._leer(p) for p in cr.ficheros(cr.carpeta(), 1, "B2")[:2])
        f = cr.medir_par(cr.recortar(a, zona), cr.recortar(b, zona))
        assert f["validos"] == 1.0 and f["saturados"] == 0
        assert 7 < f["razon"] < 12 and f["sigma_uv"] < 0.02 and 0.05 < f["k"] < 0.1
