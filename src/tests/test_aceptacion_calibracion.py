"""Conjuntos de aceptación y evaluador de la calibración (etapa 3, T-08; D-078)."""

from __future__ import annotations

import io
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
import tifffile

from richelieu_dic.io import image_sha256, load_camera_tiff
from richelieu_dic.stereo import CAMERA_PARAM_NAMES, StereoCalibration, project_ref, rotation_matrix_ref
from richelieu_dic.synthetic import Plate

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import aceptacion_calibracion as ac

PARAMS = ac.par()
USADOS = ac.USADOS
PP = [CAMERA_PARAM_NAMES.index(n) for n in ("cx1", "cy1", "cx2", "cy2")]


class Escena:
    """Un conjunto de centros y su ajuste lineal, calculados una vez."""

    def __init__(self, tipo: str):
        self.placa = ac.placa(tipo)
        self.poses = ac.vistas(PARAMS)
        self.verdad = json.loads(json.dumps(ac.verdad_de(self.placa, PARAMS, self.poses, 7)))
        vistas = [[v[f"camera{k}"] for k in (1, 2)] for v in self.verdad["views"]]
        self.visibles = np.array([[c["visible"] for c in v] for v in vistas])
        self.centroides = np.array([[c["centroids"] for c in v] for v in vistas])
        self.ajuste = ac.AjusteLineal(
            self.placa, PARAMS, self.poses, visibles=self.visibles[..., USADOS], sigma=ac.SIGMA_PX
        )
        self.exacta = self.ajuste.calibracion(np.zeros((len(self.poses), 2, USADOS.sum(), 2)))


@pytest.fixture(scope="module")
def real():
    return Escena("real")


@pytest.fixture(scope="module")
def nominal():
    return Escena("nominal")


def _cal(claves: dict) -> StereoCalibration:
    f = io.BytesIO()
    np.savez(f, **claves)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return StereoCalibration(f.getvalue())


def _con(claves: dict, params=None, **otras) -> dict:
    """Copia con otros parámetros, también en las matrices, u otras claves."""
    if params is not None:
        nombres = ("mtx1", "dist1", "mtx2", "dist2", "R", "T")
        otras |= dict(zip(nombres, ac.unpack_camera_params(params), strict=True)) | {"camera_params": params}
    return claves | otras


def _params(escena, indices, cambio) -> np.ndarray:
    p = escena.exacta["camera_params"].copy()
    p[indices] = cambio(p[indices])
    return p


def _formato1(claves: dict) -> dict:
    quedan = (
        "mtx1",
        "dist1",
        "mtx2",
        "dist2",
        "R",
        "T",
        "image_size",
        "image_set_sha256",
        "richelieu_version",
    )
    return {k: claves[k] for k in (*quedan, "board_nominal", "board_points")} | {
        "format_version": np.asarray(1, dtype=np.int32)
    }


# --------------------------------------------------------------------------- evaluador
@pytest.mark.parametrize("tipo", ["real", "nominal"])
def test_con_la_verdad_da_cero(tipo, request):
    escena = request.getfixturevalue(tipo)
    r = ac.evaluar(_cal(escena.exacta), escena.verdad)
    assert r["longitud_max_ppm"] <= 1e-3
    assert r["normalizado"] <= 1e-6
    assert r["placa_rms_mm"] <= 1e-9
    assert r["numeracion"] == "correcta" and r["gl"] == 24 and r["motivos"] == []
    assert max(abs(v) for v in r["error"].values()) <= 1e-8


def test_la_escala_conocida_se_deshace(real):
    """El tamaño que el ajuste da a la placa no cuenta como error: ``T`` y la placa escalan juntas."""
    params = _params(real, slice(21, 24), lambda T: 1.002 * T)
    claves = _con(real.exacta, params, board_points=1.002 * real.exacta["board_points"])
    r = ac.evaluar(_cal(claves), real.verdad)
    assert r["longitud_max_ppm"] <= 1e-3
    assert r["factor_escala"] == pytest.approx(
        ac.evaluar(_cal(real.exacta), real.verdad)["factor_escala"] / 1.002
    )


def test_incertidumbres_con_la_escala_conocida(real):
    """La covarianza de ``T`` escala con ``T``; la de los demás parámetros no cambia."""
    r = ac.evaluar(_cal(_con(real.exacta, board_points=0.5 * real.exacta["board_points"])), real.verdad)
    u = np.sqrt(np.diag(real.exacta["camera_cov"]))
    u[21:] *= r["factor_escala"]
    assert r["factor_escala"] == pytest.approx(2.0, rel=1e-3)
    np.testing.assert_allclose(list(r["u"].values()), u, rtol=1e-12)


def test_detecta_100_ppm_en_T(real):
    r = ac.evaluar(
        _cal(_con(real.exacta, _params(real, slice(21, 24), lambda T: T * (1 + 1e-4)))), real.verdad
    )
    assert r["longitud_max_ppm"] == pytest.approx(100.0, abs=0.1)
    assert r["normalizado"] > 10 * r["intervalo"][1]
    assert "longitud" in r["motivos"][0]


def test_detecta_T_sin_escalar(real):
    """La placa se escala y ``T`` no."""
    r = ac.evaluar(_cal(_con(real.exacta, board_points=1.0002 * real.exacta["board_points"])), real.verdad)
    assert r["longitud_max_ppm"] == pytest.approx(200.0, abs=0.5)
    assert r["motivos"]


def test_medio_pixel_solo_lo_ve_el_error_normalizado(real):
    r = ac.evaluar(_cal(_con(real.exacta, _params(real, PP, lambda c: c + 0.5))), real.verdad)
    assert r["error"]["cx1"] == pytest.approx(0.5)
    assert r["longitud_max_ppm"] < ac.LIMITE_PPM
    assert r["normalizado"] > 10 * r["intervalo"][1]
    assert not ac.evaluar_serie([r])["cumple"]


@pytest.mark.parametrize("numeracion", ["reflejada en X", "reflejada en Y", "girada 180°"])
def test_detecta_numeracion_equivocada(real, numeracion):
    """El punto ``i`` del ajuste es otro círculo de la placa verdadera, y se alinea con la nominal."""
    puntos = real.placa.points[ac.NUMERACIONES[numeracion]]
    nominales = ac.PATRON.points
    s, R, t = ac.semejanza(puntos, nominales)
    claves = _con(real.exacta, board_points=s * puntos @ R.T + t)
    r = ac.evaluar(_cal(claves), real.verdad)
    assert r["numeracion"] == numeracion
    assert numeracion in r["motivos"][-1]


def test_la_reflexion_de_la_placa_nominal_no_se_ve(nominal):
    """Límite del evaluador: sin errores de la placa, la numeración reflejada da el mismo ``.npz``."""
    puntos = nominal.placa.points[ac.NUMERACIONES["reflejada en X"]]
    s, R, t = ac.semejanza(puntos, ac.PATRON.points)
    np.testing.assert_allclose(s * puntos @ R.T + t, ac.PATRON.points, atol=1e-9)


def test_cincuenta_realizaciones(real):
    """La cadena completa: centros con ruido, ajuste, ``.npz`` y evaluación. La covarianza se valida o se rechaza."""
    x = ac.centros_con_ruido(real.verdad)
    assert x.shape == (50, 25, 2, 357, 2)
    np.testing.assert_array_equal(np.isnan(x[0]).any(axis=-1), ~real.visibles)
    dx = np.nan_to_num(x - real.centroides)[..., USADOS, :]
    assert np.std(dx[dx != 0]) == pytest.approx(ac.SIGMA_PX, rel=0.01)
    claves = [real.ajuste.calibracion(d) for d in dx]
    serie = ac.evaluar_serie([ac.evaluar(_cal(c), real.verdad) for c in claves])
    assert serie["cumple"] and serie["suficientes_para_c4"] and serie["gl"] == 1200

    for factor in (1 / 1.1**2, 1.1**2):  # σ un 10 % optimista o pesimista
        otras = [ac.evaluar(_cal(c | {"camera_cov": factor * c["camera_cov"]}), real.verdad) for c in claves]
        serie = ac.evaluar_serie(otras)
        assert not serie["cumple"] and "normalizado" in serie["motivos"][0]


def test_parametros_fijados(real):
    """Un coeficiente fijado no entra en el error normalizado; si no es el verdadero, se dice."""
    libres = np.array([not n.startswith("k3") for n in CAMERA_PARAM_NAMES])
    ajuste = ac.AjusteLineal(
        real.placa, PARAMS, real.poses, visibles=real.visibles[..., USADOS], libres=libres
    )
    assert np.all(ajuste.cov[~libres] == 0) and np.all(np.diag(ajuste.cov)[libres] > 0)
    params = real.exacta["camera_params"].copy()
    params[~libres] = 0.0
    claves = _con(
        real.exacta,
        params,
        camera_params_free=libres,
        camera_cov=ajuste.cov,
        distortion_model=np.asarray("k1k2p1p2"),
    )
    r = ac.evaluar(_cal(claves), real.verdad)
    assert r["gl"] == 22 and r["fijados_con_error"] == ["k3_1", "k3_2"]


def test_formato_1_no_puede_cumplir(real):
    f = io.BytesIO()
    np.savez(f, **_formato1(real.exacta))
    with pytest.warns(Warning, match="formato 1"):
        cal = StereoCalibration(f.getvalue())
    r = ac.evaluar(cal, real.verdad)
    assert r["longitud_max_ppm"] <= 1e-3 and r["normalizado"] is None
    serie = ac.evaluar_serie([r])
    assert not serie["cumple"] and "covarianza" in serie["motivos"][0]


def test_entradas_no_validas(real):
    with pytest.raises(ValueError, match="image_size"):
        ac.evaluar(_cal(_con(real.exacta, image_size=np.array([2448, 2048], dtype=np.int32))), real.verdad)
    claves = _formato1(real.exacta)
    del claves["board_points"]
    f = io.BytesIO()
    np.savez(f, **claves)
    with pytest.warns(Warning), pytest.raises(ValueError, match="board_points"):
        ac.evaluar(StereoCalibration(f.getvalue()), real.verdad)
    with pytest.raises(ValueError, match="ninguna"):
        ac.evaluar_serie([])


def test_semejanza():
    rng = np.random.default_rng(1)
    A, R = rng.normal(size=(20, 3)), rotation_matrix_ref([0.3, -2.0, 1.0])
    s, R2, t = ac.semejanza(A, 1.7 * A @ R.T + [1.0, 2.0, 3.0])
    assert s == pytest.approx(1.7)
    np.testing.assert_allclose(R2, R, atol=1e-12)
    np.testing.assert_allclose(t, [1.0, 2.0, 3.0], atol=1e-12)
    assert np.linalg.det(ac.semejanza(A, A * [1, 1, -1])[1]) == pytest.approx(1.0)


# --------------------------------------------------------------------------- escena
def test_longitudes():
    A, B = ac.longitudes(PARAMS)
    np.testing.assert_allclose(np.linalg.norm(B - A, axis=1), ac.LONGITUD, rtol=1e-12)
    R = ac._bisectriz(PARAMS)
    a, b = ((X - [0, 0, 1000]) @ R for X in (A, B))
    assert np.all(np.abs(np.r_[a, b]) <= np.array(ac.VOLUMEN) / 2 + 1e-9)
    d = (b - a) / ac.LONGITUD
    for direccion in ([1, 0, 0], [0, 1, 0], [0.5**0.5, 0.5**0.5, 0], [0.5**0.5, -(0.5**0.5), 0]):
        assert np.sum(d @ direccion > 0.999) >= 9
    assert {float(z) for z in np.round(a[:, 2])} == {-30.0, 0.0, 30.0}
    assert np.ptp(d[:, 2]) > 0.4  # también de la cara cercana a la lejana
    for X in (A, B):
        for x in ac._proyecta(X, PARAMS):
            assert np.all(x >= -0.5) and np.all(x <= 4503.5)


def test_vistas(nominal):
    """±30° en los dos ejes, tres profundidades, esquinas cubiertas, placa cortada y marcas siempre visibles."""
    normales = np.array([rotation_matrix_ref(r)[:, 2] for r, _ in nominal.poses]) @ ac._bisectriz(PARAMS)
    grados = np.degrees(np.arcsin(normales[:, :2]))
    np.testing.assert_allclose([grados.min(axis=0), grados.max(axis=0)], [[-30] * 2, [30] * 2], atol=1e-6)
    marcas = [ac.PATRON.mark_index(m) for m in "OXY"]
    assert nominal.visibles[..., marcas].all()
    enteras = nominal.visibles.all(axis=-1)
    assert 4 <= np.sum(~enteras.any(axis=1)) <= 12
    c = nominal.centroides[nominal.visibles]
    for x in (0, 4503):
        for y in (0, 4503):
            assert np.hypot(*(c - [x, y]).T).min() < 330
    with pytest.raises(ValueError, match="n debe"):
        ac.vistas(PARAMS, n=99)


def test_ajuste_lineal_recupera_un_cambio_conocido(real):
    """Mueve cámaras, una pose y la placa: la respuesta es el cambio de las cámaras, salvo segundo orden."""
    u = np.sqrt(np.diag(real.ajuste.cov))
    dp = u * np.random.default_rng(2).normal(size=24)
    P = real.placa.points[USADOS]
    dP = 1e-4 * np.random.default_rng(3).normal(size=P.shape)
    dx = np.empty((len(real.poses), 2, len(P), 2))
    for v, (r, t) in enumerate(real.poses):
        for p, X, signo in ((PARAMS + dp, P + dP, 1.0), (PARAMS, P, -1.0)):
            x = ac._proyecta(X @ rotation_matrix_ref(r).T + t + (v == 3) * (signo > 0) * 1e-3, p)
            dx[v] = signo * np.array(x) + (0.0 if signo > 0 else dx[v])
    obtenido, placa = real.ajuste.respuesta(dx)
    dT, s = dp.copy(), ac.semejanza(P + dP, P)[0]
    dT[21:] = s * (PARAMS + dp)[21:] - PARAMS[21:]
    assert np.abs((obtenido - dT) / u).max() < 0.02
    esperada = ac.semejanza(P + dP, P)
    np.testing.assert_allclose(placa, esperada[0] * (P + dP) @ esperada[1].T + esperada[2] - P, atol=2e-7)


# --------------------------------------------------------------------------- ficheros
def test_par_de_imagenes(tmp_path):
    """Formato y nombres de la cámara; misma semilla, mismas huellas; se comprueba contra el inventario."""
    placa, params = Plate(ac.PATRON.points[:2], ac.PATRON.diameters[:2]), PARAMS.copy()
    params[[2, 3, 11, 12]] = 200.0
    pose = (np.zeros(3), np.array([-6.0, 0.0, 1000.0]))
    x = project_ref(placa.points + pose[1], params[:9])
    assert np.all((x > 50) & (x < 350))
    a = ac._escribir_par(tmp_path, placa, params, pose, 5, 0, shape=(400, 400))
    assert list(a) == ["camera1image0.tiff", "camera2image0.tiff"]
    for nombre, huella in a.items():
        im, meta = load_camera_tiff(tmp_path / nombre)
        assert image_sha256(im) == huella
        assert (meta["compression"], meta["byteorder"]) == ("LZW", "big-endian")
        assert im.shape == (400, 400) and im.max() < 2900 and im.min() < 700
    assert ac._escribir_par(tmp_path, placa, params, pose, 5, 0, shape=(400, 400)) == a
    assert set(ac._escribir_par(tmp_path, placa, params, pose, 5, 1, shape=(400, 400)).values()).isdisjoint(
        a.values()
    )


def test_comprobar_los_ficheros(tmp_path):
    im = np.arange(64, dtype=np.uint16).reshape(8, 8)
    (tmp_path / "c").mkdir()
    ac.escribir_tiff(tmp_path / "c" / "a.tiff", im)
    ac.escribir_tiff(tmp_path / "c" / "b.tiff", im + 1)
    assert tifffile.imread(tmp_path / "c" / "a.tiff")[0, 1] == 16  # bits altos
    centros = np.ones((2, 3))
    np.savez(tmp_path / "c" / "centros.npz", centers=centros)
    huellas = {"a.tiff": image_sha256(im), "b.tiff": image_sha256(im + 1)}
    huellas["centros.npz"] = ac._huella_centros(centros)
    assert ac.comprobar(tmp_path, {"conjuntos": {"c": huellas}}, procesos=1) == []
    huellas |= {"b.tiff": image_sha256(im), "centros.npz": "0", "falta.tiff": "0"}
    malos = ac.comprobar(tmp_path, {"conjuntos": {"c": huellas}}, procesos=1)
    assert sorted(malos) == ["c/b.tiff: distinto", "c/centros.npz: distinto", "c/falta.tiff: falta"]


def test_realizaciones_independientes_del_numero(real):
    a, b = ac.centros_con_ruido(real.verdad, n=2), ac.centros_con_ruido(real.verdad, n=3)
    np.testing.assert_array_equal(a, b[:2])
    assert not np.array_equal(a[0], a[1], equal_nan=True)


def test_orden_evaluar(tmp_path, real, capsys):
    (tmp_path / "npz").mkdir()
    np.savez(tmp_path / "npz" / "cal.npz", **real.exacta)
    ac._escribir_json(tmp_path / "verdad.json", real.verdad)
    orden = ["evaluar", str(tmp_path / "npz"), "--verdad", str(tmp_path / "verdad.json")]
    # un error normalizado de 0 tampoco es creíble: con la verdad exacta queda por debajo del intervalo
    assert ac.main([*orden, "--json", str(tmp_path / "r.json")]) == 1
    assert "Cumple: NO" in capsys.readouterr().out
    serie = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))["serie"]
    assert len(serie["motivos"]) == 1 and "normalizado" in serie["motivos"][0]


def test_efecto_de_la_inclinacion():
    """Un caso con pocas vistas y pocos círculos: cifras del orden de las registradas en D-078."""
    r = ac.efecto(30.0, muestreo=19, n=9)
    assert 7.0 < r["desenfoque_px"] < 10.0
    assert r["u_longitud_ppm"][0] <= r["u_longitud_ppm"][1] < 15.0
    assert 0.01 < r["excentricidad_px"] < 0.03
    assert r["sesgo_excentricidad_ppm"] < 3.0 and r["sesgo_desenfoque_ppm"] < 1.0
    assert 0.001 < r["limite_centro_px"][0] < r["limite_centro_px"][1] < 0.02
    with pytest.raises(ValueError, match="al menos 18"):
        ac.efecto(30.0, muestreo=60, n=3)
    assert "| 30 |" in ac.tabla_efectos({"casos": [r]})


def test_inventario_en_git():
    inventario = json.loads(ac.INVENTARIO.read_text(encoding="utf-8"))
    assert inventario["semilla"] == ac.SEMILLA
    assert set(inventario["conjuntos"]) == {*ac.CONJUNTOS, ac.CENTROS}
    for nombre in ac.CONJUNTOS:
        ficheros = inventario["conjuntos"][nombre]
        assert set(ficheros) == {f"camera{k}image{v}.tiff" for k in (1, 2) for v in range(ac.VISTAS)}
        assert len(set(ficheros.values())) == 2 * ac.VISTAS


@pytest.mark.data
@pytest.mark.parametrize("nombre", [*ac.CONJUNTOS, ac.CENTROS])
def test_conjuntos_en_disco(nombre):
    """Un fichero de cada conjunto, contra el inventario."""
    if not (ac.DATOS / nombre).is_dir():
        pytest.skip("sin los conjuntos de aceptación: python validacion/aceptacion_calibracion.py generar")
    ficheros = json.loads(ac.INVENTARIO.read_text(encoding="utf-8"))["conjuntos"][nombre]
    uno = dict([next(iter(ficheros.items()))])
    assert ac.comprobar(ac.DATOS, {"conjuntos": {nombre: uno}}, procesos=1) == []
