"""T-15: API ``richelieu_dic.dic2d`` — ``correlate``, ``Dic2DResult`` y ``vsg`` (Anexo A.9, D-050)."""

from __future__ import annotations

import json
from dataclasses import replace

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import Dic2DResult, SeedError, correlate, vsg
from richelieu_dic.synthetic import Affine, Camera, Translation, generate_speckle, render_image

SHAPE = (192, 192)
CENTRO = (95.5, 95.5)
TOL = 1e-4
M = 12  # (subset − 1)/2 con subset 25
CAM = Camera()

TRASLACION = Translation(2.3, -1.7)
AFIN = Translation(2.3, -1.7) + Affine.from_strain(exx=0.01, eyy=-0.004, exy=0.002, center=CENTRO)


@pytest.fixture(scope="module")
def escena():
    pattern = generate_speckle(SHAPE, 4.0, rng=11)
    ref = render_image(pattern, None, SHAPE, CAM, rng=1)
    cache = {}

    def cur(clave, deformation, seed=2):
        if clave not in cache:
            cache[clave] = render_image(pattern, deformation, SHAPE, CAM, rng=seed)
        return cache[clave]

    return ref, cur


def _escala(order):
    s = [1.0, 1.0] + [M] * 4
    if order == 2:
        s += [M * M / 2] * 4 + [M * M] * 2
    return np.array(s)


def _error(r: Dic2DResult, d):
    u, v = d.displacement(r.x, r.y)
    return np.hypot(r.u - u, r.v - v)


# --- Criterio 1: extremo a extremo ------------------------------------------------------------


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("nombre", ["traslacion", "afin"])
def test_extremo_a_extremo(escena, nombre, order):
    ref, cur = escena
    d = {"traslacion": TRASLACION, "afin": AFIN}[nombre]
    r = correlate(ref, cur(nombre, d), order=order)
    e = _error(r, d)
    rms = float(np.sqrt(np.mean(e**2)))
    print(f"{nombre}, orden {order}: {r.x.size} POI, RMS {rms:.4f} px, máximo {e.max():.4f} px")
    assert np.all(r.status == 0)
    assert rms <= 0.02
    assert r.p.shape == (r.x.size, 6 * order) and r.grid_shape == (19, 19)
    assert np.shares_memory(r.u, r.p) and np.array_equal(r.v, r.p[:, 1])


def test_parameters_completos(escena):
    ref, cur = escena
    r = correlate(ref, cur("traslacion", TRASLACION))
    from richelieu_dic.io.project import DIC2D_PARAMETERS

    assert set(DIC2D_PARAMETERS) <= set(r.parameters)
    assert r.parameters | {"auto_seeds": None} == {
        "subset": 25,
        "step": 8,
        "order": 1,
        "degree": 3,
        "tol": 1e-4,
        "max_iter": 35,
        "zncc_min": 0.8,
        "grid_origin": [24, 24],
        "seeds": None,
        "auto_seeds": None,
        "initial": False,
        "initial_sha256": None,
        "seed_max_tries": 20,
        "roi": False,
    }
    assert len(r.parameters["auto_seeds"]) == 1 and r.parameters["auto_seeds"][0]["method"] in (
        "fft",
        "features",
    )
    json.dumps(r.parameters)


# --- Criterio 2: series con initial -----------------------------------------------------------


def _serie(escena):
    ref, cur = escena
    return ref, [
        cur(
            f"serie{k}",
            Affine.from_strain(exx=0.01 * k, eyy=-0.0033 * k, center=CENTRO, t=(1.5 * k, -k)),
            100 + k,
        )
        for k in range(1, 6)
    ]


def test_serie_con_initial_igual_que_sin(escena):
    ref, imgs = _serie(escena)
    prev = None
    s = _escala(1)
    for img in imgs:
        sin = correlate(ref, img)
        con = correlate(ref, img, initial=prev) if prev is not None else sin
        assert np.array_equal(sin.status, con.status)
        ok = sin.status == 0
        assert np.linalg.norm((sin.p[ok] - con.p[ok]) * s, axis=1).max(initial=0.0) <= TOL
        assert con.parameters["initial"] is (prev is not None)
        prev = con


def test_initial_con_poi_no_convergidos(escena):
    ref, imgs = _serie(escena)
    prev = correlate(ref, imgs[0])
    malo = Dic2DResult(**{**prev.__dict__, "status": prev.status.copy(), "p": prev.p.copy()})
    quitar = np.arange(0, prev.x.size, 3)
    malo.status[quitar] = 3
    malo.p[quitar] = np.nan
    lejos = np.arange(1, prev.x.size, 7)  # estado 0 pero p a 11 px: el IC-GN no los acepta y se propagan
    malo.p[lejos, :2] += (8.0, -8.0)
    sin = correlate(ref, imgs[1])
    con = correlate(ref, imgs[1], initial=malo)
    assert np.array_equal(sin.status, con.status) and np.all(con.status[quitar] == 0)
    assert np.all(con.status[lejos] == 0)
    assert np.linalg.norm((sin.p - con.p) * _escala(1), axis=1).max() <= TOL


# --- D-057: semillas de initial con saltos grandes entre estados ------------------------------


@pytest.mark.parametrize(
    ("subset", "order", "radio"),
    [(15, 1, 3.5), (21, 1, 4.0), (25, 1, 4.5), (31, 1, 5.0), (23, 1, 4.25), (11, 1, 3.5), (41, 1, 5.0)]
    + [(15, 2, 2.0), (21, 2, 3.0), (25, 2, 3.5), (31, 2, 4.0), (61, 2, 4.0)],
)
def test_radio_convergencia_d045(subset, order, radio):
    from richelieu_dic.dic2d.correlation import _radio_convergencia

    assert _radio_convergencia(subset, order) == pytest.approx(radio)


def test_semillas_initial_radio_y_mayoria():
    from richelieu_dic.dic2d.correlation import _semillas_initial

    # componente 1: 6 candidatos, 4 convergen pero uno se ha movido 9 px (> radio): 3 de 6, la mitad, se queda
    # componente 2: 4 candidatos, 1 aceptado (menos de la mitad): se descarta entera
    labels = np.array([0, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2])
    cand = np.arange(1, 11)
    ok = np.array([1, 1, 1, 1, 0, 0, 1, 0, 0, 0], dtype=bool)
    mov = np.array([1.0, 0.5, 4.4, 9.0, np.nan, 0.0, 0.2, np.nan, 7.0, 0.1])
    acc, resp = _semillas_initial(labels, cand, ok, mov, 4.5)
    assert acc.tolist() == [True, True, True] + [False] * 7
    assert resp.tolist() == [False] * 6 + [True] + [False] * 3  # el aceptado de la componente descartada
    acc, resp = _semillas_initial(labels, cand, ok, mov, 0.4)  # 1 de 6 y 1 de 4: las dos se descartan
    assert not acc.any() and resp.tolist() == [False] * 6 + [True] + [False] * 3


@pytest.fixture(scope="module")
def salto():
    """Patrón con el que una semilla falsa de ``initial`` dejaba la imagen sin POI válidos (T-22, §7.6)."""
    pattern = generate_speckle(SHAPE, 4.0, rng=12)
    ref = render_image(pattern, None, SHAPE, CAM, rng=1)
    antes = render_image(pattern, Translation(1.0, 0.5), SHAPE, CAM, rng=2)

    def despues(d):
        return render_image(pattern, Translation(1.0 + d, 0.5 - 0.6 * d), SHAPE, CAM, rng=3)

    return ref, correlate(ref, antes), despues


@pytest.mark.parametrize("d", [6.0, 12.0])
def test_initial_con_salto_mayor_que_el_radio(salto, d):
    ref, prev, despues = salto
    cur = despues(d)
    sin = correlate(ref, cur)
    con = correlate(ref, cur, initial=prev)
    print(f"salto {d} px: válidos sin {np.mean(sin.status == 0):.3f}, con {np.mean(con.status == 0):.3f}")
    assert np.mean(sin.status == 0) > 0.8
    assert np.array_equal(sin.status, con.status)
    ok = sin.status == 0
    assert np.linalg.norm((sin.p[ok] - con.p[ok]) * _escala(1), axis=1).max() <= TOL


def test_initial_respaldo_si_no_hay_semilla_automatica(escena, monkeypatch):
    """Sin semilla automática (deformación que las hace fallar), vuelven las de initial que cumplen el radio."""
    from richelieu_dic.dic2d import correlation

    ref, imgs = _serie(escena)
    cur = imgs[1]
    prev = correlate(ref, imgs[0])
    prev.p[np.arange(prev.x.size) % 5 < 3, :2] += (8.0, -8.0)  # 60 % a 11 px: la componente se descarta
    sin = correlate(ref, cur)
    assert np.array_equal(correlate(ref, cur, initial=prev).status, sin.status)  # con semillas automáticas

    def ninguna(*args, **kwargs):
        return np.zeros(0, dtype=np.int64), np.zeros((0, 6)), []

    monkeypatch.setattr(correlation, "auto_seeds", ninguna)
    con = correlate(ref, cur, initial=prev)
    ok = (sin.status == 0) & (con.status == 0)
    error = np.hypot(*(sin.p[ok, :2] - con.p[ok, :2]).T)
    print(f"respaldo: válidos sin {np.mean(sin.status == 0):.3f}, con {np.mean(con.status == 0):.3f}")
    assert np.mean(con.status == 0) >= np.mean(sin.status == 0) - 0.01
    assert np.mean(error > 0.01) <= 0.01
    assert not con.parameters["auto_seeds"]


# --- Criterio 3: vsg ---------------------------------------------------------------------------


def test_vsg():
    assert vsg(25, 8, 7) == 73
    assert vsg(21, 4, 5) == 37
    assert vsg(25, 8, 1) == 25


@pytest.mark.parametrize("args", [(0, 8, 7), (25, 0, 7), (25, 8, 0), (-25, 8, 7), (25.0, 8, 7), (True, 8, 7)])
def test_vsg_invalido(args):
    with pytest.raises(ValueError):
        vsg(*args)


# --- Criterio 4: tipos de imagen ----------------------------------------------------------------


def test_tipos_de_imagen_identicos(escena):
    ref, cur = escena
    r8 = (ref >> 4).astype(np.uint8)
    c8 = (cur("traslacion", TRASLACION) >> 4).astype(np.uint8)
    base = correlate(r8, c8)
    assert np.all(base.status == 0)
    for t in (np.uint16, np.float32, np.float64):
        r = correlate(r8.astype(t), c8.astype(t))
        for k in ("p", "znssd", "iterations", "status", "sigma_formal"):
            assert np.array_equal(getattr(r, k), getattr(base, k), equal_nan=k != "iterations"), (t, k)


# --- Criterio 5: semillas dadas -----------------------------------------------------------------


def _roi_dos_bandas():
    roi = np.zeros(SHAPE, dtype=bool)
    roi[:, 20:80] = True
    roi[:, 120:175] = True
    return roi


def test_semillas_dadas_una_por_componente(escena):
    ref, cur = escena
    img = cur("traslacion", TRASLACION)
    roi = _roi_dos_bandas()
    r = correlate(ref, img, roi, seeds=[(41.0, 63.0), (150, 100)])
    # POI más cercano de la rejilla; (150, 100) está igual de lejos de y = 96 y de y = 104: el menor índice
    assert r.parameters["seeds"] == [[40, 64], [152, 96]]
    assert r.parameters["auto_seeds"] == [] and r.parameters["roi"] is True
    elegibles = roi[r.y.astype(int), r.x.astype(int)]
    assert np.all(r.status[elegibles] == 0) and np.all(r.status[~elegibles] == 6)


def test_una_semilla_dada_y_otra_automatica(escena):
    ref, cur = escena
    img = cur("traslacion", TRASLACION)
    roi = _roi_dos_bandas()
    r = correlate(ref, img, roi, seeds=[(152, 104)])
    assert r.parameters["seeds"] == [[152, 104]] and len(r.parameters["auto_seeds"]) == 1
    assert r.parameters["auto_seeds"][0]["x"] < 80  # en la otra banda
    elegibles = roi[r.y.astype(int), r.x.astype(int)]
    assert np.all(r.status[elegibles] == 0)


# --- Criterio 6: to_project y from_project ------------------------------------------------------


@pytest.mark.parametrize("con_roi", [False, True])
def test_to_project_y_from_project(escena, tmp_path, con_roi):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    ref, cur = escena
    img = cur("afin", AFIN)
    r = correlate(ref, img, _roi_dos_bandas() if con_roi else None, order=2)
    path = tmp_path / "p.rdic.h5"
    with Project.create(path) as p:
        p.add_camera("cam0")
        p.append_frames("cam0", np.stack([ref, img]))
        inputs = {"camera": "cam0", "frames": [0, 1], "sha256": [p.frame_sha256("cam0", i) for i in (0, 1)]}
        name = r.to_project(p, inputs)
    with Project.open(path) as p:
        back = Dic2DResult.from_project(p, name)
        assert p.dic2d_result(name)["inputs"] == inputs
    for k in ("x", "y", "p", "znssd", "iterations", "status", "sigma_formal"):
        assert np.array_equal(getattr(back, k), getattr(r, k), equal_nan=k not in ("iterations", "status")), k
    assert back.grid_shape == r.grid_shape and back.parameters == json.loads(json.dumps(r.parameters))
    assert (back.roi is None) == (not con_roi)
    if con_roi:
        assert np.array_equal(back.roi, r.roi)
    # un resultado leído sirve de initial
    again = correlate(ref, img, _roi_dos_bandas() if con_roi else None, order=2, initial=back)
    assert np.array_equal(again.status, r.status)


# --- Huella del resultado y de initial (T-25, D-060) --------------------------------------------


def test_huella_de_initial(escena):
    ref, cur = escena
    a = correlate(ref, cur("traslacion", TRASLACION))
    b = correlate(ref, cur("afin", AFIN), initial=a)
    assert b.parameters["initial"] is True and b.parameters["initial_sha256"] == a.sha256()
    assert a.parameters["initial_sha256"] is None


@pytest.mark.parametrize("campo", ["x", "y", "p", "status"])
def test_huella_distingue_lo_que_usa_initial(escena, campo):
    ref, cur = escena
    r = correlate(ref, cur("traslacion", TRASLACION))
    h = r.sha256()
    assert len(h) == 64 and h == r.sha256()
    a = getattr(r, campo)
    otra = a.copy()
    otra.flat[3] = 1 if campo == "status" else np.nextafter(otra.flat[3], np.inf)  # un solo bit
    assert replace(r, **{campo: otra}).sha256() != h
    assert replace(r, iterations=r.iterations + 1).sha256() == h  # initial no usa las iteraciones


# --- Criterio 7: reproducibilidad y referencia NumPy ------------------------------------------


def test_dos_llamadas_identicas(escena):
    ref, cur = escena
    img = cur("afin", AFIN)
    a, b = correlate(ref, img), correlate(ref, img)
    for k in ("p", "znssd", "iterations", "status", "sigma_formal"):
        assert np.array_equal(getattr(a, k), getattr(b, k), equal_nan=True), k
    assert a.parameters == b.parameters


@pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión compilada no hay con qué comparar")
def test_sin_extension_igual_que_cpp(escena, monkeypatch):
    ref, cur = escena
    img = cur("afin", AFIN)
    roi = np.zeros(SHAPE, dtype=bool)
    roi[40:150, 40:150] = True
    a = correlate(ref, img, roi)
    b0 = correlate(ref, cur("traslacion", TRASLACION), roi)
    monkeypatch.setattr(core, "HAVE_CORE", False)
    b = correlate(ref, img, roi)
    c = correlate(ref, img, roi, initial=b0)  # IC-GN por lotes con icgn_ref
    s = _escala(1)
    for x in (b, c):
        assert np.array_equal(a.status, x.status)
        ok = a.status == 0
        assert np.linalg.norm((a.p[ok] - x.p[ok]) * s, axis=1).max() <= 10 * TOL


# --- Criterio 8: argumentos inválidos -------------------------------------------------------------


def _invalidos():
    base = {"ref": "ref", "cur": "cur"}
    return [
        ("ref int32", TypeError, {**base, "ref": "int32"}),
        ("ref bool", TypeError, {**base, "ref": "bool"}),
        ("ref 3D", ValueError, {**base, "ref": "3d"}),
        ("formas distintas", ValueError, {**base, "cur": "recortada"}),
        ("ref con NaN", ValueError, {**base, "ref": "nan"}),
        ("roi de otra forma", ValueError, {"roi": np.ones((10, 10), dtype=bool)}),
        ("roi no booleana", ValueError, {"roi": np.ones(SHAPE, dtype=np.uint8)}),
        ("subset par", ValueError, {"subset": 24}),
        ("step 0", ValueError, {"step": 0}),
        ("order 3", ValueError, {"order": 3}),
        ("degree 4", ValueError, {"degree": 4}),
        ("semilla fuera de la rejilla", ValueError, {"seeds": [(2.0, 2.0)]}),
        ("semilla no elegible", ValueError, {"seeds": [(100.0, 100.0)], "roi": "banda"}),
        ("dos semillas en el mismo POI", ValueError, {"seeds": [(40.0, 40.0), (41.0, 39.0)]}),
        ("semillas mal formadas", ValueError, {"seeds": [(1.0, 2.0, 3.0)]}),
        ("initial de otra rejilla", ValueError, {"initial": "otra_rejilla"}),
        ("initial de otro orden", ValueError, {"initial": "otro_orden"}),
        ("initial no es Dic2DResult", TypeError, {"initial": {"p": 0}}),
        ("zncc_min 2", ValueError, {"zncc_min": 2.0}),
        ("tol negativo", ValueError, {"tol": -1e-4}),
        ("tol NaN", ValueError, {"tol": float("nan")}),
        ("max_iter 0", ValueError, {"max_iter": 0}),
        ("max_iter no entero", ValueError, {"max_iter": 3.5}),
        ("grid_origin no entero", ValueError, {"grid_origin": (0.5, 0)}),
    ]


INVALIDOS = _invalidos()


@pytest.mark.parametrize("caso", INVALIDOS, ids=[c[0] for c in INVALIDOS])
def test_argumento_invalido(escena, caso):
    _, exc, kw = caso
    ref, cur = escena
    img = cur("traslacion", TRASLACION)
    kw = dict(kw)
    imgs = {
        "ref": ref,
        "cur": img,
        "int32": ref.astype(np.int32),
        "bool": ref > 2000,
        "3d": ref[None],
        "recortada": img[:-1],
        "nan": np.where(np.arange(ref.size).reshape(SHAPE) == 7, np.nan, ref.astype(float)),
    }
    a = imgs[kw.pop("ref", "ref")]
    b = imgs[kw.pop("cur", "cur")]
    if isinstance(kw.get("roi"), str):
        kw["roi"] = _roi_dos_bandas()
    if isinstance(kw.get("initial"), str) and kw["initial"] == "otra_rejilla":
        kw["initial"] = correlate(ref, img, step=10)
    elif isinstance(kw.get("initial"), str) and kw["initial"] == "otro_orden":
        kw["initial"] = correlate(ref, img, order=2)
    with pytest.raises(exc):
        correlate(a, b, **kw)


def test_semilla_dada_sin_textura(escena):
    ref, cur = escena
    a = ref.copy()
    b = cur("traslacion", TRASLACION).copy()
    a[50:150, 50:150] = 1500
    b[50:150, 50:150] = 1500
    with pytest.raises(SeedError):
        correlate(a, b, seeds=[(96.0, 96.0)])
