"""T-14: formato .rdic.h5 0.2 — resultados 2D y patrón de speckle (D-034, D-049)."""

from __future__ import annotations

import json

import numpy as np
import pytest

pytest.importorskip("h5py")

import richelieu_dic.io.project as project_mod
from richelieu_dic import core
from richelieu_dic.io import Project, image_sha256
from richelieu_dic.synthetic import Camera, SpecklePattern, generate_speckle, render_image

NY, NX, STEP, ORIGIN = 4, 5, 8, (18, 26)
PARAMS = {
    "subset": 25,
    "step": STEP,
    "order": 1,
    "degree": 3,
    "tol": 1e-4,
    "max_iter": 35,
    "zncc_min": 0.8,
    "grid_origin": list(ORIGIN),
}


def _frames():
    return np.random.default_rng(3).integers(0, 4096, size=(3, 64, 72), dtype=np.uint16)


def _result(order=1, seed=0):
    rng = np.random.default_rng(seed)
    n, npar = NY * NX, 6 * order
    x = np.tile(ORIGIN[0] + STEP * np.arange(NX, dtype=float), NY)
    y = np.repeat(ORIGIN[1] + STEP * np.arange(NY, dtype=float), NX)
    status = rng.integers(0, 8, n).astype(np.uint8)
    status[:10] = 0
    p = rng.normal(size=(n, npar))
    sigma = np.abs(rng.normal(size=(n, npar))) * 1e-3
    p[status != 0] = np.nan
    sigma[status != 0] = np.nan
    znssd = rng.uniform(0, 0.1, n)
    znssd[status == 6] = np.nan
    iterations = rng.integers(0, 36, n).astype(np.int16)
    return {
        "x": x,
        "y": y,
        "p": p,
        "znssd": znssd,
        "iterations": iterations,
        "status": status,
        "sigma_formal": sigma,
        "grid_shape": (NY, NX),
    }


@pytest.fixture
def proj(tmp_path):
    path = tmp_path / "p.rdic.h5"
    frames = _frames()
    with Project.create(path) as p:
        p.add_camera("cam0")
        p.append_frames("cam0", frames)
    p = Project.open(path, "r+")
    p.inputs = {
        "camera": "cam0",
        "frames": [0, 2],
        "sha256": [image_sha256(frames[0]), image_sha256(frames[2])],
    }
    yield p
    p.close()


def _estructura(f) -> list:
    nombres = []
    f.visit(nombres.append)
    return sorted(nombres) + [str(f.attrs["format_version"])]


# --- Criterio 1: ida y vuelta -----------------------------------------------------------------


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("con_roi", [False, True])
def test_ida_y_vuelta_exacta(proj, order, con_roi):
    r = _result(order)
    params = {**PARAMS, "order": order, "extra": {"nota": "señal"}}
    roi = np.random.default_rng(1).random((64, 72)) > 0.3 if con_roi else None
    name = proj.add_dic2d_result(**r, parameters=params, inputs=proj.inputs, roi=roi)
    assert name == "dic2d_000"
    path = proj.f.filename
    proj.close()
    with Project.open(path) as p:
        back = p.dic2d_result(name)
        assert p.results() == p.results("dic2d") == ["dic2d_000"]
    tipos = {"iterations": np.int16, "status": np.uint8}
    for k in ("x", "y", "p", "znssd", "iterations", "status", "sigma_formal"):
        assert back[k].dtype == tipos.get(k, np.float64), k
        assert np.array_equal(back[k], np.asarray(r[k]), equal_nan=back[k].dtype.kind == "f"), k
    assert back["grid_shape"] == (NY, NX)
    assert back["parameters"] == json.loads(json.dumps(params))
    assert back["inputs"] == proj.inputs
    assert back["provenance"]["software"] == "richelieu_dic"
    if con_roi:
        assert back["roi"].dtype == np.bool_ and np.array_equal(back["roi"], roi)
    else:
        assert back["roi"] is None


@pytest.mark.parametrize("con_core", [True, False])
def test_procedencia_con_versiones_y_nucleo(proj, monkeypatch, con_core):
    """T-25 (D-060): versiones de lo que calcula y si el núcleo es C++ o la referencia NumPy."""
    import cv2
    import scipy

    if con_core and not core.HAVE_CORE:
        pytest.skip("núcleo C++ no compilado")
    monkeypatch.setattr(core, "HAVE_CORE", con_core)
    name = proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)
    prov = proj.dic2d_result(name)["provenance"]
    assert set(prov) == {
        "software", "software_version", "python", "numpy", "scipy", "opencv", "core", "created_utc",
    }  # fmt: skip
    assert (prov["numpy"], prov["scipy"], prov["opencv"]) == (
        np.__version__,
        scipy.__version__,
        cv2.__version__,
    )
    assert prov["core"] == (f"cpp {core._core.version()}" if con_core else "numpy")


def test_lee_un_resultado_sin_los_campos_de_d060(proj):
    """Un fichero 0.2 anterior a la D-060 (sin ``core``, ``opencv`` ni ``scipy``) se lee igual."""
    name = proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)
    g = proj.f["results"][name]
    prov = json.loads(g.attrs["provenance"])
    vieja = {k: v for k, v in prov.items() if k not in ("core", "opencv", "scipy")}
    g.attrs["provenance"] = json.dumps(vieja)
    back = proj.dic2d_result(name)
    assert back["provenance"] == vieja and "initial_sha256" not in back["parameters"]
    assert np.array_equal(back["p"], _result()["p"], equal_nan=True)


def test_datasets_comprimidos(proj):
    name = proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)
    g = proj.f["results"][name]
    for k in ("x", "p", "status"):
        assert g[k].compression == "gzip" and g[k].shuffle
    assert g.attrs["kind"] == "dic2d"
    assert list(g.attrs["grid_shape"]) == [NY, NX]


def test_numeracion_y_resultados(proj):
    a = proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)
    proj.new_result("stereo", {})
    b = proj.add_dic2d_result(**_result(seed=1), parameters=PARAMS, inputs=proj.inputs)
    assert (a, b) == ("dic2d_000", "dic2d_001")
    assert proj.results("dic2d") == ["dic2d_000", "dic2d_001"]
    assert proj.results() == ["dic2d_000", "dic2d_001", "stereo_000"]
    with pytest.raises(ValueError, match="no es un resultado dic2d"):
        proj.dic2d_result("stereo_000")


def test_patron_ida_y_vuelta_e_imagen_identica(proj):
    shape = (48, 56)
    pat = generate_speckle(shape, rng=5)
    assert proj.pattern() is None
    proj.set_pattern(pat)
    path = proj.f.filename
    proj.close()
    with Project.open(path) as p:
        back = p.pattern()
        g = p.f["ground_truth/pattern"]
        assert g["centers"].compression == "gzip"
    for k in ("centers", "sigmas", "amplitudes"):
        assert getattr(back, k).dtype == np.float64 and np.array_equal(getattr(back, k), getattr(pat, k))
    assert back.domain == pat.domain and (back.i_white, back.i_black) == (pat.i_white, pat.i_black)
    cam = Camera()
    assert np.array_equal(
        render_image(pat, None, shape, cam, rng=9), render_image(back, None, shape, cam, rng=9)
    )


def test_patron_grande(proj):
    rng = np.random.default_rng(2)
    n = 100_000
    pat = SpecklePattern(
        rng.uniform(-100, 4600, (n, 2)),
        rng.uniform(1, 2, n),
        np.full(n, 2.0),
        (-100.0, 4600.0, -100.0, 4600.0),
    )
    proj.set_pattern(pat)
    back = proj.pattern()
    assert (
        back.n == n and np.array_equal(back.centers, pat.centers) and np.array_equal(back.sigmas, pat.sigmas)
    )


def test_patron_sobrescribir(proj):
    a, b = generate_speckle((32, 32), rng=1), generate_speckle((32, 32), rng=2)
    proj.set_pattern(a)
    with pytest.raises(ValueError, match="ya tiene un patrón"):
        proj.set_pattern(b)
    assert np.array_equal(proj.pattern().centers, a.centers)
    proj.set_pattern(b, overwrite=True)
    assert np.array_equal(proj.pattern().centers, b.centers)
    assert list(proj.f["ground_truth"]) == ["pattern"]


# --- Criterio 2: fichero 0.1 -----------------------------------------------------------------


def test_fichero_01_admite_resultados_y_patron(tmp_path):
    path = tmp_path / "v01.rdic.h5"
    frames = _frames()
    with Project.create(path) as p:  # como lo escribía la 0.2.0: mismo esquema, atributo "0.1"
        p.add_camera("cam0")
        p.append_frames("cam0", frames)
        p.set_ground_truth(1, {"type": "Translation", "ux": 0.5, "uy": 0.0}, {"seed": 1})
        p.f.attrs["format_version"] = "0.1"
    inputs = {
        "camera": "cam0",
        "frames": [0, 1],
        "sha256": [image_sha256(frames[0]), image_sha256(frames[1])],
    }
    with Project.open(path, "r+") as p:
        p.add_dic2d_result(**_result(), parameters=PARAMS, inputs=inputs)
        p.set_pattern(generate_speckle((32, 32), rng=1))
    with Project.open(path) as p:
        assert p.f.attrs["format_version"] == "0.1"
        assert np.array_equal(p.f["images/cam0"][:], frames)
        assert p.ground_truth(1)[0]["ux"] == 0.5
        assert p.results("dic2d") == ["dic2d_000"] and p.pattern() is not None


def test_version_de_ficheros_nuevos_y_mayor_distinta(tmp_path):
    with Project.create(tmp_path / "a.rdic.h5") as p:
        assert p.f.attrs["format_version"] == "0.2"
        p.f.attrs["format_version"] = "1.0"
    with pytest.raises(ValueError, match="incompatible"):
        Project.open(tmp_path / "a.rdic.h5")


# --- Criterios 3 y 4: validación y atomicidad -------------------------------------------------


def _sin(d, k):
    return {kk: v for kk, v in d.items() if kk != k}


INVALIDOS = [("falta " + k, {"parameters": _sin(PARAMS, k)}) for k in project_mod.DIC2D_PARAMETERS] + [
    ("tol None", {"parameters": {**PARAMS, "tol": None}}),
    ("order 3", {"parameters": {**PARAMS, "order": 3}}),
    ("p de orden 2 con order 1", {"result": {"p": np.zeros((NY * NX, 12))}}),
    ("no serializable", {"parameters": {**PARAMS, "roi": np.zeros(3)}}),
    ("x con otra forma", {"result": {"x": np.zeros(3)}}),
    ("x fuera de la rejilla", {"result": {"x": np.arange(NY * NX, dtype=float)}}),
    ("otro origen", {"parameters": {**PARAMS, "grid_origin": [19, 26]}}),
    ("grid_shape incoherente", {"result": {"grid_shape": (5, 4)}}),
    ("iterations negativa", {"result": {"iterations": -np.ones(NY * NX)}}),
    ("iterations no entera", {"result": {"iterations": np.full(NY * NX, 1.5)}}),
    ("iterations > int16", {"result": {"iterations": np.full(NY * NX, 40_000)}}),
    ("status 8", {"result": {"status": np.full(NY * NX, 8)}}),
    ("sigma con otra forma", {"result": {"sigma_formal": np.zeros((NY * NX, 5))}}),
    ("roi no booleana", {"roi": np.zeros((64, 72))}),
    ("sin camera", {"inputs": "sin_camera"}),
    ("sin sha256", {"inputs": "sin_sha256"}),
    ("huella mal formada", {"inputs": {"sha256": ["abc", "def"]}}),
    ("una sola imagen", {"inputs": {"frames": [0]}}),
    ("índice inexistente", {"inputs": {"frames": [0, 3]}}),
    ("huella distinta", {"inputs": {"frames": [0, 1]}}),
]


@pytest.mark.parametrize("caso", INVALIDOS, ids=[c[0] for c in INVALIDOS])
def test_entrada_invalida_no_cambia_el_fichero(proj, caso):
    _, cambio = caso
    proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)  # uno válido antes
    antes = _estructura(proj.f)
    r = {**_result(), **cambio.get("result", {})}
    params = cambio.get("parameters", PARAMS)
    inputs = cambio.get("inputs", {})
    if inputs == "sin_camera":
        inputs = _sin(proj.inputs, "camera")
    elif inputs == "sin_sha256":
        inputs = _sin(proj.inputs, "sha256")
    else:
        inputs = {**proj.inputs, **inputs}
    with pytest.raises(ValueError):
        proj.add_dic2d_result(**r, parameters=params, inputs=inputs, roi=cambio.get("roi"))
    assert _estructura(proj.f) == antes
    path = proj.f.filename
    proj.close()
    with Project.open(path) as p:
        assert _estructura(p.f) == antes


def test_parametros_extra_e_imagenes_externas(proj):
    ext = {"camera": "sintetica", "frames": [0, 1], "sha256": ["0" * 64, "f" * 64], "nota": "en memoria"}
    name = proj.add_dic2d_result(**_result(), parameters={**PARAMS, "seeds": [[18, 26]]}, inputs=ext)
    back = proj.dic2d_result(name)
    assert back["inputs"] == ext and back["parameters"]["seeds"] == [[18, 26]]


def test_fallo_de_hdf5_a_mitad_no_deja_grupo(proj, monkeypatch):
    antes = _estructura(proj.f)
    original = project_mod._dataset
    llamadas = []

    def falla(g, name, data):
        llamadas.append(name)
        if len(llamadas) == 4:
            raise OSError("fallo simulado de escritura")
        return original(g, name, data)

    monkeypatch.setattr(project_mod, "_dataset", falla)
    with pytest.raises(OSError, match="simulado"):
        proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs)
    assert len(llamadas) == 4 and _estructura(proj.f) == antes
    monkeypatch.setattr(project_mod, "_dataset", original)
    assert proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=proj.inputs) == "dic2d_000"


def test_fallo_al_sobrescribir_el_patron_conserva_el_anterior(proj, monkeypatch):
    a = generate_speckle((32, 32), rng=1)
    proj.set_pattern(a)
    antes = _estructura(proj.f)
    original = project_mod._dataset

    def falla(g, name, data):
        if name == "sigmas":
            raise OSError("fallo simulado de escritura")
        return original(g, name, data)

    monkeypatch.setattr(project_mod, "_dataset", falla)
    with pytest.raises(OSError):
        proj.set_pattern(generate_speckle((32, 32), rng=2), overwrite=True)
    assert _estructura(proj.f) == antes
    assert np.array_equal(proj.pattern().centers, a.centers)


def test_patron_invalido_no_escribe(proj):
    malo = SpecklePattern(np.zeros((2, 2)), np.array([1.0, -1.0]), np.ones(2), (0.0, 1.0, 0.0, 1.0))
    antes = _estructura(proj.f)
    with pytest.raises(ValueError):
        proj.set_pattern(malo)
    assert _estructura(proj.f) == antes


def test_new_result_no_serializable_no_deja_grupo(proj):
    antes = _estructura(proj.f)
    with pytest.raises(TypeError):
        proj.new_result("dic2d", {"a": np.zeros(2)})
    assert _estructura(proj.f) == antes


def test_tipos_de_parameters_e_inputs(proj):
    with pytest.raises(TypeError):
        proj.add_dic2d_result(**_result(), parameters=[("subset", 25)], inputs=proj.inputs)
    with pytest.raises(TypeError):
        proj.add_dic2d_result(**_result(), parameters=PARAMS, inputs=None)


# --- Criterio 5: huella -----------------------------------------------------------------------


def test_huella():
    a = np.arange(12, dtype=np.uint16).reshape(3, 4)
    h = image_sha256(a)
    assert len(h) == 64 and h == image_sha256(a.copy()) == image_sha256(np.asfortranarray(a))
    assert h != image_sha256(a.reshape(4, 3))  # misma memoria, otra forma
    assert h != image_sha256(a.view(np.int16))  # misma memoria, otro tipo
    b = a.copy()
    b[1, 1] += 1
    assert h != image_sha256(b)


def test_frame_sha256(proj):
    frames = _frames()
    assert [proj.frame_sha256("cam0", i) for i in range(3)] == [image_sha256(f) for f in frames]
