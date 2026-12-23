"""Lectura del ``.npz`` de calibración, factor de escala y formato 0.3 (T-05; D-068, D-071, D-073, D-076)."""

from __future__ import annotations

import hashlib
import io
import re
import sys
import warnings
from pathlib import Path

import cv2
import numpy as np
import pytest

from richelieu_dic.io import project as project_module
from richelieu_dic.io.project import Project
from richelieu_dic.stereo import (
    CAMERA_PARAM_NAMES,
    CalibrationWarning,
    CirclePattern,
    StereoCalibration,
    load_calibration,
    project_jac_ref,
    project_ref,
    rotation_matrix_ref,
    triangulate_ref,
    unpack_camera_params,
)

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import datos

PLATE = CirclePattern()
MATRICES = ("mtx1", "dist1", "mtx2", "dist2", "R", "T")
SHA = hashlib.sha256(b"imagenes").hexdigest()
FREE = np.array([not n.startswith("k3") for n in CAMERA_PARAM_NAMES])  # modelo k1k2p1p2


# --------------------------------------------------------------------------- ficheros sintéticos
def _params():
    """Montaje de D-072: DMK con 35 mm, base de 440 mm y 25°."""
    b = np.deg2rad(25.0)
    rvec = np.array([0.0, b, 0.0])  # la cámara 2, a la derecha, mira hacia la placa
    T = -rotation_matrix_ref(rvec) @ [1000 * np.sin(b), 0.0, 1000 * (1 - np.cos(b))]
    cam = np.r_[12774.0, 12774.0, 2251.5, 2251.5, -0.1, 0.05, 1e-4, -1e-4, 0.0]
    return np.r_[cam, cam, rvec, T]


def _covariance(params, sigma=0.02, views=12):
    """Covarianza del ajuste del par con poses libres: mezcla escalas de 1e-6 a 1e-1, como la real."""
    rng = np.random.default_rng(3501)
    X = PLATE.points[PLATE.used] - [120.0, 96.0, 0.0]
    N = np.zeros((24, 24))
    for _ in range(views):
        rv = rng.uniform(-0.5, 0.5, 3)
        t = np.r_[rng.uniform(-40, 40, 2), 1000 + rng.uniform(-60, 60)]
        _, _, di1, dv1 = project_jac_ref(X, params[:9], rv, t)
        X1 = X @ rotation_matrix_ref(rv).T + t
        _, dX2, di2, dp2 = project_jac_ref(X1, params[9:18], params[18:21], params[21:])
        dpose = np.stack([_dX1(X, rv, i) for i in range(6)], axis=-1)
        z = np.zeros_like(di1)
        A = np.concatenate(
            [np.concatenate([di1, z, np.zeros_like(dp2)], -1), np.concatenate([z, di2, dp2], -1)]
        ).reshape(-1, 24)
        B = np.concatenate([dv1, dX2 @ dpose]).reshape(-1, 6)
        Q = np.linalg.qr(B)[0]
        A = A - Q @ (Q.T @ A)
        N += A.T @ A
    d = 1.0 / np.sqrt(np.diag(N)[FREE])
    C = np.linalg.inv(N[np.ix_(FREE, FREE)] * np.outer(d, d)) * np.outer(d, d) * sigma**2
    cov = np.zeros((24, 24))
    cov[np.ix_(FREE, FREE)] = 0.5 * (C + C.T)
    return cov


def _dX1(X, rv, i, h=1e-6):
    """``∂(R·X + t)/∂pose_i`` por diferencias centradas."""
    if i >= 3:
        return np.broadcast_to(np.eye(3)[i - 3], X.shape)
    e = np.eye(3)[i] * h
    return (X @ rotation_matrix_ref(rv + e).T - X @ rotation_matrix_ref(rv - e).T) / (2 * h)


PARAMS = _params()
COV = _covariance(PARAMS)


def _format1(params=PARAMS):
    out = dict(zip(MATRICES, unpack_camera_params(params), strict=True))
    return out | {
        "image_size": np.array([4504, 4504], dtype=np.int32),
        "format_version": np.asarray(1, dtype=np.int32),
        "image_set_sha256": np.asarray(SHA),
        "richelieu_version": np.asarray("2.4.1"),
        "stereo_rms": np.asarray(0.05),  # clave que el lector no usa, pero conserva
    }


def _format2(params=PARAMS):
    return _format1(params) | {
        "format_version": np.asarray(2, dtype=np.int32),
        "richelieu_version": np.asarray("2.5.0"),
        "camera_param_names": np.array(CAMERA_PARAM_NAMES),
        "camera_params": params.copy(),
        "camera_cov": COV.copy(),
        "camera_params_free": FREE.copy(),
        "camera_cov_dof": np.asarray(9000, dtype=np.int32),
        "scale_source": np.asarray("nominal_pattern"),
        "scale_u_rel": np.asarray(5e-5),
        "distortion_model": np.asarray("k1k2p1p2"),
        "pattern_type": np.asarray("circles"),
        "pattern_size": np.array([21, 17], dtype=np.int32),
        "pattern_used": PLATE.used,
        "board_nominal": PLATE.points.astype(np.float32),
        "board_points": PLATE.points + 0.01,
        "eccentricity_corrected": np.asarray(True),
        "camera_model": np.asarray("DMK 38UX541"),
        "lens_model": np.asarray(""),
    }


def _bytes(contents) -> bytes:
    f = io.BytesIO()
    np.savez(f, **contents)
    return f.getvalue()


def _load(contents) -> StereoCalibration:
    """Lee sin admitir ningún aviso."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return StereoCalibration(_bytes(contents))


def _changed(contents, key, value=None):
    out = dict(contents)
    if value is None:
        del out[key]
    else:
        out[key] = value
    return out


# --------------------------------------------------------------------------- lectura
def test_reads_format_2(tmp_path):
    contents = _format2()
    path = tmp_path / "calibracion.npz"
    path.write_bytes(_bytes(contents))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cal = load_calibration(path)
    assert (cal.format_version, cal.image_size, cal.scale) == (2, (4504, 4504), None)
    assert cal.sha256 == hashlib.sha256(path.read_bytes()).hexdigest()
    np.testing.assert_array_equal(cal.params, PARAMS)
    np.testing.assert_array_equal(cal.original_cov, COV)
    assert set(cal.data) == set(contents)
    for k, v in contents.items():
        assert cal.data[k].dtype == v.dtype
        np.testing.assert_array_equal(cal.data[k], v)


def test_format_1_warns_and_has_no_covariance():
    with pytest.warns(CalibrationWarning, match="sin covarianza"):
        cal = StereoCalibration(_bytes(_format1()))
    np.testing.assert_allclose(cal.params, PARAMS, rtol=0, atol=1e-12)
    assert cal.cov is None and cal.original_cov is None and np.isnan(cal.scale_u_rel)
    scaled = cal.with_scale(1.0001, 1e-5, "máquina")
    assert scaled.cov is None and scaled.scale_u_rel == 1e-5


def test_calibration_cannot_be_modified():
    cal = _load(_format2())
    with pytest.raises(ValueError, match="read-only"):
        cal.data["T"][0, 0] = 1.0
    with pytest.raises(TypeError):
        cal.data["T"] = np.zeros((3, 1))
    with pytest.raises(AttributeError):
        cal.raw = b""
    cal.params[21:] = 0.0  # copias
    cal.cov[:] = 0.0
    np.testing.assert_array_equal(cal.params, PARAMS)
    assert cal.cov.any()


def test_params_feed_the_triangulation():
    cal = _load(_format2()).with_scale(1.001, 1e-5, "máquina")
    X = np.array([[10.0, -20.0, 990.0], [-60.0, 40.0, 1015.0]])
    x1 = project_ref(X, PARAMS[:9])
    x2 = project_ref(X, PARAMS[9:18], PARAMS[18:21], PARAMS[21:])
    np.testing.assert_allclose(triangulate_ref(x1, x2, cal.params).X, 1.001 * X, atol=1e-8)


# --------------------------------------------------------------------------- errores
@pytest.mark.parametrize("key", [k for k in _format1() if k != "stereo_rms"])
def test_missing_key_format_1(key):
    with pytest.raises(ValueError, match=rf"falta (la clave )?{key}\b"):
        _load(_changed(_format1(), key))


@pytest.mark.parametrize("key", [k for k in _format2() if k not in _format1()])
def test_missing_key_format_2(key):
    contents = _changed(_format2(), key)
    if key in ("camera_model", "lens_model"):
        with pytest.warns(CalibrationWarning, match=key):
            StereoCalibration(_bytes(contents))
    else:
        with pytest.raises(ValueError, match=f"falta la clave {key}$"):
            _load(contents)


@pytest.mark.parametrize("key", [k for k in _format2() if k != "stereo_rms"])
def test_wrong_shape(key):
    with pytest.raises(ValueError, match=f"{key} debe tener forma"):
        _load(_changed(_format2(), key, _format2()[key][None]))


@pytest.mark.parametrize("key", [k for k in _format2() if k != "stereo_rms"])
def test_wrong_type(key):
    value = _format2()[key]
    other = np.zeros(value.shape, dtype=np.int32 if key.startswith("board") else np.float32)
    with pytest.raises(ValueError, match=f"{key} debe ser de tipo"):
        _load(_changed(_format2(), key, other))


@pytest.mark.parametrize("key", [*MATRICES, "camera_params", "camera_cov", "board_nominal", "board_points"])
@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_not_finite(key, bad):
    value = _format2()[key].copy()
    value.flat[0] = bad
    with pytest.raises(ValueError, match=f"{key} tiene valores no finitos"):
        _load(_changed(_format2(), key, value))


@pytest.mark.parametrize("version", [0, 3, -1])
def test_unknown_version(version):
    with pytest.raises(ValueError, match="format_version .* no admitida"):
        _load(_changed(_format2(), "format_version", np.asarray(version, dtype=np.int32)))


def _entry(key, index, value):
    a = _format2()[key].copy()
    a[index] = value
    return a


def _cov_term(factor):
    """Un solo término cruzado cambiado, en los dos sitios para que siga siendo simétrica."""
    c = COV.copy()
    c[0, 21] *= factor
    c[21, 0] *= factor
    return c


def _cov_entry(i, j, value):
    c = COV.copy()
    c[i, j] = value
    return c


BAD_VALUES = {
    "sin tamaño": ("image_size", np.array([4504, 0], dtype=np.int32), "image_size"),
    "huella corta": ("image_set_sha256", np.asarray("abc"), "image_set_sha256"),
    "R escalada": ("R", _format2()["R"] * (1 + 1e-7), "R no es una rotación"),
    "R reflejada": ("R", _format2()["R"] * [1, 1, -1], "R no es una rotación"),
    "T nula": ("T", np.zeros((3, 1)), "T es nula"),
    "focal negativa": ("mtx2", _entry("mtx2", (0, 0), -1.0), "mtx2"),
    "sesgo entre ejes": ("mtx1", _entry("mtx1", (0, 1), 0.1), "mtx1"),
    "nombres en otro orden": ("camera_param_names", np.array(CAMERA_PARAM_NAMES)[::-1], "camera_param_names"),
    "focal distinta": ("camera_params", _entry("camera_params", 0, 12774.001), "camera_params no coincide"),
    "rotación distinta": ("camera_params", _entry("camera_params", 18, 1e-7), "camera_params no coincide"),
    "T distinta": ("camera_params", _entry("camera_params", 22, 1e-6), "camera_params no coincide"),
    "k1 distinta": ("camera_params", _entry("camera_params", 4, -0.1000001), "camera_params no coincide"),
    "asimétrica": ("camera_cov", _cov_entry(0, 21, 1.001 * COV[0, 21]), "camera_cov no es simétrica"),
    "no semidefinida": ("camera_cov", _cov_term(1.2), "camera_cov no es semidefinida"),
    "varianza negativa": ("camera_cov", _cov_entry(3, 3, -1.0), "camera_cov debe tener varianza positiva"),
    "varianza nula": ("camera_cov", np.zeros((24, 24)), "camera_cov debe tener varianza positiva"),
    "fijado con varianza": ("camera_cov", _cov_entry(8, 8, 1e-6), "camera_cov debe ser cero"),
    "fijado con covarianza": ("camera_cov", _cov_entry(0, 17, 1e-6), "camera_cov debe ser cero"),
    "sin grados de libertad": ("camera_cov_dof", np.asarray(0, dtype=np.int32), "camera_cov_dof"),
    "origen de la escala": ("scale_source", np.asarray("otra"), "scale_source"),
    "incertidumbre negativa": ("scale_u_rel", np.asarray(-1e-5), "scale_u_rel"),
    "incertidumbre en ppm": ("scale_u_rel", np.asarray(50.0), "scale_u_rel"),
    "modelo desconocido": ("distortion_model", np.asarray("k1k2k3"), "distortion_model"),
    "modelo menor": ("distortion_model", np.asarray("k1k2"), "distortion_model es k1k2"),
    "patrón desconocido": ("pattern_type", np.asarray("charuco"), "pattern_type"),
    "otra rejilla": ("pattern_size", np.array([17, 21], dtype=np.int32), "pattern_size"),
    "marcas en el ajuste": ("pattern_used", np.ones(357, bool), "pattern_used incluye las marcas"),
    "puntos de menos": ("pattern_used", np.ones(300, bool), "pattern_used tiene 300"),
    "paso distinto": ("board_nominal", (PLATE.points * 1.0001).astype(np.float32), "board_nominal"),
    "eje Y al revés": ("board_nominal", (PLATE.points * [1, -1, 1]).astype(np.float32), "board_nominal"),
    "placa incompleta": ("board_points", PLATE.points[:300], "board_points debe tener forma"),
}


@pytest.mark.parametrize("key, value, message", BAD_VALUES.values(), ids=BAD_VALUES)
def test_bad_value(key, value, message):
    with pytest.raises(ValueError, match=message):
        _load(_changed(_format2(), key, value))


def test_k3_estimated_with_a_smaller_model():
    contents = _format2()
    contents["camera_params_free"] = np.ones(24, bool)
    with pytest.raises(ValueError, match="distortion_model"):
        _load(contents)


def test_chessboard_does_not_need_the_circle_plate():
    contents = _format2() | {
        "pattern_type": np.asarray("chessboard"),
        "pattern_size": np.array([9, 7], dtype=np.int32),
        "pattern_used": np.ones(63, bool),
        "board_nominal": np.ones((63, 3), np.float32),
        "eccentricity_corrected": np.asarray(False),
    }
    del contents["board_points"]
    assert _load(contents).cov is not None


def test_not_an_npz(tmp_path):
    f = io.BytesIO()
    np.save(f, np.arange(3))
    for raw in (b"", b"texto", f.getvalue()):
        with pytest.raises(ValueError, match="no es un .npz"):
            StereoCalibration(raw)
    with pytest.raises(TypeError, match="load_calibration"):
        StereoCalibration(str(tmp_path))
    with pytest.raises(FileNotFoundError):
        load_calibration(tmp_path / "no_existe.npz")


def test_objects_are_never_unpickled():
    class Trap:
        def __reduce__(self):
            return (pytest.fail, ("se ha ejecutado código del fichero",))

    raw = _bytes(_format2() | {"extra": np.array([Trap()], dtype=object)})
    with pytest.raises(ValueError, match="'extra'"):
        StereoCalibration(raw)


def test_damaged_npz():
    raw = bytearray(_bytes(_format2()))
    raw[raw.index(COV.tobytes()) + 100] ^= 0xFF
    with pytest.raises(ValueError, match="camera_cov"):
        StereoCalibration(bytes(raw))


# --------------------------------------------------------------------------- avisos
def _mirrored():
    p = PARAMS.copy()
    p[21] *= -1
    return p


@pytest.mark.parametrize(
    "contents, message",
    [
        (_format2(_mirrored()), "T_x > 0"),
        (_changed(_format2(), "scale_u_rel", np.asarray(np.nan)), "scale_u_rel es NaN"),
        (_changed(_format2(), "eccentricity_corrected", np.asarray(False)), "eccentricity_corrected"),
    ],
)
def test_single_warning(contents, message):
    with pytest.warns(CalibrationWarning) as record:
        StereoCalibration(_bytes(contents))
    assert len(record) == 1 and re.search(message, str(record[0].message))


def test_warning_points_to_the_caller(tmp_path):
    path = tmp_path / "f1.npz"
    path.write_bytes(_bytes(_format1()))
    with pytest.warns(CalibrationWarning) as record:
        load_calibration(path)
    assert record[0].filename == __file__


# --------------------------------------------------------------------------- escala
def test_scale_formula():
    """D-068, escrita término a término."""
    lam, u = 1.0002, 1.5e-5
    cal = _load(_format2()).with_scale(lam, u, "máquina")
    T = lam * PARAMS[21:]
    np.testing.assert_array_equal(cal.params[:21], PARAMS[:21])
    np.testing.assert_allclose(cal.params[21:], T, rtol=1e-15)
    np.testing.assert_array_equal(cal.cov[:21, :21], COV[:21, :21])
    np.testing.assert_allclose(cal.cov[21:, :21], lam * COV[21:, :21], rtol=1e-14)
    np.testing.assert_allclose(cal.cov[:21, 21:], lam * COV[:21, 21:], rtol=1e-14)
    want = lam**2 * COV[21:, 21:] + u**2 * np.outer(T, T)
    np.testing.assert_allclose(cal.cov[21:, 21:], want, rtol=1e-13)


def test_scale_covariance_by_simulation():
    lam, u, n = 1.0002, 1.5e-5, 200_000
    cal = _load(_format2()).with_scale(lam, u, "máquina")
    rng = np.random.default_rng(3502)
    sd = np.sqrt(np.diag(COV)[FREE])
    w, V = np.linalg.eigh(COV[np.ix_(FREE, FREE)] / np.outer(sd, sd))
    d = np.zeros((n, 24))
    d[:, FREE] = rng.normal(size=(n, FREE.sum())) @ (V * np.sqrt(w)).T * sd
    d[:, 21:] = (lam * (1 + u * rng.normal(size=n)))[:, None] * (PARAMS[21:] + d[:, 21:])
    got, want = np.cov(d.T)[np.ix_(FREE, FREE)], cal.cov[np.ix_(FREE, FREE)]
    s = np.sqrt(np.diag(want))
    np.testing.assert_allclose(np.sqrt(np.diag(got)) / s, 1.0, atol=0.02)
    assert np.abs((got - want) / np.outer(s, s)).max() <= 0.02
    # la incertidumbre de la escala se nota: sin ella, la simulación no encajaría
    assert want[-3, -3] > 1.5 * lam**2 * COV[21, 21]


def test_scale_uncertainty_counts_once():
    cal = _load(_format2())
    T = PARAMS[21:]
    from_file = COV[21:, 21:] + 5e-5**2 * np.outer(T, T)
    np.testing.assert_allclose(cal.cov[21:, 21:], from_file, rtol=1e-13)
    exact = cal.with_scale(1.0, 0.0, "máquina")  # u_λ sustituye a scale_u_rel
    np.testing.assert_array_equal(exact.cov, COV)
    assert (cal.scale_u_rel, exact.scale_u_rel) == (5e-5, 0.0)


def test_unknown_scale_uncertainty_is_not_included():
    with pytest.warns(CalibrationWarning, match="NaN"):
        cal = StereoCalibration(_bytes(_changed(_format2(), "scale_u_rel", np.asarray(np.nan))))
    np.testing.assert_array_equal(cal.cov, COV)
    assert np.isnan(cal.scale_u_rel)


def test_scale_does_not_accumulate():
    cal = _load(_format2())
    once = cal.with_scale(1.001, 1e-5, "máquina")
    twice = cal.with_scale(1.002, 3e-5, "otra").with_scale(1.001, 1e-5, "máquina")
    np.testing.assert_array_equal(twice.params, once.params)
    np.testing.assert_array_equal(twice.cov, once.cov)
    assert cal.scale is None and once.raw == cal.raw and once.sha256 == cal.sha256
    np.testing.assert_array_equal(once.original_params, PARAMS)
    np.testing.assert_array_equal(once.original_cov, COV)


def test_scale_rejects_bad_arguments():
    cal = _load(_format2())
    for factor in (0.0, -1.0, np.nan, np.inf):
        with pytest.raises(ValueError, match="factor"):
            cal.with_scale(factor, 1e-5, "máquina")
    for u in (-1e-5, 15.0, np.nan):
        with pytest.raises(ValueError, match="u_rel"):
            cal.with_scale(1.0, u, "máquina")
    with pytest.raises(ValueError, match="source"):
        cal.with_scale(1.0, 1e-5, " ")
    with pytest.warns(CalibrationWarning, match="unidades"):
        cal.with_scale(1.02, 1e-5, "máquina")


# --------------------------------------------------------------------------- proyecto .rdic.h5
def _dump(f):
    """Contenido completo del HDF5: atributos y datos."""
    out = {}

    def visit(name, node):
        out[name] = (dict(node.attrs), node[()].tobytes() if hasattr(node, "shape") else None)

    f.visititems(visit)
    return repr(sorted(out.items()))


@pytest.mark.parametrize("scale", [None, (1.0002, 1.5e-5, "centro de mecanizado")])
def test_project_round_trip(tmp_path, scale):
    cal = _load(_format2())
    if scale:
        cal = cal.with_scale(*scale)
    path = tmp_path / "a.rdic.h5"
    with Project.create(path) as p:
        assert p.calibration() is None
        p.set_calibration(cal)
    with Project.open(path) as p:
        back = p.calibration()
        g = p.f["calibration/stereo"]
        assert dict(g.attrs).items() >= {
            "sha256": cal.sha256,
            "format_version": 2,
            "richelieu_version": "2.5.0",
            "image_set_sha256": SHA,
        }.items()
        assert ("scale_factor" in g.attrs) == bool(scale)
        assert '"software_version"' in g.attrs["provenance"]
    assert back.raw == cal.raw and back.sha256 == cal.sha256 and back.scale == cal.scale
    for k, v in cal.data.items():
        assert back.data[k].dtype == v.dtype and back.data[k].tobytes() == v.tobytes()
    assert back.params.tobytes() == cal.params.tobytes()
    assert back.cov.tobytes() == cal.cov.tobytes()


def test_project_does_not_store_the_file_name(tmp_path):
    source = tmp_path / "cliente_confidencial.npz"
    source.write_bytes(_bytes(_format2()))
    with Project.create(tmp_path / "a.rdic.h5") as p:
        p.set_calibration(load_calibration(source))
    assert b"confidencial" not in (tmp_path / "a.rdic.h5").read_bytes()


def test_project_detects_an_altered_calibration(tmp_path):
    with Project.create(tmp_path / "a.rdic.h5") as p:
        p.set_calibration(_load(_format2()))
        ds = p.f["calibration/stereo/npz"]
        # una clave que el lector no usa: solo la huella puede verlo
        i = ds[()].tobytes().index(b"stereo_rms")
        ds[i] = ds[i] ^ 1
        with pytest.raises(ValueError, match="alterada"):
            p.calibration()


def test_project_replaces_only_on_request(tmp_path):
    cal = _load(_format2())
    other = cal.with_scale(1.0001, 1e-5, "máquina")
    with Project.create(tmp_path / "a.rdic.h5") as p:
        p.set_calibration(other)
        before = _dump(p.f)
        with pytest.raises(ValueError, match="overwrite"):
            p.set_calibration(cal)
        with pytest.raises(TypeError, match="StereoCalibration"):
            p.set_calibration(cal.raw, overwrite=True)
        assert _dump(p.f) == before
        p.set_calibration(cal, overwrite=True)
        assert p.calibration().scale is None  # no queda nada de la anterior
        assert list(p.f["calibration"]) == ["stereo"]


@pytest.mark.parametrize("previous", [False, True])
@pytest.mark.parametrize("where", ["_dataset", "_provenance"])
def test_failed_write_leaves_the_project_as_it_was(tmp_path, monkeypatch, previous, where):
    cal = _load(_format2())
    with Project.create(tmp_path / "a.rdic.h5") as p:
        if previous:
            p.set_calibration(cal.with_scale(1.0001, 1e-5, "máquina"))
        before = _dump(p.f)

        def fail(*args):
            raise OSError("disco lleno")

        monkeypatch.setattr(project_module, where, fail)
        with pytest.raises(OSError, match="disco lleno"):
            p.set_calibration(cal, overwrite=True)
        assert _dump(p.f) == before


@pytest.mark.parametrize("version", ["0.1", "0.2"])
def test_older_projects(tmp_path, version):
    """Se abren, admiten una calibración y conservan su versión y su contenido (D-049, D-076)."""
    path = tmp_path / "viejo.rdic.h5"
    frame = np.arange(64, dtype=np.uint16).reshape(8, 8)
    with Project.create(path) as p:
        p.add_camera("cam0")
        p.append_frames("cam0", frame)
        p.f.attrs["format_version"] = version
    with Project.open(path) as p:
        assert p.calibration() is None
    with Project.open(path, "r+") as p:
        p.set_calibration(_load(_format2()))
    with Project.open(path) as p:
        assert p.f.attrs["format_version"] == version
        np.testing.assert_array_equal(p.frame("cam0", 0), frame)
        np.testing.assert_array_equal(p.calibration().params, PARAMS)


# --------------------------------------------------------------------------- ficheros reales
FOLDER = datos.carpeta_datos() / "calibracion"
REAL_V1 = FOLDER / "tablero_f12_v241.npz"  # formato 1, richelieu_calibration 2.4.1
REAL_V0 = FOLDER / "tablero_f12_v230.npz"  # sin format_version, 2.3.0
REAL_V1_SHA256 = "cb3b2ac173df05a3fc476fc63714ba8ea397907acd842f59d4571a8ba15357f9"
REAL_V0_SHA256 = "119f653536a3c2cfe0dc7b1f757957391cc5ffa04be536faf0c02d7e2b5726da"
needs_data = pytest.mark.skipif(
    not (REAL_V1.is_file() and REAL_V0.is_file()), reason="sin calibraciones reales (datasets/calibracion/)"
)


@pytest.mark.data
@needs_data
def test_real_format_1(tmp_path):
    with pytest.warns(CalibrationWarning) as record:
        cal = load_calibration(REAL_V1)
    assert len(record) == 1 and "sin covarianza" in str(record[0].message)
    assert cal.sha256 == REAL_V1_SHA256
    assert (cal.image_size, str(cal.data["richelieu_version"])) == ((2448, 2048), "2.4.1")

    # C-1: la proyección propia coincide con OpenCV, con las matrices del fichero
    rng = np.random.default_rng(3503)
    p = cal.params
    x1 = rng.uniform([200, 200], [2248, 1848], (500, 2))
    ray = np.c_[(x1 - p[2:4]) / p[:2], np.ones(500)]
    X = ray * rng.uniform(1500, 3000, (500, 1))
    d = cal.data
    for q, pose, K, dist, R, T in [
        (p[:9], (np.zeros(3), np.zeros(3)), d["mtx1"], d["dist1"], np.eye(3), np.zeros(3)),
        (p[9:18], (p[18:21], p[21:]), d["mtx2"], d["dist2"], d["R"], d["T"]),
    ]:
        want = cv2.projectPoints(X, cv2.Rodrigues(R)[0], T.copy(), K.copy(), dist.copy())[0][:, 0]
        assert np.abs(project_ref(X, q, *pose) - want).max() <= 1e-9

    with Project.create(tmp_path / "a.rdic.h5") as proj:
        proj.set_calibration(cal)
        with pytest.warns(CalibrationWarning, match="sin covarianza"):
            assert proj.calibration().raw == REAL_V1.read_bytes()


@pytest.mark.data
@needs_data
def test_real_file_without_version():
    assert hashlib.sha256(REAL_V0.read_bytes()).hexdigest() == REAL_V0_SHA256
    with pytest.raises(ValueError, match="falta format_version"):
        load_calibration(REAL_V0)
