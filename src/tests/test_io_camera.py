"""Lectura de los TIFF Mono16 de la cámara y huella independiente del orden de bytes (T-30, D-063, D-064)."""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest
import tifffile

from richelieu_dic.io import image_sha256, load_camera_tiff

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import datos

REAL = datos.carpeta_datos() / "camara" / "example_mo16.tiff"
REAL_SHA256 = "c3aa3a806b94477ea986fd8fb7292de8c60ceaa99caf7aacd8d5ad3c7bfd154d"


def _valores():
    """Imagen de 12 bit con todos los niveles, incluidos 0 y 4095."""
    v = np.arange(4096, dtype=np.uint16)
    return np.random.default_rng(30).permutation(v).reshape(32, 128)


def _escribir(path, image, byteorder=">", compression="lzw", **kwargs):
    kwargs.setdefault("photometric", "minisblack")
    tifffile.imwrite(path, image, byteorder=byteorder, compression=compression, metadata=None, **kwargs)
    return path


# --- Criterio 2: sintéticos -------------------------------------------------------------------


@pytest.mark.parametrize("compression", ["lzw", None])
@pytest.mark.parametrize("byteorder", [">", "<"])
def test_lectura_exacta(tmp_path, byteorder, compression):
    v = _valores()
    f = _escribir(tmp_path / "a.tiff", v << 4, byteorder, compression)
    antes = f.read_bytes()
    assert antes[:2] == (b"MM" if byteorder == ">" else b"II")  # el fichero es lo que dice el caso
    img, meta = load_camera_tiff(f)
    assert img.dtype.str == "<u2" and img.flags.c_contiguous
    assert np.array_equal(img, v)
    assert image_sha256(img) == image_sha256(v)
    assert meta == {
        "compression": "LZW" if compression else "NONE",
        "byteorder": "big-endian" if byteorder == ">" else "little-endian",
        "pixel_format": "Mono16",
        "bit_shift": 4,
        "bit_depth": 12,
        "file_sha256": hashlib.sha256(antes).hexdigest(),
    }
    assert f.read_bytes() == antes  # el dato bruto no se toca


@pytest.mark.parametrize("shift", [0, 1, 2, 3, np.int64(4)])
def test_otros_desplazamientos(tmp_path, shift):
    v = _valores()
    img, meta = load_camera_tiff(_escribir(tmp_path / "a.tiff", v << int(shift)), bit_shift=shift)
    assert np.array_equal(img, v)
    assert meta["bit_shift"] == int(shift) and type(meta["bit_shift"]) is int


# --- Criterio 3: errores ----------------------------------------------------------------------


@pytest.mark.parametrize("bit", [0, 1, 2, 3])
def test_bits_bajos(tmp_path, bit):
    a = _valores() << 4
    a[3, 5] |= 1 << bit
    a[20, 100] |= 1 << bit
    with pytest.raises(ValueError, match=r"\b2 píxeles con los 4 bits bajos"):
        load_camera_tiff(_escribir(tmp_path / "a.tiff", a))


def test_valor_que_no_cabe_en_12_bit(tmp_path):
    a = np.full((8, 8), 4095, np.uint16)
    a[2, 2] = 4096
    with pytest.raises(ValueError, match=r"\b1 píxeles no caben en 12 bit"):
        load_camera_tiff(_escribir(tmp_path / "a.tiff", a), bit_shift=0)


def test_varias_paginas(tmp_path):
    a = np.zeros((2, 16, 16), np.uint16)
    with pytest.raises(ValueError, match="una página; tiene 2"):
        load_camera_tiff(_escribir(tmp_path / "a.tiff", a))


@pytest.mark.parametrize("planar", ["contig", "separate"])
def test_rgb(tmp_path, planar):
    a = np.zeros((16, 16, 3) if planar == "contig" else (3, 16, 16), np.uint16)
    f = _escribir(tmp_path / "a.tiff", a, photometric="rgb", planarconfig=planar)
    with pytest.raises(ValueError, match="una muestra por píxel"):
        load_camera_tiff(f)


def test_dos_muestras(tmp_path):
    f = _escribir(tmp_path / "a.tiff", np.zeros((16, 16, 2), np.uint16), planarconfig="contig")
    with pytest.raises(ValueError, match="una muestra por píxel"):
        load_camera_tiff(f)


@pytest.mark.parametrize("shift", [-1, 5, 4.0, True, None])
def test_bit_shift_no_valido(tmp_path, shift):
    f = _escribir(tmp_path / "a.tiff", _valores() << 4)
    with pytest.raises(ValueError, match="bit_shift"):
        load_camera_tiff(f, bit_shift=shift)


@pytest.mark.parametrize("dtype", [np.uint8, np.int16, np.float32])
def test_tipo_no_valido(tmp_path, dtype):
    with pytest.raises(TypeError, match="uint16"):
        load_camera_tiff(_escribir(tmp_path / "a.tiff", np.zeros((16, 16), dtype), compression=None))


# --- Criterio 4: huella -----------------------------------------------------------------------


def test_huella_independiente_del_orden_de_bytes():
    a = _valores()
    assert image_sha256(a.astype(">u2")) == image_sha256(a)
    assert image_sha256(a.byteswap()) != image_sha256(a)  # otros valores


def test_huella_registrada():
    """Valor calculado con la versión anterior a la T-30: las huellas ya guardadas siguen valiendo."""
    a = np.arange(12, dtype="<u2").reshape(3, 4)
    esperada = hashlib.sha256(b"<u2(3, 4)" + bytes(b for i in range(12) for b in (i, 0))).hexdigest()
    assert image_sha256(a) == esperada == "713b92d7b1cd2056aaed0f237ece5625b0d264ff7d68c9754561c2e65151fef6"


# --- Criterio 1: fichero real -----------------------------------------------------------------


@pytest.mark.data
@pytest.mark.skipif(not REAL.is_file(), reason="sin el TIFF de la cámara (datasets/camara/ o RDIC_DATASETS)")
def test_fichero_real():
    image = pytest.importorskip("PIL.Image")  # llega con matplotlib (extra dev)
    img, meta = load_camera_tiff(REAL)
    assert img.shape == (4504, 4504) and img.dtype.str == "<u2"
    assert (img.min(), img.max(), len(np.unique(img))) == (416, 4094, 3593)
    assert img.mean() == pytest.approx(2219.0436311890912, abs=1e-9)
    assert (meta["compression"], meta["byteorder"]) == ("LZW", "big-endian")
    assert meta["file_sha256"] == REAL_SHA256
    with image.open(REAL) as im:
        assert np.array_equal(img, np.asarray(im).astype(np.uint16) >> 4)
