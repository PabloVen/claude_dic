"""Imágenes TIFF sin pérdidas (propias y de la cámara) y huella SHA-256 de una imagen."""

from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path

import numpy as np
import tifffile

CAMERA_BIT_DEPTH = 12  # bits útiles de la DMK 38UX541 (D-063)


def save_tiff(path: str | Path, image: np.ndarray, metadata: dict | None = None) -> None:
    """Guarda una imagen uint16 como TIFF sin compresión con pérdidas.

    Los metadatos van en ImageDescription como JSON (ASCII; los acentos se escapan).
    """
    image = np.asarray(image)
    if image.dtype != np.uint16:
        raise TypeError("se esperaba uint16")
    tifffile.imwrite(
        Path(path),
        image,
        photometric="minisblack",
        compression="zlib",
        description=json.dumps(metadata or {}, ensure_ascii=True),
        metadata=None,
    )


def load_tiff(path: str | Path) -> tuple[np.ndarray, dict]:
    """Lee la primera página de un TIFF tal cual, con los metadatos de ``save_tiff``.

    No normaliza: un TIFF de la cámara saldría en 0–65 520. Para esos, ``load_camera_tiff``.
    """
    with tifffile.TiffFile(Path(path)) as tf:
        page = tf.pages[0]
        img = page.asarray()
        desc = page.description
    try:
        meta = json.loads(desc) if desc else {}
    except json.JSONDecodeError:
        meta = {"description": desc}
    return img, meta


def load_camera_tiff(path: str | Path, bit_shift: int = 4) -> tuple[np.ndarray, dict]:
    """Lee un TIFF Mono16 de la cámara y lo normaliza a 12 bit, 0–4095 (D-063, D-064).

    La cámara guarda los 12 bit útiles en los bits altos, con LZW y en big-endian. Se comprueba que los
    ``bit_shift`` bits bajos valen 0 en todos los píxeles y se desplazan a la derecha, sin perder información.
    El fichero no se modifica.

    Devuelve ``(imagen, meta)``: la imagen es ``<u2``, contigua en orden C, y ``meta`` tiene ``compression`` (nombre
    de la etiqueta TIFF, p. ej. ``"LZW"``), ``byteorder`` (``"big-endian"`` o ``"little-endian"``),
    ``pixel_format``, ``bit_shift``, ``bit_depth`` y ``file_sha256``, la huella de los bytes del fichero.

    ``bit_shift``: entero de 0 a 4. Da ``TypeError`` si los píxeles no son uint16, y ``ValueError`` si el fichero
    no tiene una sola página con una muestra por píxel, si hay bits bajos distintos de 0 o si algún valor no cabe
    en 12 bit.
    """
    if isinstance(bit_shift, bool) or not isinstance(bit_shift, (int, np.integer)) or not 0 <= bit_shift <= 4:
        raise ValueError(f"bit_shift debe ser un entero en [0, 4]; es {bit_shift!r}")
    shift = int(bit_shift)
    path = Path(path)
    data = path.read_bytes()  # la imagen y la huella salen de los mismos bytes
    with tifffile.TiffFile(io.BytesIO(data)) as tf:
        if len(tf.pages) != 1:
            raise ValueError(f"{path.name}: se esperaba una página; tiene {len(tf.pages)}")
        page = tf.pages[0]
        if page.samplesperpixel != 1 or len(page.shape) != 2:
            raise ValueError(
                f"{path.name}: se esperaba una imagen 2D con una muestra por píxel; "
                f"tiene forma {page.shape} y {page.samplesperpixel} muestras"
            )
        if page.dtype != np.uint16:
            raise TypeError(f"{path.name}: se esperaba uint16; es {page.dtype}")
        raw = np.ascontiguousarray(page.asarray(), dtype="<u2")
        compression = page.compression.name
        byteorder = "big-endian" if tf.byteorder == ">" else "little-endian"
    n_low = int(np.count_nonzero(raw & ((1 << shift) - 1)))
    if n_low:
        raise ValueError(
            f"{path.name}: {n_low} píxeles con los {shift} bits bajos distintos de 0; "
            f"no es Mono16 con los {CAMERA_BIT_DEPTH} bit en los bits altos"
        )
    image = (raw >> shift).astype("<u2", copy=False)
    n_high = int(np.count_nonzero(image >= 1 << CAMERA_BIT_DEPTH))
    if n_high:
        raise ValueError(
            f"{path.name}: {n_high} píxeles no caben en {CAMERA_BIT_DEPTH} bit con bit_shift = {shift}"
        )
    meta = {
        "compression": compression,
        "byteorder": byteorder,
        "pixel_format": "Mono16",
        "bit_shift": shift,
        "bit_depth": CAMERA_BIT_DEPTH,
        "file_sha256": hashlib.sha256(data).hexdigest(),
    }
    return image, meta


def image_sha256(image: np.ndarray) -> str:
    """Huella SHA-256 (hexadecimal) de una imagen: ``dtype.str``, forma y bytes en orden C (D-049).

    Los bytes se toman en little-endian, así que la huella no depende del orden de bytes del array (D-064).
    Dos arrays con los mismos bytes pero otra forma u otro tipo dan huellas distintas.
    """
    a = np.asarray(image)
    a = np.ascontiguousarray(a, dtype=a.dtype.newbyteorder("<"))
    h = hashlib.sha256()
    h.update(f"{a.dtype.str}{a.shape}".encode())
    h.update(a.tobytes())
    return h.hexdigest()
