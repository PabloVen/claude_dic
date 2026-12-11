"""Exportación de imágenes a TIFF sin pérdidas, con metadatos en JSON, y huella SHA-256 de una imagen."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import tifffile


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
    with tifffile.TiffFile(Path(path)) as tf:
        page = tf.pages[0]
        img = page.asarray()
        desc = page.description
    try:
        meta = json.loads(desc) if desc else {}
    except json.JSONDecodeError:
        meta = {"description": desc}
    return img, meta


def image_sha256(image: np.ndarray) -> str:
    """Huella SHA-256 (hexadecimal) de una imagen: ``dtype.str``, forma y bytes en orden C (D-049).

    Dos arrays con los mismos bytes pero otra forma u otro tipo dan huellas distintas.
    """
    a = np.ascontiguousarray(image)
    h = hashlib.sha256()
    h.update(f"{a.dtype.str}{a.shape}".encode())
    h.update(a.tobytes())
    return h.hexdigest()
