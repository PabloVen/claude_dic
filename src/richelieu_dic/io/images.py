"""Exportación de imágenes a TIFF sin pérdidas, con metadatos en JSON."""

from __future__ import annotations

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
        Path(path), image, photometric="minisblack", compression="zlib",
        description=json.dumps(metadata or {}, ensure_ascii=True), metadata=None,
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
