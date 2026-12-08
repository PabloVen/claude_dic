"""Formato de proyecto HDF5 (versión 0.1). Esquema en docs/formato_proyecto.md.

Un proyecto es un único fichero ``.rdic.h5`` con imágenes, señales, calibración,
verdad de referencia (si es sintético) y resultados. Toda escritura de resultados guarda
la versión del software y los parámetros usados (requisito R-D4 de trazabilidad).
"""

from __future__ import annotations

import json
import platform
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from .. import __version__

FORMAT_NAME = "richelieu_dic"
FORMAT_VERSION = "0.1"


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _require_h5py():
    try:
        import h5py
    except ImportError as e:  # pragma: no cover
        raise ImportError("el formato de proyecto necesita h5py (pip install h5py)") from e
    return h5py


def _provenance() -> dict:
    return {
        "software": FORMAT_NAME,
        "software_version": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "created_utc": _now(),
    }


class Project:
    """Proyecto abierto. Usar como gestor de contexto::

        with Project.create("ensayo.rdic.h5", description="Tracción Al 6061") as p:
            p.add_camera("cam0", model="DMK 38UX541", bit_depth=12, pixel_size_um=2.74)
            p.append_frames("cam0", frames, timestamps=t)
    """

    def __init__(self, h5file):
        self.f = h5file

    # -- apertura -----------------------------------------------------------------------
    @classmethod
    def create(cls, path: str | Path, description: str = "", overwrite: bool = False) -> "Project":
        h5py = _require_h5py()
        path = Path(path)
        if path.exists() and not overwrite:
            raise FileExistsError(path)
        f = h5py.File(path, "w")
        f.attrs["format"] = FORMAT_NAME
        f.attrs["format_version"] = FORMAT_VERSION
        f.attrs["description"] = description
        f.attrs["provenance"] = json.dumps(_provenance())
        for g in ("cameras", "images", "signals", "calibration", "ground_truth", "results"):
            f.create_group(g)
        return cls(f)

    @classmethod
    def open(cls, path: str | Path, mode: str = "r") -> "Project":
        h5py = _require_h5py()
        f = h5py.File(Path(path), mode)
        if f.attrs.get("format") != FORMAT_NAME:
            f.close()
            raise ValueError(f"{path} no es un proyecto {FORMAT_NAME}")
        major = str(f.attrs["format_version"]).split(".")[0]
        if major != FORMAT_VERSION.split(".")[0]:
            f.close()
            raise ValueError(f"versión de formato incompatible: {f.attrs['format_version']}")
        return cls(f)

    def close(self):
        self.f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    # -- cámaras e imágenes --------------------------------------------------------------
    def add_camera(self, name: str, **attrs) -> None:
        g = self.f["cameras"].create_group(name)
        for k, v in attrs.items():
            g.attrs[k] = v

    def append_frames(self, camera: str, frames, timestamps=None) -> None:
        """Añade imágenes (N, H, W) o (H, W) uint16 sin pérdidas a /images/<camera>.

        ``timestamps``: ``None`` (se guarda NaN) o un array de forma ``(N,)`` convertible a
        ``float64``. Todas las entradas se validan antes de tocar el fichero: si algo no cuadra
        se lanza la excepción y el proyecto queda como estaba (D-024).
        """
        if camera not in self.f["cameras"]:
            raise KeyError(f"cámara no registrada: {camera}")
        frames = np.asarray(frames)
        if frames.ndim == 2:
            frames = frames[None]
        if frames.ndim != 3:
            raise ValueError(f"las imágenes deben ser (N, H, W) o (H, W); forma recibida {frames.shape}")
        if frames.dtype != np.uint16:
            raise TypeError("las imágenes se guardan como uint16 (R-D1)")
        n, h, w = frames.shape
        if timestamps is None:
            ts_new = np.full(n, np.nan)
        else:
            try:
                ts_new = np.asarray(timestamps, dtype=np.float64)
            except (TypeError, ValueError) as e:
                raise ValueError("timestamps debe ser convertible a float64") from e
            if ts_new.shape != (n,):
                raise ValueError(f"timestamps debe tener forma ({n},); forma recibida {ts_new.shape}")
        g = self.f["images"]
        if camera in g and g[camera].shape[1:] != (h, w):
            raise ValueError("tamaño de imagen distinto al de la serie existente")
        if camera not in g:
            g.create_dataset(
                camera, shape=(0, h, w), maxshape=(None, h, w), dtype=np.uint16,
                chunks=(1, h, w), compression="gzip", compression_opts=4, shuffle=True,
            )
            g.create_dataset(f"{camera}_timestamps", shape=(0,), maxshape=(None,), dtype=np.float64)
        ds = g[camera]
        k = ds.shape[0]
        ds.resize(k + n, axis=0)
        ds[k:] = frames
        ts = g[f"{camera}_timestamps"]
        ts.resize(k + n, axis=0)
        ts[k:] = ts_new

    def n_frames(self, camera: str) -> int:
        return int(self.f["images"][camera].shape[0]) if camera in self.f["images"] else 0

    def frame(self, camera: str, index: int) -> np.ndarray:
        return self.f["images"][camera][index]

    # -- señales de la máquina ------------------------------------------------------------
    def set_signal(self, name: str, values, unit: str, time=None) -> None:
        g = self.f["signals"]
        if name in g:
            del g[name]
        ds = g.create_dataset(name, data=np.asarray(values, dtype=np.float64))
        ds.attrs["unit"] = unit
        if time is not None:
            ds.attrs["time_dataset"] = f"{name}_time"
            if f"{name}_time" in g:
                del g[f"{name}_time"]
            g.create_dataset(f"{name}_time", data=np.asarray(time, dtype=np.float64))

    # -- verdad de referencia (imágenes sintéticas) ------------------------------------------
    def set_ground_truth(self, frame_index: int, deformation: dict, generator: dict) -> None:
        g = self.f["ground_truth"].require_group(f"frame_{frame_index:05d}")
        g.attrs["deformation"] = json.dumps(deformation)
        g.attrs["generator"] = json.dumps(generator)

    def ground_truth(self, frame_index: int) -> tuple[dict, dict]:
        g = self.f["ground_truth"][f"frame_{frame_index:05d}"]
        return json.loads(g.attrs["deformation"]), json.loads(g.attrs["generator"])

    # -- resultados --------------------------------------------------------------------------
    def new_result(self, kind: str, parameters: dict, inputs: dict | None = None):
        """Crea /results/<kind>_<nnn> con parámetros, entradas y procedencia. Devuelve el grupo.

        El índice es el mayor de los ``<kind>_<nnn>`` existentes más 1 (0 si no hay ninguno), así
        que borrar un resultado no hace repetir un nombre. Los nombres que no siguen el patrón
        se ignoran.
        """
        g = self.f["results"]
        pattern = re.compile(re.escape(kind) + r"_(\d{3,})")
        indices = [int(m.group(1)) for k in g if (m := pattern.fullmatch(k))]
        n = max(indices) + 1 if indices else 0
        r = g.create_group(f"{kind}_{n:03d}")
        r.attrs["kind"] = kind
        r.attrs["parameters"] = json.dumps(parameters, sort_keys=True)
        r.attrs["inputs"] = json.dumps(inputs or {}, sort_keys=True)
        r.attrs["provenance"] = json.dumps(_provenance())
        return r
