"""Formato de proyecto HDF5 (versión 0.3; abre también la 0.1 y la 0.2). Esquema en docs/formato_proyecto.md.

Un proyecto es un único fichero ``.rdic.h5`` con imágenes, señales, calibración,
verdad de referencia (si es sintético) y resultados. Toda escritura de resultados guarda
la versión del software y los parámetros usados (requisito R-D4 de trazabilidad).

La 0.2 (D-034, D-049) añade los resultados 2D como datasets en ``/results/dic2d_NNN`` y el patrón de
speckle completo en ``/ground_truth/pattern``. La 0.3 (D-073, D-076) añade la calibración estéreo en
``/calibration/stereo``. Las dos son aditivas: un fichero anterior las admite y conserva su atributo
``format_version``.
"""

from __future__ import annotations

import hashlib
import json
import platform
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from .. import __version__, core
from ..stereo.calibration import StereoCalibration
from ..synthetic.speckle import SpecklePattern
from .images import image_sha256

FORMAT_NAME = "richelieu_dic"
FORMAT_VERSION = "0.3"

# Parámetros que todo resultado 2D debe guardar con su valor efectivo (C-9, D-049); se admiten más.
DIC2D_PARAMETERS = ("subset", "step", "order", "degree", "tol", "max_iter", "zncc_min", "grid_origin")
MAX_STATUS = 7  # códigos de estado de A.7
_SHA256 = re.compile(r"[0-9a-f]{64}")
_COMPRESSION = {"compression": "gzip", "compression_opts": 4, "shuffle": True}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _require_h5py():
    try:
        import h5py
    except ImportError as e:  # pragma: no cover
        raise ImportError("el formato de proyecto necesita h5py (pip install h5py)") from e
    return h5py


def _provenance() -> dict:
    """Procedencia: versiones del proceso que guarda y si tiene el núcleo C++ o la referencia NumPy (D-060)."""
    import cv2
    import scipy

    return {
        "software": FORMAT_NAME,
        "software_version": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "opencv": cv2.__version__,
        "core": f"cpp {core._core.version()}" if core.HAVE_CORE else "numpy",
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
    def create(cls, path: str | Path, description: str = "", overwrite: bool = False) -> Project:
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
    def open(cls, path: str | Path, mode: str = "r") -> Project:
        h5py = _require_h5py()
        f = h5py.File(Path(path), mode)
        if f.attrs.get("format") != FORMAT_NAME:
            f.close()
            raise ValueError(f"{path} no es un proyecto {FORMAT_NAME}")
        version = str(f.attrs["format_version"])
        if version.split(".")[0] != FORMAT_VERSION.split(".")[0]:
            f.close()
            raise ValueError(f"versión de formato incompatible: {version}")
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
                camera,
                shape=(0, h, w),
                maxshape=(None, h, w),
                dtype=np.uint16,
                chunks=(1, h, w),
                compression="gzip",
                compression_opts=4,
                shuffle=True,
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

    # -- patrón de speckle (formato 0.2) ------------------------------------------------------
    def set_pattern(self, pattern: SpecklePattern, overwrite: bool = False) -> None:
        """Guarda el patrón completo en /ground_truth/pattern (datasets; D-034, D-049).

        ``ValueError`` si ya hay un patrón y no ``overwrite``. El patrón nuevo se escribe en un grupo
        temporal y solo después sustituye al anterior: si algo falla, el fichero queda como estaba.
        """
        pat = SpecklePattern.from_dict(  # valida y copia a float64
            {
                "centers": pattern.centers,
                "sigmas": pattern.sigmas,
                "amplitudes": pattern.amplitudes,
                "domain": pattern.domain,
                "i_white": pattern.i_white,
                "i_black": pattern.i_black,
            }
        )
        gt = self.f.require_group("ground_truth")
        if "pattern" in gt and not overwrite:
            raise ValueError("el proyecto ya tiene un patrón (use overwrite=True)")
        tmp = "_pattern_nuevo"
        if tmp in gt:
            del gt[tmp]
        g = gt.create_group(tmp)
        try:
            _dataset(g, "centers", pat.centers)
            _dataset(g, "sigmas", pat.sigmas)
            _dataset(g, "amplitudes", pat.amplitudes)
            g.attrs["domain"] = np.asarray(pat.domain, dtype=np.float64)
            g.attrs["i_white"] = float(pat.i_white)
            g.attrs["i_black"] = float(pat.i_black)
        except BaseException:
            del gt[tmp]
            raise
        if "pattern" in gt:
            del gt["pattern"]
        gt.move(tmp, "pattern")

    def pattern(self) -> SpecklePattern | None:
        """Patrón guardado con ``set_pattern`` o ``None`` si no hay."""
        gt = self.f.get("ground_truth")
        if gt is None or "pattern" not in gt:
            return None
        g = gt["pattern"]
        return SpecklePattern.from_dict(
            {
                "centers": g["centers"][()],
                "sigmas": g["sigmas"][()],
                "amplitudes": g["amplitudes"][()],
                "domain": g.attrs["domain"],
                "i_white": g.attrs["i_white"],
                "i_black": g.attrs["i_black"],
            }
        )

    # -- calibración estéreo (formato 0.3) ------------------------------------------------------
    def set_calibration(self, calibration: StereoCalibration, overwrite: bool = False) -> None:
        """Guarda la calibración en /calibration/stereo: los bytes del ``.npz``, su huella y la escala (D-076).

        ``ValueError`` si ya hay una y no ``overwrite``. La nueva se escribe en un grupo temporal y solo
        después sustituye a la anterior: si algo falla, el fichero queda como estaba.
        """
        if not isinstance(calibration, StereoCalibration):
            raise TypeError("calibration debe ser una StereoCalibration (stereo.load_calibration)")
        parent = self.f.require_group("calibration")
        if "stereo" in parent and not overwrite:
            raise ValueError("el proyecto ya tiene una calibración (use overwrite=True)")
        tmp = "_stereo_nueva"
        if tmp in parent:
            del parent[tmp]
        g = parent.create_group(tmp)
        try:
            _dataset(g, "npz", np.frombuffer(calibration.raw, dtype=np.uint8))
            g.attrs["sha256"] = calibration.sha256
            g.attrs["format_version"] = calibration.format_version
            for k in ("richelieu_version", "image_set_sha256"):
                g.attrs[k] = str(calibration.data[k])
            if calibration.scale is not None:
                g.attrs["scale_factor"] = calibration.scale.factor
                g.attrs["scale_u_rel"] = calibration.scale.u_rel
                g.attrs["scale_source"] = calibration.scale.source
            g.attrs["provenance"] = json.dumps(_provenance())
        except BaseException:
            del parent[tmp]
            raise
        if "stereo" in parent:
            del parent["stereo"]
        parent.move(tmp, "stereo")

    def calibration(self) -> StereoCalibration | None:
        """Calibración guardada con ``set_calibration``, con su escala, o ``None`` si no hay.

        Se valida como al leer el ``.npz``, con los mismos avisos. ``ValueError`` si la huella no coincide.
        """
        parent = self.f.get("calibration")
        if parent is None or "stereo" not in parent:
            return None
        g = parent["stereo"]
        raw = g["npz"][()].tobytes()
        if hashlib.sha256(raw).hexdigest() != g.attrs["sha256"]:
            raise ValueError("la calibración guardada está alterada: su huella SHA-256 no coincide")
        cal = StereoCalibration(raw)
        if "scale_factor" in g.attrs:
            cal = cal.with_scale(*(g.attrs[k] for k in ("scale_factor", "scale_u_rel", "scale_source")))
        return cal

    # -- resultados --------------------------------------------------------------------------
    def _next_result_name(self, kind: str) -> str:
        g = self.f["results"]
        pattern = re.compile(re.escape(kind) + r"_(\d{3,})")
        indices = [int(m.group(1)) for k in g if (m := pattern.fullmatch(k))]
        n = max(indices) + 1 if indices else 0
        return f"{kind}_{n:03d}"

    def new_result(self, kind: str, parameters: dict, inputs: dict | None = None):
        """Crea /results/<kind>_<nnn> con parámetros, entradas y procedencia. Devuelve el grupo.

        El índice es el mayor de los ``<kind>_<nnn>`` existentes más 1 (0 si no hay ninguno), así
        que borrar un resultado no hace repetir un nombre. Los nombres que no siguen el patrón
        se ignoran. Los atributos se serializan antes de crear el grupo: si ``parameters`` o
        ``inputs`` no son serializables en JSON, se lanza ``TypeError`` y no se crea nada.
        """
        attrs = {
            "kind": kind,
            "parameters": json.dumps(parameters, sort_keys=True),
            "inputs": json.dumps(inputs or {}, sort_keys=True),
            "provenance": json.dumps(_provenance()),
        }
        r = self.f["results"].create_group(self._next_result_name(kind))
        for k, v in attrs.items():
            r.attrs[k] = v
        return r

    def results(self, kind: str | None = None) -> list[str]:
        """Nombres de los resultados (de un ``kind`` si se da), ordenados."""
        g = self.f["results"]
        return sorted(k for k in g if kind is None or g[k].attrs.get("kind") == kind)

    def frame_sha256(self, camera: str, index: int) -> str:
        """Huella ``image_sha256`` de la imagen ``index`` de ``camera``."""
        return image_sha256(self.frame(camera, index))

    def add_dic2d_result(
        self,
        *,
        x,
        y,
        p,
        znssd,
        iterations,
        status,
        sigma_formal,
        grid_shape,
        parameters: dict,
        inputs: dict,
        roi=None,
    ) -> str:
        """Guarda un resultado 2D en /results/dic2d_NNN (Anexo A.8, D-034, D-049). Devuelve el nombre.

        Todo se valida antes de escribir y, si una escritura de HDF5 falla a medias, se borra el grupo:
        tras una excepción el fichero queda como estaba. Ver ``docs/api.md`` §4.2.
        """
        data = _validate_dic2d(x, y, p, znssd, iterations, status, sigma_formal, grid_shape, parameters, roi)
        inp = self._validate_inputs(inputs)
        try:
            params_json = json.dumps(parameters, sort_keys=True)
        except (TypeError, ValueError) as e:
            raise ValueError(f"parameters no es serializable en JSON: {e}") from e
        attrs = {
            "kind": "dic2d",
            "parameters": params_json,
            "inputs": json.dumps(inp, sort_keys=True),
            "provenance": json.dumps(_provenance()),
        }
        name = self._next_result_name("dic2d")
        results = self.f["results"]
        g = results.create_group(name)
        try:
            for k, v in attrs.items():
                g.attrs[k] = v
            g.attrs["grid_shape"] = np.asarray(data.pop("grid_shape"), dtype=np.int64)
            for k, v in data.items():
                if v is not None:
                    _dataset(g, k, v)
        except BaseException:
            del results[name]
            raise
        return name

    def dic2d_result(self, name: str) -> dict:
        """Lee un resultado de ``add_dic2d_result``: arrays con su tipo, ``grid_shape``, ``roi`` (o ``None``),
        ``parameters``, ``inputs``, ``provenance`` y ``name``."""
        g = self.f["results"][name]
        if g.attrs.get("kind") != "dic2d":
            raise ValueError(f"{name} no es un resultado dic2d")
        out = {k: g[k][()] for k in ("x", "y", "p", "znssd", "iterations", "status", "sigma_formal")}
        out["roi"] = g["roi"][()] if "roi" in g else None
        out["grid_shape"] = tuple(int(v) for v in g.attrs["grid_shape"])
        for k in ("parameters", "inputs", "provenance"):
            out[k] = json.loads(g.attrs[k])
        out["name"] = name
        return out

    def _validate_inputs(self, inputs: dict) -> dict:
        if not isinstance(inputs, dict):
            raise TypeError("inputs debe ser un dict con camera, frames y sha256")
        for k in ("camera", "frames", "sha256"):
            if k not in inputs:
                raise ValueError(f"falta inputs[{k!r}]")
        camera = inputs["camera"]
        if not isinstance(camera, str) or not camera:
            raise ValueError("inputs['camera'] debe ser un nombre de cámara")
        frames = list(inputs["frames"]) if isinstance(inputs["frames"], (list, tuple)) else None
        if (
            frames is None
            or len(frames) != 2
            or not all(
                isinstance(i, (int, np.integer)) and not isinstance(i, bool) and i >= 0 for i in frames
            )
        ):
            raise ValueError("inputs['frames'] debe ser [referencia, actual], dos enteros >= 0")
        hashes = list(inputs["sha256"]) if isinstance(inputs["sha256"], (list, tuple)) else None
        if (
            hashes is None
            or len(hashes) != 2
            or not all(isinstance(h, str) and _SHA256.fullmatch(h) for h in hashes)
        ):
            raise ValueError("inputs['sha256'] debe tener dos huellas SHA-256 hexadecimales (minúsculas)")
        if camera in self.f["images"]:
            n = self.n_frames(camera)
            for i, h in zip(frames, hashes, strict=True):
                if i >= n:
                    raise ValueError(f"la cámara {camera} no tiene la imagen {i} ({n} imágenes)")
                if self.frame_sha256(camera, int(i)) != h:
                    raise ValueError(f"la huella de la imagen {i} de {camera} no coincide con la guardada")
        out = dict(inputs)
        out["frames"] = [int(i) for i in frames]
        out["sha256"] = hashes
        return out


# -- utilidades del formato 0.2 ------------------------------------------------------------------


def _dataset(g, name: str, data: np.ndarray):
    """Dataset con gzip y shuffle (como las imágenes); sin compresión si está vacío."""
    data = np.asarray(data)
    return g.create_dataset(name, data=data, **(_COMPRESSION if data.size else {}))


def _int_array(a, name: str, dtype, lo: int, hi: int, shape) -> np.ndarray:
    a = np.asarray(a)
    if a.shape != shape:
        raise ValueError(f"{name} debe tener forma {shape}; forma recibida {a.shape}")
    if a.dtype.kind == "b" or a.dtype.kind not in "iuf":
        raise ValueError(f"{name} debe ser numérico entero")
    if a.dtype.kind == "f" and not (np.all(np.isfinite(a)) and np.array_equal(a, np.round(a))):
        raise ValueError(f"{name} debe tener valores enteros")
    if a.size and (a.min() < lo or a.max() > hi):
        raise ValueError(f"{name} debe estar en [{lo}, {hi}]")
    return a.astype(dtype)


def _float_array(a, name: str, shape) -> np.ndarray:
    a = np.asarray(a)
    if a.dtype.kind not in "iuf":
        raise ValueError(f"{name} debe ser numérico")
    if a.shape != shape:
        raise ValueError(f"{name} debe tener forma {shape}; forma recibida {a.shape}")
    return a.astype(np.float64)


def _validate_dic2d(x, y, p, znssd, iterations, status, sigma_formal, grid_shape, parameters, roi) -> dict:
    """Valida un resultado 2D y lo devuelve con los tipos de A.8 (copias)."""
    if not isinstance(parameters, dict):
        raise TypeError("parameters debe ser un dict")
    faltan = [k for k in DIC2D_PARAMETERS if parameters.get(k) is None]
    if faltan:
        raise ValueError(f"parameters debe tener todas las opciones con su valor efectivo; faltan {faltan}")
    order = parameters["order"]
    if order not in (1, 2) or isinstance(order, bool):
        raise ValueError("parameters['order'] debe ser 1 o 2")
    step = parameters["step"]
    if isinstance(step, bool) or not isinstance(step, (int, np.integer)) or step < 1:
        raise ValueError("parameters['step'] debe ser un entero >= 1")
    origin = parameters["grid_origin"]
    if (
        not isinstance(origin, (list, tuple))
        or len(origin) != 2
        or not all(
            isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) for v in origin
        )
    ):
        raise ValueError("parameters['grid_origin'] debe ser (x0, y0)")
    gs = tuple(grid_shape) if isinstance(grid_shape, (list, tuple, np.ndarray)) else ()
    if len(gs) != 2 or not all(
        isinstance(v, (int, np.integer)) and not isinstance(v, bool) and v >= 1 for v in gs
    ):
        raise ValueError("grid_shape debe ser (ny, nx), dos enteros >= 1")
    ny, nx = int(gs[0]), int(gs[1])
    n = ny * nx
    npar = 6 * order
    x = _float_array(x, "x", (n,))
    y = _float_array(y, "y", (n,))
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        raise ValueError("x e y deben ser finitos")
    xs = float(origin[0]) + step * np.arange(nx, dtype=np.float64)
    ys = float(origin[1]) + step * np.arange(ny, dtype=np.float64)
    if not (np.array_equal(x, np.tile(xs, ny)) and np.array_equal(y, np.repeat(ys, nx))):
        raise ValueError("x e y no son la rejilla de grid_origin, step y grid_shape en orden de filas")
    out = {
        "x": x,
        "y": y,
        "p": _float_array(p, "p", (n, npar)),
        "znssd": _float_array(znssd, "znssd", (n,)),
        "iterations": _int_array(iterations, "iterations", np.int16, 0, np.iinfo(np.int16).max, (n,)),
        "status": _int_array(status, "status", np.uint8, 0, MAX_STATUS, (n,)),
        "sigma_formal": _float_array(sigma_formal, "sigma_formal", (n, npar)),
        "grid_shape": (ny, nx),
        "roi": None,
    }
    if roi is not None:
        r = np.asarray(roi)
        if r.dtype != np.bool_ or r.ndim != 2:
            raise ValueError("roi debe ser una máscara booleana 2D")
        out["roi"] = r.copy()
    return out
