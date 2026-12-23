"""Lectura del ``.npz`` de richelieu_calibration y factor de escala (etapa 3, T-05; D-068, D-071 y D-076).

El contrato del fichero está en ``docs/api.md`` §5. La calibración conserva los bytes originales; la escala de
la máquina se aplica aparte y nunca los modifica.
"""

from __future__ import annotations

import copy
import hashlib
import io
import re
import warnings
import zipfile
import zlib
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType

import numpy as np

from .geometry import CAMERA_PARAM_NAMES, pack_camera_params, rotation_matrix_ref
from .pattern import CirclePattern

FORMAT_VERSIONS = (1, 2)
PARAMS_TOL = 1e-9  # camera_params frente a las matrices: relativo por encima de 1 y absoluto por debajo
COV_TOL = 1e-8  # asimetría y autovalor negativo admitidos, sobre la matriz de correlación
NOMINAL_TOL = 1e-4  # mm; board_nominal llega en float32
MAX_SCALE_CHANGE = 0.01  # |λ − 1| a partir del cual se avisa: suele ser un error de unidades

_SHA256 = re.compile(r"[0-9a-f]{64}")
# clave: (forma, tipo); None en la forma es una dimensión libre
_KEYS_1 = {
    "mtx1": ((3, 3), "f8"),
    "dist1": ((1, 5), "f8"),
    "mtx2": ((3, 3), "f8"),
    "dist2": ((1, 5), "f8"),
    "R": ((3, 3), "f8"),
    "T": ((3, 1), "f8"),
    "image_size": ((2,), "i"),
    "image_set_sha256": ((), "U"),
    "richelieu_version": ((), "U"),
}
_KEYS_2 = {
    "camera_param_names": ((24,), "U"),
    "camera_params": ((24,), "f8"),
    "camera_cov": ((24, 24), "f8"),
    "camera_params_free": ((24,), "b"),
    "camera_cov_dof": ((), "i"),
    "scale_source": ((), "U"),
    "scale_u_rel": ((), "f8"),
    "distortion_model": ((), "U"),
    "pattern_type": ((), "U"),
    "pattern_size": ((2,), "i"),
    "pattern_used": ((None,), "b"),
    "board_nominal": ((None, 3), "f"),
    "eccentricity_corrected": ((), "b"),
}
_KIND_NAMES = {"f8": "float64", "f": "real", "i": "entero", "b": "bool", "U": "texto"}
_SCALE_SOURCES = ("nominal_pattern", "reference_length")
_PATTERN_TYPES = ("chessboard", "circles")
# coeficientes (de k1, k2, p1, p2, k3) que usa cada modelo de distorsión
_DISTORTION_USED = {"none": 0, "k1": 1, "k1k2": 2, "k1k2p1p2": 4, "k1k2p1p2k3": 5}


class CalibrationWarning(UserWarning):
    """La calibración se puede usar, pero con una limitación."""


@dataclass(frozen=True)
class ScaleFactor:
    """Factor ``λ`` sobre ``T``, su incertidumbre típica relativa (1σ) y su origen (D-068)."""

    factor: float
    u_rel: float
    source: str


@dataclass(frozen=True, eq=False, repr=False)
class StereoCalibration:
    """Calibración estéreo leída de los bytes de un ``.npz``, validados al construirla. Inmutable.

    ``raw``: el fichero, tal cual. ``data``: todas sus claves, en arrays de solo lectura. ``sha256``: su
    huella. ``scale``: el factor aplicado con ``with_scale``, o ``None``.
    """

    raw: bytes
    data: Mapping[str, np.ndarray] = field(init=False)
    sha256: str = field(init=False)
    scale: ScaleFactor | None = field(init=False, default=None)

    def __post_init__(self):
        data = _read(self.raw)
        messages = _validate(data)
        object.__setattr__(self, "data", MappingProxyType(data))
        object.__setattr__(self, "sha256", hashlib.sha256(self.raw).hexdigest())
        for m in messages:
            warnings.warn(m, CalibrationWarning, stacklevel=4)

    def __repr__(self) -> str:
        sha = self.sha256[:12]
        return f"StereoCalibration(formato {self.format_version}, sha256={sha}…, scale={self.scale})"

    @property
    def format_version(self) -> int:
        return int(self.data["format_version"])

    @property
    def image_size(self) -> tuple[int, int]:
        """``(ancho, alto)`` en px."""
        w, h = self.data["image_size"]
        return int(w), int(h)

    @property
    def original_params(self) -> np.ndarray:
        """``(24,)`` del fichero, en el orden de ``CAMERA_PARAM_NAMES``, sin el factor de escala."""
        if self.format_version == 2:
            return self.data["camera_params"].copy()
        return _pack(self.data)

    @property
    def original_cov(self) -> np.ndarray | None:
        """``(24, 24)`` del fichero, a 1σ y sin la incertidumbre de la escala; ``None`` en el formato 1."""
        return self.data["camera_cov"].copy() if self.format_version == 2 else None

    @property
    def scale_u_rel(self) -> float:
        """Incertidumbre relativa de la escala (1σ), de ``with_scale`` o del fichero; ``NaN``: desconocida."""
        if self.scale is not None:
            return self.scale.u_rel
        return float(self.data["scale_u_rel"]) if self.format_version == 2 else float("nan")

    @property
    def params(self) -> np.ndarray:
        """``(24,)`` con ``T' = λ·T``."""
        p = self.original_params
        if self.scale is not None:
            p[21:] *= self.scale.factor
        return p

    @property
    def cov(self) -> np.ndarray | None:
        """``(24, 24)`` a 1σ de ``params``, con la incertidumbre de la escala (D-068, D-076).

        Usa ``scale_u_rel``; si es ``NaN``, la de la escala no está incluida. ``None`` en el formato 1.
        """
        cov = self.original_cov
        if cov is None:
            return None
        if self.scale is not None:
            cov[21:, :] *= self.scale.factor
            cov[:, 21:] *= self.scale.factor
        u = self.scale_u_rel
        if not np.isnan(u):
            T = self.params[21:]
            cov[21:, 21:] += u * u * np.outer(T, T)
        return cov

    def with_scale(self, factor: float, u_rel: float, source: str) -> StereoCalibration:
        """Copia con ``T' = factor·T``. Se aplica siempre sobre la calibración original: no se acumula.

        ``u_rel``: incertidumbre típica relativa del factor (1σ), que sustituye a la del fichero. ``source``:
        de dónde sale (texto no vacío).
        """
        factor, u_rel = float(factor), float(u_rel)
        if not (np.isfinite(factor) and factor > 0):
            raise ValueError(f"factor debe ser finito y positivo; es {factor}")
        if not (np.isfinite(u_rel) and 0 <= u_rel < 1):
            raise ValueError(f"u_rel debe estar en [0, 1), relativa y no en ppm ni en %; es {u_rel}")
        if not isinstance(source, str) or not source.strip():
            raise ValueError("source debe decir de dónde sale el factor")
        if abs(factor - 1.0) > MAX_SCALE_CHANGE:
            warnings.warn(
                f"el factor de escala {factor} cambia T en más de un 1 %: ¿es un error de unidades?",
                CalibrationWarning,
                stacklevel=2,
            )
        new = copy.copy(self)
        object.__setattr__(new, "scale", ScaleFactor(factor, u_rel, source))
        return new


def load_calibration(path) -> StereoCalibration:
    """Lee y valida un ``.npz`` de richelieu_calibration, de formato 1 o 2 (``docs/api.md`` §5).

    ``ValueError`` si no cumple el contrato; ``CalibrationWarning`` si se puede usar con limitaciones.
    """
    return StereoCalibration(Path(path).read_bytes())


# -----------------------------------------------------------------------------
# Validación
# -----------------------------------------------------------------------------
def _read(raw: bytes) -> dict[str, np.ndarray]:
    if not isinstance(raw, bytes):
        raise TypeError("la calibración se construye con los bytes de un .npz; use load_calibration(ruta)")
    if not zipfile.is_zipfile(io.BytesIO(raw)):
        raise ValueError("el fichero no es un .npz")
    data, key = {}, None
    try:
        with np.load(io.BytesIO(raw), allow_pickle=False) as z:
            for key in z.files:
                data[key] = z[key]
    except (ValueError, OSError, EOFError, zipfile.BadZipFile, zlib.error) as e:
        raise ValueError(f"no se puede leer el .npz (clave {key!r}): {e}") from e
    for k, a in data.items():
        if not isinstance(a, np.ndarray):
            raise ValueError(f"{k} no es un array de NumPy")  # noqa: TRY004  (contenido, no argumento)
        a.setflags(write=False)
    return data


def _check_keys(data, keys) -> None:
    for k, (shape, kind) in keys.items():
        if k not in data:
            raise ValueError(f"falta la clave {k}")
        a = data[k]
        same = a.ndim == len(shape) and all(n in (None, m) for n, m in zip(shape, a.shape, strict=True))
        if not same:
            raise ValueError(f"{k} debe tener forma {shape}; tiene {a.shape}")
        if a.dtype.kind != kind[0] or (kind == "f8" and a.dtype.itemsize != 8):
            raise ValueError(f"{k} debe ser de tipo {_KIND_NAMES[kind]}; es {a.dtype}")
        if kind[0] == "f" and k != "scale_u_rel" and not np.all(np.isfinite(a)):
            raise ValueError(f"{k} tiene valores no finitos")


def _pack(data) -> np.ndarray:
    return pack_camera_params(*(data[k] for k in ("mtx1", "dist1", "mtx2", "dist2", "R", "T")))


def _choice(data, key, options) -> str:
    value = str(data[key])
    if value not in options:
        raise ValueError(f"{key} debe ser uno de {', '.join(options)}; es {value!r}")
    return value


def _validate(data) -> list[str]:
    """Comprueba el contrato y devuelve los avisos."""
    if "format_version" not in data:
        raise ValueError("falta format_version: el fichero es anterior a richelieu_calibration 2.4.0")
    _check_keys(data, {"format_version": ((), "i")})
    version = int(data["format_version"])
    if version not in FORMAT_VERSIONS:
        raise ValueError(f"format_version {version} no admitida; se leen {FORMAT_VERSIONS}")
    _check_keys(data, _KEYS_1)
    if np.any(data["image_size"] <= 0):
        raise ValueError(f"image_size debe ser positivo; es {data['image_size']}")
    if not _SHA256.fullmatch(str(data["image_set_sha256"])):
        raise ValueError("image_set_sha256 no es una huella SHA-256 hexadecimal")
    if not np.any(data["T"]):
        raise ValueError("T es nula; las dos cámaras coinciden")
    _pack(data)  # valida los intrínsecos y la rotación
    messages = []
    if data["T"][0, 0] > 0:
        messages.append("T_x > 0: la cámara 1 no es la izquierda, como se espera")
    if version == 1:
        messages.append("formato 1, sin covarianza: no se puede propagar la incertidumbre de la calibración")
    else:
        messages += _validate_2(data)
    return messages


def _validate_2(data) -> list[str]:
    _check_keys(data, _KEYS_2)
    names = tuple(data["camera_param_names"].tolist())
    if names != CAMERA_PARAM_NAMES:
        raise ValueError("camera_param_names no son los 24 nombres del contrato, en su orden")
    _choice(data, "scale_source", _SCALE_SOURCES)
    if data["camera_cov_dof"] < 1:
        raise ValueError(f"camera_cov_dof debe ser al menos 1; es {data['camera_cov_dof']}")
    u = float(data["scale_u_rel"])
    if not (np.isnan(u) or 0 <= u < 1):
        raise ValueError(f"scale_u_rel debe estar en [0, 1) o ser NaN; es {u}")
    _check_params(data)
    _check_covariance(data["camera_cov"], data["camera_params_free"])
    _check_pattern(data)

    messages = []
    if np.isnan(u):
        messages.append("scale_u_rel es NaN: la covarianza no incluye la incertidumbre de la escala")
    if str(data["pattern_type"]) == "circles" and not data["eccentricity_corrected"]:
        messages.append("eccentricity_corrected es falso: los centros de los círculos tienen sesgo")
    for k in ("camera_model", "lens_model"):
        if k not in data:
            messages.append(f"falta {k}")
        else:
            _check_keys(data, {k: ((), "U")})
    return messages


def _check_params(data) -> None:
    p, free = data["camera_params"], data["camera_params_free"]
    # la rotación se compara como matriz: cerca de π hay dos vectores para la misma
    got = [p[:18], rotation_matrix_ref(p[18:21]).ravel(), p[21:]]
    packed = _pack(data)
    want = [packed[:18], data["R"].ravel(), packed[21:]]
    for a, b in zip(got, want, strict=True):
        if np.any(np.abs(a - b) > PARAMS_TOL * np.maximum(1.0, np.abs(b))):
            raise ValueError("camera_params no coincide con mtx1, dist1, mtx2, dist2, R y T")
    model = _choice(data, "distortion_model", _DISTORTION_USED)
    for start in (4, 13):
        unused = slice(start + _DISTORTION_USED[model], start + 5)
        if np.any(p[unused]) or np.any(free[unused]):
            raise ValueError(
                f"distortion_model es {model}, pero camera_params o camera_params_free usan más coeficientes"
            )


def _check_covariance(cov, free) -> None:
    if np.any(cov[~free]) or np.any(cov[:, ~free]):
        raise ValueError("camera_cov debe ser cero en los parámetros fijados (camera_params_free)")
    var = np.diag(cov)[free]
    if np.any(var <= 0):
        raise ValueError("camera_cov debe tener varianza positiva en los parámetros estimados")
    sd = np.sqrt(var)
    corr = cov[np.ix_(free, free)] / sd[:, None] / sd
    if corr.size == 0:
        return
    if np.abs(corr - corr.T).max() > COV_TOL:
        raise ValueError("camera_cov no es simétrica")
    w = np.linalg.eigvalsh(corr)[0]
    if w < -COV_TOL:
        raise ValueError(f"camera_cov no es semidefinida positiva (autovalor {w:.1e} de la correlación)")


def _check_pattern(data) -> None:
    nominal, used = data["board_nominal"], data["pattern_used"]
    if len(used) != len(nominal):
        raise ValueError(f"pattern_used tiene {len(used)} puntos y board_nominal, {len(nominal)}")
    if _choice(data, "pattern_type", _PATTERN_TYPES) != "circles":
        return
    plate = CirclePattern()
    if data["pattern_size"].tolist() != [plate.columns, plate.rows]:
        raise ValueError(f"pattern_size debe ser {[plate.columns, plate.rows]}; es {data['pattern_size']}")
    n = len(plate)
    _check_keys(data, {"board_nominal": ((n, 3), "f"), "board_points": ((n, 3), "f")})
    if np.abs(nominal - plate.points).max() > NOMINAL_TOL:
        raise ValueError("board_nominal no es la placa de círculos en el marco del patrón (D-069)")
    if np.any(used & ~plate.used):
        raise ValueError("pattern_used incluye las marcas de orientación, que no entran en el ajuste (D-069)")
