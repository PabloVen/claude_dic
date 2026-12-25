"""Geometría del par estéreo (etapa 3; ``docs/api.md`` §5.5).

Modelo de cámara Brown-Conrady, corrección de la distorsión, triangulación y residuo epipolar de referencia
(T-04), lectura de la calibración (T-05), placa de calibración de círculos (T-06) y corrección de extrínsecos (T-15).
Es API lo que exporta este módulo (D-027).
"""

from .calibration import CalibrationWarning, ScaleFactor, StereoCalibration, load_calibration
from .extrinsics import ExtrinsicCorrection, correct_extrinsics
from .geometry import (
    CAMERA_PARAM_NAMES,
    Triangulation,
    epipolar_residual_ref,
    pack_camera_params,
    project_jac_ref,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_linear_ref,
    triangulate_ref,
    triangulation_jac_ref,
    undistort_ref,
    unpack_camera_params,
)
from .pattern import CirclePattern, check_visible_side

__all__ = [
    "CAMERA_PARAM_NAMES",
    "CalibrationWarning",
    "CirclePattern",
    "ExtrinsicCorrection",
    "ScaleFactor",
    "StereoCalibration",
    "Triangulation",
    "check_visible_side",
    "correct_extrinsics",
    "epipolar_residual_ref",
    "load_calibration",
    "pack_camera_params",
    "project_jac_ref",
    "project_ref",
    "rotation_matrix_ref",
    "rotation_vector_ref",
    "triangulate_linear_ref",
    "triangulate_ref",
    "triangulation_jac_ref",
    "undistort_ref",
    "unpack_camera_params",
]
