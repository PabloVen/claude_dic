"""Generador de imágenes sintéticas de speckle con verdad de referencia exacta."""

from .camera import Camera
from .deformation import (
    Affine,
    Deformation,
    Quadratic,
    Sinusoidal,
    Superposition,
    Translation,
    deformation_from_dict,
    strain_tensors,
)
from .render import GroundTruth, generate_series, ground_truth, render_image, render_irradiance
from .speckle import SpecklePattern, dark_fraction, generate_speckle

__all__ = [
    "Affine",
    "Camera",
    "Deformation",
    "GroundTruth",
    "Quadratic",
    "Sinusoidal",
    "SpecklePattern",
    "Superposition",
    "Translation",
    "dark_fraction",
    "deformation_from_dict",
    "generate_series",
    "generate_speckle",
    "ground_truth",
    "render_image",
    "render_irradiance",
    "strain_tensors",
]
