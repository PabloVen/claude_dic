"""Generador de imágenes sintéticas de speckle y de la placa de círculos, con verdad de referencia."""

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
from .plate import (
    Lens,
    Plate,
    PlateView,
    plate_series_truth,
    project_plate,
    render_plate_irradiance,
    render_plate_pair,
)
from .render import GroundTruth, generate_series, ground_truth, render_image, render_irradiance
from .speckle import SpecklePattern, dark_fraction, generate_speckle
from .surface import SurfaceView

__all__ = [
    "Affine",
    "Camera",
    "Deformation",
    "GroundTruth",
    "Lens",
    "Plate",
    "PlateView",
    "Quadratic",
    "Sinusoidal",
    "SpecklePattern",
    "Superposition",
    "SurfaceView",
    "Translation",
    "dark_fraction",
    "deformation_from_dict",
    "generate_series",
    "generate_speckle",
    "ground_truth",
    "plate_series_truth",
    "project_plate",
    "render_image",
    "render_irradiance",
    "render_plate_irradiance",
    "render_plate_pair",
    "strain_tensors",
]
