"""Núcleo de correlación 2D (etapa 2; diseño en D-038 y ``docs/api.md``).

La correlación completa (``correlate``, ``Dic2DResult``, ``vsg``; T-15), la interpolación B-spline (T-04), las
funciones de forma (T-07), el IC-GN (T-08) de referencia, la estimación inicial en la semilla (T-11) y el MIG
(T-17).
Es API lo que exporta este módulo (D-027).
"""

from .correlation import Dic2DResult, correlate, vsg
from .icgn import IcgnResult, icgn_ref
from .initial import SeedError, SeedResult, estimate_seed
from .interpolation import bspline_prefilter_ref, bspline_value_grad_ref, bspline_value_ref
from .quality import mig, mig_12bit
from .shape import (
    compose_inverse_update_ref,
    displacement_ref,
    n_params,
    params_from_deformation,
    params_from_matrix_ref,
    warp_matrix_ref,
)

__all__ = [
    "Dic2DResult",
    "IcgnResult",
    "SeedError",
    "SeedResult",
    "bspline_prefilter_ref",
    "bspline_value_grad_ref",
    "bspline_value_ref",
    "compose_inverse_update_ref",
    "correlate",
    "displacement_ref",
    "estimate_seed",
    "icgn_ref",
    "mig",
    "mig_12bit",
    "n_params",
    "params_from_deformation",
    "params_from_matrix_ref",
    "vsg",
    "warp_matrix_ref",
]
