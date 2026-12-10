"""Núcleo de correlación 2D (etapa 2; diseño en D-038 y ``docs/api.md``).

Por ahora, la interpolación B-spline (T-04) y las funciones de forma (T-07) de referencia. Es API lo que
exporta este módulo (D-027).
"""

from .interpolation import bspline_prefilter_ref, bspline_value_grad_ref, bspline_value_ref
from .shape import (
    compose_inverse_update_ref,
    displacement_ref,
    n_params,
    params_from_deformation,
    params_from_matrix_ref,
    warp_matrix_ref,
)

__all__ = [
    "bspline_prefilter_ref",
    "bspline_value_grad_ref",
    "bspline_value_ref",
    "compose_inverse_update_ref",
    "displacement_ref",
    "n_params",
    "params_from_deformation",
    "params_from_matrix_ref",
    "warp_matrix_ref",
]
