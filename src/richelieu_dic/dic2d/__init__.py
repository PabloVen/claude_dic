"""Núcleo de correlación 2D (etapa 2; diseño en D-038 y ``docs/api.md``).

Por ahora solo la interpolación B-spline de referencia (T-04). Es API lo que exporta este módulo
(D-027).
"""

from .interpolation import bspline_prefilter_ref, bspline_value_grad_ref, bspline_value_ref

__all__ = ["bspline_prefilter_ref", "bspline_value_grad_ref", "bspline_value_ref"]
