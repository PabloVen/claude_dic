"""Render de imágenes sintéticas deformadas con verdad de referencia exacta.

Cadena física, en este orden:
  1. Para cada subpíxel de la imagen deformada se calcula su posición de referencia X
     invirtiendo x = X + u(X) (exacto o por Newton, tolerancia 1e-10 px).
  2. Se evalúa el speckle analítico en X (sin interpolación).
  3. Desenfoque óptico gaussiano en el plano imagen.
  4. Integración sobre el área del píxel (media de los subpíxeles).
  5. Conversión a electrones, ruido y cuantización (Camera.digitize).

La imagen de referencia es el caso u = 0, renderizado con la misma cadena.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter

from .camera import Camera
from .deformation import Deformation, Translation, strain_tensors
from .speckle import TRUNCATION_SIGMAS, SpecklePattern

ROW_BLOCK = 32  # filas de píxel por bloque: limita la memoria del render


def _subpixel_offsets(ss: int) -> np.ndarray:
    return (np.arange(ss) + 0.5) / ss - 0.5


def _density_block(pattern, xs_row, ys_block, Xb, Yb, fwd, stretch, ss):
    """Acumula S en un bloque del mallado subpíxel deformado.

    xs_row: (nx,) coordenadas x del mallado; ys_block: (ny,) coordenadas y del bloque;
    Xb, Yb: (ny, nx) coordenadas de referencia de esos puntos; fwd: (N, 2) posiciones
    deformadas de los centros de las motas.
    """
    S = np.zeros(Xb.shape)
    step = 1.0 / ss
    x_first, y_first = xs_row[0], ys_block[0]
    ny, nx = Xb.shape
    reach = TRUNCATION_SIGMAS * pattern.sigmas * stretch + 1.0  # px en la imagen deformada
    sel = (fwd[:, 1] + reach >= ys_block[0]) & (fwd[:, 1] - reach <= ys_block[-1])
    sel &= (fwd[:, 0] + reach >= xs_row[0]) & (fwd[:, 0] - reach <= xs_row[-1])
    for k in np.flatnonzero(sel):
        fx, fy = fwd[k]
        r = reach[k]
        i0 = max(int(np.floor((fy - r - y_first) / step)), 0)
        i1 = min(int(np.ceil((fy + r - y_first) / step)) + 1, ny)
        j0 = max(int(np.floor((fx - r - x_first) / step)), 0)
        j1 = min(int(np.ceil((fx + r - x_first) / step)) + 1, nx)
        if i0 >= i1 or j0 >= j1:
            continue
        cx, cy = pattern.centers[k]
        s = pattern.sigmas[k]
        r2 = (Xb[i0:i1, j0:j1] - cx) ** 2 + (Yb[i0:i1, j0:j1] - cy) ** 2
        # Misma truncación que SpecklePattern.evaluate: el patrón queda definido de forma única.
        contrib = pattern.amplitudes[k] * np.exp(-r2 / (2.0 * s * s))
        contrib[r2 >= (TRUNCATION_SIGMAS * s) ** 2] = 0.0
        S[i0:i1, j0:j1] += contrib
    return S


def render_irradiance(
    pattern: SpecklePattern,
    deformation: Deformation | None,
    shape: tuple[int, int],
    camera: Camera,
) -> np.ndarray:
    """Imagen ideal sin ruido (fracción del pozo lleno, float64) de tamaño ``shape``."""
    deformation = deformation or Translation(0.0, 0.0)
    h, w = shape
    ss = camera.supersample
    pad = int(np.ceil(4.0 * camera.psf_sigma)) + 1 if camera.psf_sigma > 0 else 0
    off = _subpixel_offsets(ss)
    xs = (np.arange(-pad, w + pad)[:, None] + off[None, :]).ravel()
    ys_all = (np.arange(-pad, h + pad)[:, None] + off[None, :]).ravel()

    stretch = max(deformation.max_stretch(pattern.domain), 1.0)
    fx, fy = deformation.forward(pattern.centers[:, 0], pattern.centers[:, 1])
    fwd = np.column_stack([fx, fy])
    x0, x1, y0, y1 = pattern.domain

    I_sub = np.empty((ys_all.size, xs.size))
    block = ROW_BLOCK * ss
    for b0 in range(0, ys_all.size, block):
        ys_b = ys_all[b0 : b0 + block]
        Xg, Yg = np.meshgrid(xs, ys_b)
        Xb, Yb = deformation.inverse(Xg, Yg)
        if Xb.min() < x0 or Xb.max() > x1 or Yb.min() < y0 or Yb.max() > y1:
            raise ValueError(
                "la deformación lleva la imagen fuera del dominio del speckle; "
                "genere el patrón con un margin mayor"
            )
        S = _density_block(pattern, xs, ys_b, Xb, Yb, fwd, stretch, ss)
        I_sub[b0 : b0 + block] = pattern.intensity_from_density(S)

    if camera.psf_sigma > 0:
        I_sub = gaussian_filter(I_sub, sigma=camera.psf_sigma * ss, mode="nearest", truncate=4.0)
    hh, ww = h + 2 * pad, w + 2 * pad
    I_pix = I_sub.reshape(hh, ss, ww, ss).mean(axis=(1, 3))
    return I_pix[pad : pad + h, pad : pad + w]


def render_image(
    pattern: SpecklePattern,
    deformation: Deformation | None,
    shape: tuple[int, int],
    camera: Camera,
    rng: np.random.Generator | int | None = None,
    noise: bool = True,
) -> np.ndarray:
    """Imagen digital uint16 (bit_depth del modelo de cámara)."""
    ideal = render_irradiance(pattern, deformation, shape, camera)
    return camera.digitize(ideal, rng=rng, noise=noise)


@dataclass
class GroundTruth:
    """Verdad de referencia en los puntos (X, Y) de la imagen de referencia."""

    X: np.ndarray
    Y: np.ndarray
    u: np.ndarray
    v: np.ndarray
    grad: np.ndarray  # (..., 2, 2)
    green_lagrange: np.ndarray
    hencky: np.ndarray
    engineering: np.ndarray


def ground_truth(deformation: Deformation, X: np.ndarray, Y: np.ndarray) -> GroundTruth:
    X = np.asarray(X, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    u, v = deformation.displacement(X, Y)
    H = deformation.grad(X, Y)
    t = strain_tensors(H)
    return GroundTruth(X, Y, u, v, H, t["green_lagrange"], t["hencky"], t["engineering"])


def generate_series(
    pattern: SpecklePattern,
    deformations: list[Deformation],
    shape: tuple[int, int],
    camera: Camera,
    seed: int,
    noise: bool = True,
    include_reference: bool = True,
) -> list[np.ndarray]:
    """Serie de imágenes con ruido independiente y reproducible.

    Cada imagen recibe su propio generador derivado de ``seed`` (SeedSequence.spawn), así
    que la imagen k es idéntica bit a bit aunque cambie la longitud de la serie.
    """
    defs = ([Translation(0.0, 0.0)] if include_reference else []) + list(deformations)
    children = np.random.SeedSequence(seed).spawn(len(defs))
    return [
        render_image(pattern, d, shape, camera, rng=np.random.default_rng(c), noise=noise)
        for d, c in zip(defs, children)
    ]
