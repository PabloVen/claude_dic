"""Patrón de speckle analítico.

El patrón es una función continua de la posición, de modo que la imagen deformada se
obtiene evaluándola en las coordenadas de referencia exactas de cada punto (sin interpolar).
Así el generador no introduce el sesgo de interpolación que se quiere medir en el DIC.

Modelo de intensidad (fracción del pozo lleno, 0..1):

    S(X) = sum_k A_k exp(-|X - c_k|^2 / (2 s_k^2))
    I(X) = I_white - (I_white - I_black) (1 - exp(-S(X)))

Las motas son oscuras sobre fondo claro; ``1 - exp(-S)`` satura suavemente donde se solapan,
sin discontinuidades. El diámetro de mota ``d`` se define como la anchura a media altura de
cada gaussiana: s = d / (2 sqrt(2 ln 2)).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

FWHM_TO_SIGMA = 1.0 / (2.0 * np.sqrt(2.0 * np.log(2.0)))
TRUNCATION_SIGMAS = 5.0  # exp(-12.5) = 3.7e-6: muy por debajo de 1 DN en 12 bit (2.4e-4)


@dataclass
class SpecklePattern:
    centers: np.ndarray  # (N, 2) en px de la imagen de referencia: columnas (x, y)
    sigmas: np.ndarray  # (N,) en px
    amplitudes: np.ndarray  # (N,)
    domain: tuple[float, float, float, float]  # (x0, x1, y0, y1) donde hay motas
    i_white: float = 0.85
    i_black: float = 0.10

    @property
    def n(self) -> int:
        return int(self.centers.shape[0])

    def intensity_from_density(self, S: np.ndarray) -> np.ndarray:
        return self.i_white - (self.i_white - self.i_black) * (1.0 - np.exp(-S))

    def evaluate(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        """Evalúa I(X, Y) por fuerza bruta en puntos arbitrarios (para tests y pocos puntos)."""
        X = np.asarray(X, dtype=np.float64)
        Y = np.asarray(Y, dtype=np.float64)
        S = np.zeros(np.broadcast(X, Y).shape)
        for (cx, cy), s, a in zip(self.centers, self.sigmas, self.amplitudes):
            r2 = (X - cx) ** 2 + (Y - cy) ** 2
            mask = r2 < (TRUNCATION_SIGMAS * s) ** 2
            S[mask] += a * np.exp(-r2[mask] / (2.0 * s * s))
        return self.intensity_from_density(S)

    def to_dict(self) -> dict:
        return {
            "centers": self.centers.tolist(),
            "sigmas": self.sigmas.tolist(),
            "amplitudes": self.amplitudes.tolist(),
            "domain": list(self.domain),
            "i_white": self.i_white,
            "i_black": self.i_black,
        }

    @classmethod
    def from_dict(cls, d: dict) -> SpecklePattern:
        """Reconstruye el patrón de ``to_dict`` (listas) o de arrays NumPy (datasets del ``.rdic.h5``, T-14).

        Copia los arrays a ``float64``; ``i_white`` e ``i_black`` son opcionales. ``ValueError`` si las formas o
        los valores no son válidos (D-048).
        """
        centers = np.array(d["centers"], dtype=np.float64)
        sigmas = np.array(d["sigmas"], dtype=np.float64)
        amplitudes = np.array(d["amplitudes"], dtype=np.float64)
        if centers.size == 0:
            centers = centers.reshape(0, 2)
        if centers.ndim != 2 or centers.shape[1] != 2:
            raise ValueError("centers debe tener forma (N, 2)")
        n = centers.shape[0]
        if sigmas.shape != (n,) or amplitudes.shape != (n,):
            raise ValueError("sigmas y amplitudes deben tener forma (N,), con N el número de centros")
        if not (
            np.all(np.isfinite(centers)) and np.all(np.isfinite(sigmas)) and np.all(np.isfinite(amplitudes))
        ):
            raise ValueError("el patrón tiene valores no finitos")
        if np.any(sigmas <= 0.0):
            raise ValueError("sigmas debe ser positivo")
        domain = np.array(d["domain"], dtype=np.float64).ravel()
        if (
            domain.size != 4
            or not np.all(np.isfinite(domain))
            or domain[0] >= domain[1]
            or domain[2] >= domain[3]
        ):
            raise ValueError("domain debe ser (x0, x1, y0, y1) con x0 < x1 e y0 < y1")
        i_white = float(d.get("i_white", cls.i_white))
        i_black = float(d.get("i_black", cls.i_black))
        return cls(centers, sigmas, amplitudes, tuple(float(v) for v in domain), i_white, i_black)


def generate_speckle(
    shape: tuple[int, int],
    diameter: float = 4.0,
    coverage: float = 0.34,
    diameter_spread: float = 0.15,
    amplitude: float = 2.0,
    margin: float | None = None,
    i_white: float = 0.85,
    i_black: float = 0.10,
    rng: np.random.Generator | int | None = None,
) -> SpecklePattern:
    """Genera un patrón aleatorio para una imagen de ``shape`` = (filas, columnas).

    Parameters
    ----------
    diameter : diámetro medio de mota (FWHM) en px. Requisito R-S1: 3-5 px.
    coverage : densidad nominal de motas: n = coverage * área / (pi (d/2)^2). Como las motas
        se solapan, la fracción de área oscura no coincide con ``coverage``. Con amplitude=2,
        coverage=0,34 da un 50 % de área oscura (R-S2: 40-60 %); 0,25 da ~39 % y 0,40 ~59 %.
        Medir siempre con ``dark_fraction`` sobre la imagen renderizada.
    diameter_spread : desviación relativa del diámetro (lognormal).
    margin : px añadidos alrededor de la imagen para que, tras deformar, no queden bordes
        sin motas. Por defecto 25 % del lado mayor + 10 px.
    """
    rng = np.random.default_rng(rng)
    h, w = shape
    if margin is None:
        margin = 0.25 * max(h, w) + 10.0
    x0, x1 = -0.5 - margin, w - 0.5 + margin
    y0, y1 = -0.5 - margin, h - 0.5 + margin
    area = (x1 - x0) * (y1 - y0)
    # int() necesario: con NumPy 1.x, round() de un escalar NumPy devuelve float.
    n = int(round(coverage * area / (np.pi * (diameter / 2.0) ** 2)))  # noqa: RUF046
    centers = np.column_stack([rng.uniform(x0, x1, n), rng.uniform(y0, y1, n)])
    d = diameter * rng.lognormal(mean=0.0, sigma=diameter_spread, size=n)
    sigmas = d * FWHM_TO_SIGMA
    amplitudes = np.full(n, float(amplitude))
    return SpecklePattern(centers, sigmas, amplitudes, (x0, x1, y0, y1), i_white, i_black)


def dark_fraction(image: np.ndarray, pattern: SpecklePattern | None = None) -> float:
    """Fracción de píxeles más oscuros que el punto medio entre blanco y negro (R-S2).

    Con ``pattern`` usa sus niveles nominales (imagen en fracción de pozo lleno); sin él,
    el punto medio entre los percentiles 1 y 99 de la imagen.
    """
    image = np.asarray(image, dtype=np.float64)
    if pattern is not None:
        mid = 0.5 * (pattern.i_white + pattern.i_black)
    else:
        lo, hi = np.percentile(image, [1, 99])
        mid = 0.5 * (lo + hi)
    return float(np.mean(image < mid))
