"""Modelo de cámara: integración en el píxel, desenfoque óptico y ruido del sensor.

Los valores por defecto son orientativos para un sensor Pregius S de 12 bit. Deben
sustituirse por los medidos en las cámaras reales (caracterización tipo EMVA 1288).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np


@dataclass
class Camera:
    supersample: int = 5  # subpíxeles por lado para integrar la irradiancia en el píxel
    psf_sigma: float = 0.5  # desenfoque óptico gaussiano, en px (difracción + desenfoque)
    full_well: float = 10000.0  # electrones (orientativo)
    read_noise: float = 2.5  # electrones rms (orientativo)
    bit_depth: int = 12
    black_level: int = 0  # DN añadidos tras la conversión

    def __post_init__(self):
        if self.supersample < 1:
            raise ValueError("supersample >= 1")
        if not 8 <= self.bit_depth <= 16:
            raise ValueError("bit_depth entre 8 y 16")

    @property
    def max_dn(self) -> int:
        return 2**self.bit_depth - 1

    @property
    def gain(self) -> float:
        """DN por electrón: el pozo lleno corresponde al máximo del conversor."""
        return self.max_dn / self.full_well

    def digitize(
        self, fraction: np.ndarray, rng: np.random.Generator | None = None, noise: bool = True
    ) -> np.ndarray:
        """Convierte irradiancia (fracción del pozo lleno) en niveles digitales uint16.

        Ruido: disparo (Poisson) + lectura (gaussiano). Cuantización por redondeo y
        recorte a [0, max_dn]: los píxeles saturados quedan en max_dn.
        """
        electrons = np.clip(np.asarray(fraction, dtype=np.float64), 0.0, None) * self.full_well
        if noise:
            rng = np.random.default_rng(rng)
            electrons = rng.poisson(electrons).astype(np.float64)
            electrons += rng.normal(0.0, self.read_noise, size=electrons.shape)
        dn = np.rint(electrons * self.gain) + self.black_level
        return np.clip(dn, 0, self.max_dn).astype(np.uint16)

    def noise_std_dn(self, fraction: float | np.ndarray) -> np.ndarray:
        """Desviación típica teórica del ruido en DN (sin cuantización)."""
        e = np.asarray(fraction, dtype=np.float64) * self.full_well
        return np.sqrt(e + self.read_noise**2) * self.gain

    def to_dict(self) -> dict:
        return asdict(self)
