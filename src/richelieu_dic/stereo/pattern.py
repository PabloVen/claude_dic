"""Placa de calibración de círculos: coordenadas nominales, numeración y marco (etapa 3, T-06; D-069 y D-075).

Marco del patrón, dextrógiro, con la placa vista de frente: origen en el centro del primer círculo (arriba a
la izquierda), X hacia la derecha, Y hacia abajo y Z hacia dentro de la placa. La pose es ``X1 = Rb·Xb + t``.

El índice de un círculo es ``fila · columnas + columna``, con fila y columna desde 0.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class CirclePattern:
    """Placa de círculos; los valores por defecto son los de la placa de 300 × 250 mm (D-012, D-069).

    ``marks``: ``(nombre, columna, fila)`` de los círculos grandes. Solo orientan: no entran en el ajuste.
    ``first_center``: centro del primer círculo en el plano, con origen en la esquina superior izquierda de la
    placa. Longitudes en mm.
    """

    columns: int = 21
    rows: int = 17
    pitch: float = 12.0
    diameter: float = 3.0
    mark_diameter: float = 6.0
    marks: tuple[tuple[str, int, int], ...] = (("O", 10, 8), ("X", 13, 8), ("Y", 10, 6))
    first_center: tuple[float, float] = (30.0, 29.0)

    def __len__(self) -> int:
        return self.columns * self.rows

    def index(self, column: int, row: int) -> int:
        """Índice del círculo de la columna y la fila dadas, desde 0."""
        if not (0 <= column < self.columns and 0 <= row < self.rows):
            raise ValueError(f"no hay círculo en (columna, fila) = ({column}, {row})")
        return row * self.columns + column

    def mark_index(self, name: str) -> int:
        """Índice de la marca ``"O"``, ``"X"`` o ``"Y"``."""
        for mark, column, row in self.marks:
            if mark == name:
                return self.index(column, row)
        raise ValueError(f"no hay ninguna marca {name!r}")

    @property
    def points(self) -> np.ndarray:
        """Centros nominales ``(n, 3)`` en el marco del patrón, por índice; ``Z = 0``."""
        row, column = np.divmod(np.arange(len(self)), self.columns)
        return np.stack([self.pitch * column, self.pitch * row, np.zeros(len(self))], axis=-1)

    @property
    def used(self) -> np.ndarray:
        """Máscara ``(n,)`` de los círculos que entran en el ajuste: todos menos las marcas."""
        used = np.ones(len(self), dtype=bool)
        used[[self.mark_index(name) for name, _, _ in self.marks]] = False
        return used

    @property
    def diameters(self) -> np.ndarray:
        """Diámetro nominal ``(n,)`` de cada círculo."""
        return np.where(self.used, self.diameter, self.mark_diameter)

    def from_drawing(self, xy) -> np.ndarray:
        """Del plano ``(..., 2)``, con origen en la esquina de la placa, al marco del patrón ``(..., 3)``."""
        xy = np.asarray(xy, dtype=np.float64)
        if xy.ndim == 0 or xy.shape[-1] != 2:
            raise ValueError(f"xy debe tener forma (..., 2); tiene {xy.shape}")
        xy = xy - self.first_center
        return np.concatenate([xy, np.zeros(xy.shape[:-1] + (1,))], axis=-1)


def check_visible_side(x, points) -> None:
    """``ValueError`` si los puntos de imagen ``x`` ``(n, 2)`` son los de la placa vista por detrás (D-075).

    ``points`` ``(n, 2)`` o ``(n, 3)``: los mismos puntos en el marco del patrón. Valen vistas parciales; las
    filas de ``x`` con ``NaN`` se ignoran.

    Con un patrón plano, una numeración reflejada ajusta tan bien como la correcta y con una rotación válida
    (``det R = +1``): la de la placa vista por detrás. Ni el determinante ni el RMS la detectan, pero sí el
    sentido en que se recorren los puntos en la imagen. Un giro de 180° no se detecta así: lo resuelven las
    marcas.
    """
    x, points = np.asarray(x, dtype=np.float64), np.asarray(points, dtype=np.float64)
    good = x.ndim == points.ndim == 2 and x.shape[1] == 2 and points.shape[1] in (2, 3)
    if not good or len(x) != len(points):
        raise ValueError(f"x y points deben ser (n, 2) y (n, 2 o 3); tienen forma {x.shape} y {points.shape}")
    seen = np.isfinite(x).all(axis=1)
    x, p = x[seen], points[seen, :2]
    if len(x) < 3:
        raise ValueError(f"hacen falta al menos 3 puntos vistos; hay {len(x)}")
    p, x = p - p.mean(axis=0), x - x.mean(axis=0)
    s = np.linalg.svd(p, compute_uv=False)
    if s[1] <= 1e-6 * s[0]:
        raise ValueError("los puntos vistos están alineados: no definen la cara de la placa")
    A = np.linalg.lstsq(p, x, rcond=None)[0]  # x ≈ p·A: parte lineal de la afinidad placa → imagen
    if np.linalg.det(A) <= 0:
        raise ValueError("la numeración es un reflejo: los puntos corresponden a la placa vista por detrás")
