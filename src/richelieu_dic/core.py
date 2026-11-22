"""Acceso al núcleo C++ con implementaciones NumPy de referencia.

Cada función del núcleo tiene aquí su versión NumPy (sufijo ``_ref``). Las versiones de
referencia son la especificación: los tests comparan ambas, y la de C++ solo existe
para ganar velocidad.
"""

from __future__ import annotations

import numpy as np

try:
    from . import _core  # módulo compilado (pybind11)

    HAVE_CORE = True
except ImportError:  # paquete sin compilar: solo referencia NumPy
    _core = None
    HAVE_CORE = False


def zncc_ref(f: np.ndarray, g: np.ndarray) -> float:
    """Correlación cruzada normalizada de media cero (referencia NumPy)."""
    f = np.asarray(f, dtype=np.float64).ravel()
    g = np.asarray(g, dtype=np.float64).ravel()
    if f.size != g.size:
        raise ValueError("f y g deben tener el mismo número de elementos")
    if f.size < 2:
        raise ValueError("se necesitan al menos 2 muestras")
    df = f - f.mean()
    dg = g - g.mean()
    nf = np.sqrt(np.sum(df * df))
    ng = np.sqrt(np.sum(dg * dg))
    if nf == 0.0 or ng == 0.0:
        raise ValueError("subset de intensidad constante")
    return float(np.sum(df * dg) / (nf * ng))


def znssd_ref(f: np.ndarray, g: np.ndarray) -> float:
    """Criterio ZNSSD = 2 (1 - ZNCC) (referencia NumPy)."""
    return 2.0 * (1.0 - zncc_ref(f, g))


def znssd(f: np.ndarray, g: np.ndarray) -> float:
    """ZNSSD con el núcleo C++ si está compilado; si no, con la referencia NumPy."""
    if HAVE_CORE:
        return float(_core.znssd(f, g))
    return znssd_ref(f, g)


def zncc(f: np.ndarray, g: np.ndarray) -> float:
    if HAVE_CORE:
        return float(_core.zncc(f, g))
    return zncc_ref(f, g)
