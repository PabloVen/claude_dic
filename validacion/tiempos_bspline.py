"""Tiempos del prefiltro B-spline de referencia y diferencia frente a SciPy (registro de T-04).

Uso: ``python validacion/tiempos_bspline.py [--sizes 512 4504] [--seed 0]``. Solo escribe en la consola.
"""

from __future__ import annotations

import argparse
import platform
import time

import numpy as np
import scipy
from scipy import ndimage

import richelieu_dic
from richelieu_dic.dic2d import bspline_prefilter_ref, bspline_value_ref


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sizes", type=int, nargs="+", default=[512, 4504])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--points", type=int, default=5000)
    args = ap.parse_args()

    print(
        f"richelieu_dic {richelieu_dic.__version__} · Python {platform.python_version()} · "
        f"NumPy {np.__version__} · SciPy {scipy.__version__} · {platform.processor()}"
    )
    print(f"semilla {args.seed}; imagen uniforme en [0, 4095]; {args.points} puntos en todo el dominio")
    print("tamaño  grado  prefiltro_ref [s]  spline_filter [s]  max|Δc|/rango  max|Δf|/rango")
    for size in args.sizes:
        rng = np.random.default_rng(args.seed)
        img = rng.uniform(0.0, 4095.0, size=(size, size))
        span = np.ptp(img)
        x = rng.uniform(0, size - 1, args.points)
        y = rng.uniform(0, size - 1, args.points)
        for degree in (3, 5):
            t0 = time.perf_counter()
            c = bspline_prefilter_ref(img, degree)
            t_ref = time.perf_counter() - t0
            t0 = time.perf_counter()
            c_sp = ndimage.spline_filter(img, order=degree, mode="mirror")
            t_sp = time.perf_counter() - t0
            dc = np.max(np.abs(c - c_sp)) / span
            f = bspline_value_ref(c, x, y, degree)
            f_sp = ndimage.map_coordinates(c_sp, [y, x], order=degree, mode="mirror", prefilter=False)
            df = np.max(np.abs(f - f_sp)) / span
            print(f"{size:6d}  {degree:5d}  {t_ref:17.3f}  {t_sp:17.3f}  {dc:13.2e}  {df:13.2e}")
            del c, c_sp


if __name__ == "__main__":
    main()
