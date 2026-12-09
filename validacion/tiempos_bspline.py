"""Tiempos de la B-spline y diferencias entre implementaciones (registro de T-04 y T-05).

Prefiltro de la referencia NumPy, de SciPy y del núcleo C++; 10⁶ evaluaciones en C++ (solo valor y valor
con gradiente); diferencia máxima, relativa al rango, de la referencia frente a SciPy y de C++ frente a la
referencia.

Uso: ``python validacion/tiempos_bspline.py [--sizes 512 4504] [--seed 0] [--evals 1000000]``.
Solo escribe en la consola.
"""

from __future__ import annotations

import argparse
import platform
import time

import numpy as np
import scipy
from scipy import ndimage

import richelieu_dic
from richelieu_dic import core
from richelieu_dic.dic2d import bspline_prefilter_ref, bspline_value_ref


def _timed(fn, *args, **kwargs):
    t0 = time.perf_counter()
    out = fn(*args, **kwargs)
    return out, time.perf_counter() - t0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sizes", type=int, nargs="+", default=[512, 4504])
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--points", type=int, default=5000, help="puntos de la comparación con SciPy")
    ap.add_argument("--evals", type=int, default=1_000_000, help="evaluaciones cronometradas en C++")
    args = ap.parse_args()

    print(
        f"richelieu_dic {richelieu_dic.__version__} · núcleo C++ {'sí' if core.HAVE_CORE else 'no'} · "
        f"Python {platform.python_version()} · NumPy {np.__version__} · SciPy {scipy.__version__} · "
        f"{platform.processor()}"
    )
    print(
        f"semilla {args.seed}; imagen uniforme en [0, 4095]; {args.points} puntos para comparar; "
        f"{args.evals} evaluaciones en C++ (un hilo)"
    )
    print(
        "tamaño  grado  t_ref [s]  t_scipy [s]  t_cpp [s]  ref−scipy  cpp−ref    "
        "valor 10⁶ [s]  valor+grad 10⁶ [s]"
    )
    for size in args.sizes:
        rng = np.random.default_rng(args.seed)
        img = rng.uniform(0.0, 4095.0, size=(size, size))
        span = np.ptp(img)
        x = rng.uniform(0, size - 1, args.points)
        y = rng.uniform(0, size - 1, args.points)
        xe = rng.uniform(0, size - 1, args.evals)
        ye = rng.uniform(0, size - 1, args.evals)
        for degree in (3, 5):
            c, t_ref = _timed(bspline_prefilter_ref, img, degree)
            c_sp, t_sp = _timed(ndimage.spline_filter, img, order=degree, mode="mirror")
            f = bspline_value_ref(c, x, y, degree)
            f_sp = ndimage.map_coordinates(c_sp, [y, x], order=degree, mode="mirror", prefilter=False)
            d_sp = max(np.max(np.abs(c - c_sp)), np.max(np.abs(f - f_sp))) / span
            del c_sp
            if core.HAVE_CORE:
                b, t_cpp = _timed(core._core.BSplineImage, img, degree)
                d_cpp = max(np.max(np.abs(b.coefficients - c)), np.max(np.abs(b.value(x, y) - f))) / span
                _, t_val = _timed(b.value, xe, ye)
                _, t_grad = _timed(b.value_grad, xe, ye)
                cpp = f"{t_cpp:9.3f}  {d_sp:9.2e}  {d_cpp:9.2e}  {t_val:13.3f}  {t_grad:18.3f}"
                del b
            else:
                cpp = f"{'—':>9}  {d_sp:9.2e}  {'—':>9}  {'—':>13}  {'—':>18}"
            print(f"{size:6d}  {degree:5d}  {t_ref:9.3f}  {t_sp:11.3f}  {cpp}")
            del c


if __name__ == "__main__":
    main()
