"""Genera una serie sintética de tracción uniaxial con verdad de referencia.

Uso:
    python examples/generar_serie_traccion.py salida/ --size 512 --seed 42

Crea salida/img_000.tif ... (uint16, 12 bit), salida/verdad.json y, si h5py está
instalado, salida/serie.rdic.h5 con imágenes y verdad de referencia.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from richelieu_dic import __version__
from richelieu_dic.io import save_tiff
from richelieu_dic.synthetic import Affine, Camera, generate_series, generate_speckle


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out", type=Path)
    ap.add_argument("--size", type=int, default=512)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--max-strain", type=float, default=0.005, help="exx final (0.005 = 5000 µε)")
    ap.add_argument("--steps", type=int, default=5)
    ap.add_argument("--poisson", type=float, default=0.33)
    ap.add_argument("--speckle", type=float, default=4.0, help="diámetro de mota en px (R-S1: 3-5)")
    args = ap.parse_args()

    shape = (args.size, args.size)
    center = ((args.size - 1) / 2, (args.size - 1) / 2)
    cam = Camera()
    pattern = generate_speckle(shape, diameter=args.speckle, rng=args.seed)
    strains = np.linspace(0, args.max_strain, args.steps + 1)[1:]
    defs = [Affine.from_strain(exx=e, eyy=-args.poisson * e, center=center) for e in strains]

    images = generate_series(pattern, defs, shape, cam, seed=args.seed)
    args.out.mkdir(parents=True, exist_ok=True)

    generator = {
        "software_version": __version__,
        "seed": args.seed,
        "shape": list(shape),
        "speckle": {"diameter": args.speckle, "n": pattern.n},
        "camera": cam.to_dict(),
    }
    truth = [{"frame": 0, "deformation": {"type": "Translation", "ux": 0.0, "uy": 0.0}}]
    truth += [{"frame": k + 1, "deformation": d.describe()} for k, d in enumerate(defs)]

    for k, img in enumerate(images):
        save_tiff(args.out / f"img_{k:03d}.tif", img, {"frame": k, **truth[k]})
    (args.out / "verdad.json").write_text(
        json.dumps({"generator": generator, "frames": truth}, indent=2), encoding="utf-8"
    )

    try:
        from richelieu_dic.io import Project

        with Project.create(args.out / "serie.rdic.h5", description="Tracción sintética", overwrite=True) as p:
            p.add_camera("cam0", model="sintética", bit_depth=cam.bit_depth)
            p.append_frames("cam0", np.stack(images))
            for t in truth:
                p.set_ground_truth(t["frame"], t["deformation"], generator)
        print("Proyecto HDF5 escrito")
    except ImportError:
        print("h5py no instalado: solo TIFF + JSON")
    print(f"{len(images)} imágenes en {args.out}")


if __name__ == "__main__":
    main()
