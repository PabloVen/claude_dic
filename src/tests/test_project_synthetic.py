"""Serie sintética completa guardada en .rdic.h5 y releída (plan de la etapa 1, T-08)."""

from __future__ import annotations

import json

import numpy as np
import pytest

from richelieu_dic import __version__
from richelieu_dic.synthetic import (
    Affine,
    Camera,
    Translation,
    deformation_from_dict,
    generate_series,
    generate_speckle,
    ground_truth,
)

SHAPE = (128, 128)
SEED = 20261208
STRAINS = [0.001, 0.002, 0.003]  # exx de los 3 estados de tracción
POISSON = 0.33


@pytest.fixture
def series():
    center = ((SHAPE[1] - 1) / 2, (SHAPE[0] - 1) / 2)
    cam = Camera()
    pattern = generate_speckle(SHAPE, rng=SEED)
    defs = [Affine.from_strain(exx=e, eyy=-POISSON * e, center=center) for e in STRAINS]
    images = generate_series(pattern, defs, SHAPE, cam, seed=SEED)
    all_defs = [Translation(0.0, 0.0), *defs]  # la referencia es el estado 0
    generator = {
        "software_version": __version__,
        "seed": SEED,
        "shape": list(SHAPE),
        "speckle": {"n": pattern.n},
        "camera": cam.to_dict(),
        "strains_exx": STRAINS,
        "poisson": POISSON,
    }
    return images, all_defs, generator, cam


def test_synthetic_series_roundtrip(tmp_path, series):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project
    from richelieu_dic.io.project import FORMAT_NAME, FORMAT_VERSION

    images, defs, generator, cam = series
    assert len(images) == len(defs) == 4
    load = [0.0, 1.0, 2.0, 3.0]
    path = tmp_path / "serie.rdic.h5"
    with Project.create(path, description="Tracción sintética") as p:
        p.add_camera("cam0", model="sintética", bit_depth=cam.bit_depth)
        p.append_frames("cam0", np.stack(images), timestamps=[0.0, 1.0, 2.0, 3.0])
        for k, d in enumerate(defs):
            p.set_ground_truth(k, d.describe(), generator)
        p.set_signal("load", load, unit="kN", time=[0.0, 1.0, 2.0, 3.0])

    # Puntos donde se compara la verdad de referencia: rejilla con paso de 9 px.
    Y, X = np.mgrid[0 : SHAPE[0] : 9, 0 : SHAPE[1] : 9].astype(np.float64)

    with Project.open(path) as p:
        assert p.f.attrs["format"] == FORMAT_NAME == "richelieu_dic"
        assert p.f.attrs["format_version"] == FORMAT_VERSION == "0.1"
        prov = json.loads(p.f.attrs["provenance"])
        assert prov["software"] == "richelieu_dic"
        assert prov["software_version"] == __version__
        assert {"python", "numpy", "created_utc"} <= prov.keys()

        assert p.n_frames("cam0") == len(images)
        for k, img in enumerate(images):
            back = p.frame("cam0", k)
            assert back.dtype == np.uint16
            assert np.array_equal(back, img)

        assert p.f["signals/load"][:].tolist() == load
        assert p.f["signals/load"].attrs["unit"] == "kN"

        for k, d in enumerate(defs):
            d_dict, g_dict = p.ground_truth(k)
            assert g_dict == generator
            rebuilt = deformation_from_dict(d_dict)
            assert type(rebuilt) is type(d)
            gt_orig = ground_truth(d, X, Y)
            gt_back = ground_truth(rebuilt, X, Y)
            for name in ("u", "v", "grad"):
                np.testing.assert_allclose(
                    getattr(gt_back, name), getattr(gt_orig, name), rtol=1e-12, atol=1e-12, err_msg=name
                )
        # Comprobación física del último estado: exx y eyy en el gradiente.
        H = ground_truth(deformation_from_dict(p.ground_truth(3)[0]), X, Y).grad
        np.testing.assert_allclose(H[..., 0, 0], STRAINS[-1], rtol=0, atol=1e-15)
        np.testing.assert_allclose(H[..., 1, 1], -POISSON * STRAINS[-1], rtol=0, atol=1e-15)
