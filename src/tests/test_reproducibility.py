"""R-D5: misma semilla, mismo resultado bit a bit en la misma máquina (plan de la etapa 1, T-09).

Se comparan SHA-256 de las imágenes, de los datasets HDF5 y de la verdad de referencia, y los
resultados del núcleo con igualdad exacta. No se compara el fichero ``.rdic.h5`` completo: la
procedencia lleva la fecha UTC y HDF5 guarda metadatos internos.

La comprobación principal (``test_two_processes_identical``) lanza el mismo proceso dos veces en
intérpretes distintos, que es lo que pide R-D5; las demás lo comprueban dentro del mismo proceso.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.synthetic import Affine, Camera, generate_series, generate_speckle

SHAPE = (96, 96)
SEED = 515
STRAINS = [0.001, 0.002, 0.003, 0.004]


def sha256(a) -> str:
    """SHA-256 de un array (dtype, forma y bytes en orden C) o de un texto."""
    if isinstance(a, str):
        return hashlib.sha256(a.encode("utf-8")).hexdigest()
    a = np.ascontiguousarray(a)
    h = hashlib.sha256()
    h.update(f"{a.dtype.str}{a.shape}".encode())
    h.update(a.tobytes())
    return h.hexdigest()


def make_series(n_states: int = len(STRAINS), seed: int = SEED):
    center = ((SHAPE[1] - 1) / 2, (SHAPE[0] - 1) / 2)
    pattern = generate_speckle(SHAPE, rng=seed)
    defs = [Affine.from_strain(exx=e, eyy=-0.3 * e, center=center) for e in STRAINS[:n_states]]
    return generate_series(pattern, defs, SHAPE, Camera(), seed=seed), defs


def save_project(path: Path, images, defs) -> None:
    from richelieu_dic.io import Project

    generator = {"seed": SEED, "shape": list(SHAPE), "strains_exx": STRAINS}
    with Project.create(path, overwrite=True) as p:
        p.add_camera("cam0", bit_depth=12)
        p.append_frames("cam0", np.stack(images), timestamps=np.arange(len(images), dtype=float))
        p.set_ground_truth(0, {"type": "Translation", "ux": 0.0, "uy": 0.0}, generator)
        for k, d in enumerate(defs, start=1):
            p.set_ground_truth(k, d.describe(), generator)


def project_digests(path: Path) -> dict[str, str]:
    """SHA-256 de cada dataset de imágenes y de cada entrada de verdad de referencia."""
    from richelieu_dic.io import Project

    out = {}
    with Project.open(path) as p:
        for name in ("cam0", "cam0_timestamps"):
            out[f"images/{name}"] = sha256(p.f["images"][name][:])
        for name, g in p.f["ground_truth"].items():
            for attr in ("deformation", "generator"):
                out[f"ground_truth/{name}/{attr}"] = sha256(str(g.attrs[attr]))
    return out


def core_results(images) -> dict[str, str]:
    """ZNSSD y ZNCC de la extensión entre la referencia y cada estado, en hexadecimal exacto."""
    f = images[0].astype(np.float64)
    out = {}
    for k, img in enumerate(images[1:], start=1):
        g = img.astype(np.float64)
        out[f"znssd_{k}"] = float(core._core.znssd(f, g)).hex()
        out[f"zncc_{k}"] = float(core._core.zncc(f, g)).hex()
    return out


def run_all(workdir: Path) -> dict[str, str]:
    """Todo el proceso de una ejecución: generar, guardar, releer y correlacionar."""
    images, defs = make_series()
    digests = {f"image_{k}": sha256(img) for k, img in enumerate(images)}
    path = Path(workdir) / "serie.rdic.h5"
    save_project(path, images, defs)
    digests.update(project_digests(path))
    digests.update(core_results(images))
    return digests


# ---- 1. Imágenes: dos generaciones con la misma semilla ----


def test_series_identical_with_same_seed():
    a, _ = make_series()
    b, _ = make_series()
    assert [sha256(x) for x in a] == [sha256(x) for x in b]


def test_series_differs_with_other_seed():
    a, _ = make_series()
    b, _ = make_series(seed=SEED + 1)
    assert all(sha256(x) != sha256(y) for x, y in zip(a, b))


# ---- 2. Datasets HDF5 en dos ficheros distintos ----


def test_hdf5_datasets_identical(tmp_path):
    pytest.importorskip("h5py")
    images, defs = make_series()
    save_project(tmp_path / "a.rdic.h5", images, defs)
    images_b, defs_b = make_series()
    save_project(tmp_path / "b.rdic.h5", images_b, defs_b)
    da = project_digests(tmp_path / "a.rdic.h5")
    db = project_digests(tmp_path / "b.rdic.h5")
    assert len(da) == 2 + 2 * (len(STRAINS) + 1)
    assert da == db
    # Lo guardado es lo generado.
    assert da["images/cam0"] == sha256(np.stack(images))


# ---- 3. Núcleo C++: igualdad exacta entre llamadas ----


@pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")
def test_core_results_identical():
    images, _ = make_series()
    f = images[0].astype(np.float64)
    for img in images[1:]:
        g = img.astype(np.float64)
        assert core._core.znssd(f, g) == core._core.znssd(f, g)
        assert core._core.zncc(f, g) == core._core.zncc(f, g)
        # La copia de los datos no cambia el resultado.
        assert core._core.znssd(f.copy(), g.copy()) == core._core.znssd(f, g)


# ---- 4. La imagen k no depende de la longitud de la serie (D-015) ----


def test_image_k_independent_of_series_length():
    short, _ = make_series(n_states=2)  # 3 imágenes
    long, _ = make_series(n_states=4)  # 5 imágenes
    assert len(short) == 3 and len(long) == 5
    for k in range(3):
        assert np.array_equal(short[k], long[k])


# ---- R-D5: dos ejecuciones en procesos distintos ----

_SCRIPT = """
import json, sys
sys.path.insert(0, sys.argv[1])
import test_reproducibility as t
print(json.dumps(t.run_all(sys.argv[2]), sort_keys=True))
"""


@pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")
def test_two_processes_identical(tmp_path):
    pytest.importorskip("h5py")
    results = []
    for i in range(2):
        workdir = tmp_path / f"run{i}"
        workdir.mkdir()
        res = subprocess.run(
            [sys.executable, "-c", _SCRIPT, str(Path(__file__).parent), str(workdir)],
            check=False,
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert res.returncode == 0, res.stderr
        results.append(json.loads(res.stdout.strip().splitlines()[-1]))
    assert results[0] == results[1]
    assert len(results[0]) == 5 + 12 + 8  # imágenes, datasets HDF5 y resultados del núcleo
