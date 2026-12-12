"""R-D5: misma semilla, mismo resultado bit a bit en la misma máquina (plan de la etapa 1, T-09).

Se comparan SHA-256 de las imágenes, de los datasets HDF5 y de la verdad de referencia, y los
resultados del núcleo con igualdad exacta. No se compara el fichero ``.rdic.h5`` completo: la
procedencia lleva la fecha UTC y HDF5 guarda metadatos internos.

La comprobación principal (``test_two_processes_identical``) lanza el mismo proceso dos veces en
intérpretes distintos, que es lo que pide R-D5; las demás lo comprueban dentro del mismo proceso.

Desde la T-25 (C-9, D-060) se hace lo mismo con una correlación 2D completa: generar, ``correlate``, guardar y
releer (``test_dic2d_procesos_identicos``), y un proceso nuevo rehace cada resultado solo con el fichero
(``test_dic2d_se_rehace_desde_el_fichero``).
"""

from __future__ import annotations

import hashlib
import json
import os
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


# ---- T-25 (C-9): correlación 2D completa ----

SHAPE_2D = (192, 192)
SEMILLAS = [(40, 40), (152, 152), (40, 152)]
ARRAYS = ("x", "y", "p", "znssd", "iterations", "status", "sigma_formal")


def make_series_2d():
    """Referencia, dos estados de tracción y un giro de 15° (la semilla sale por características)."""
    c = ((SHAPE_2D[1] - 1) / 2, (SHAPE_2D[0] - 1) / 2)
    a = np.deg2rad(15.0)
    giro = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    defs = [Affine.from_strain(exx=e, eyy=-0.3 * e, center=c) for e in (0.005, 0.01)]
    defs.append(Affine(F=giro, center=c))
    return generate_series(generate_speckle(SHAPE_2D, rng=SEED), defs, SHAPE_2D, Camera(), seed=SEED)


def correlaciones_2d(images) -> list[tuple[str, int, object]]:
    """``(caso, imagen actual, resultado)``: los caminos de ``correlate`` que C-9 debe cubrir."""
    from richelieu_dic.dic2d import correlate

    roi = np.ones(SHAPE_2D, dtype=bool)
    roi[:, 90:104] = False  # dos componentes conexas
    ref = images[0]
    o1 = correlate(ref, images[1])
    return [
        ("orden1", 1, o1),
        ("orden2", 1, correlate(ref, images[1], order=2)),
        ("roi", 1, correlate(ref, images[1], roi)),
        ("giro", 3, correlate(ref, images[3])),
        ("semillas", 1, correlate(ref, images[1], seeds=SEMILLAS)),
        ("serie", 2, correlate(ref, images[2], initial=o1)),
        # rejilla y parámetros que no son los de por defecto
        ("otros", 1, correlate(ref, images[1], subset=21, step=10, grid_origin=(3, 5), tol=1e-5, degree=5)),
    ]


def resultado_digests(d: dict) -> dict[str, str]:
    """SHA-256 de los arrays, los parámetros, las entradas y la procedencia (sin la fecha) de un resultado."""
    out = {k: sha256(d[k]) for k in ARRAYS}
    out["roi"] = "None" if d["roi"] is None else sha256(d["roi"])
    prov = {k: v for k, v in d["provenance"].items() if k != "created_utc"}
    for k, v in (("grid_shape", d["grid_shape"]), ("parameters", d["parameters"]), ("inputs", d["inputs"])):
        out[k] = sha256(json.dumps(v, sort_keys=True))
    out["provenance"] = sha256(json.dumps(prov, sort_keys=True))
    return out


def run_dic2d(path: Path) -> dict[str, dict[str, str]]:
    """Generar, correlacionar, guardar, cerrar y releer. Devuelve las huellas por caso."""
    from richelieu_dic.io import Project

    images = make_series_2d()
    nombres = {}
    with Project.create(path) as p:
        p.add_camera("cam0")
        p.append_frames("cam0", np.stack(images))
        for caso, k, r in correlaciones_2d(images):
            huellas = [p.frame_sha256("cam0", i) for i in (0, k)]
            nombres[caso] = r.to_project(p, {"camera": "cam0", "frames": [0, k], "sha256": huellas})
    with Project.open(path) as p:
        return {caso: resultado_digests(p.dic2d_result(n)) for caso, n in nombres.items()}


def redo_dic2d(path: Path) -> dict[str, list[bool]]:
    """Rehace cada resultado solo con lo que hay en el fichero y compara los arrays bit a bit.

    El ``initial`` se busca por su huella entre los resultados guardados (D-060).
    """
    from richelieu_dic.dic2d import Dic2DResult, correlate
    from richelieu_dic.io import Project, image_sha256

    opciones = ("subset", "step", "order", "degree", "tol", "max_iter", "zncc_min", "grid_origin", "seeds")
    out = {}
    with Project.open(path) as p:
        guardados = {n: Dic2DResult.from_project(p, n) for n in p.results("dic2d")}
        por_huella = {r.sha256(): r for r in guardados.values()}
        for nombre, r in guardados.items():
            d = p.dic2d_result(nombre)
            ref, cur = (p.frame(d["inputs"]["camera"], i) for i in d["inputs"]["frames"])
            assert [image_sha256(ref), image_sha256(cur)] == d["inputs"]["sha256"]
            par = d["parameters"]
            ini = por_huella[par["initial_sha256"]] if par["initial"] else None
            otra = correlate(ref, cur, d["roi"], initial=ini, **{k: par[k] for k in opciones})
            iguales = [
                np.array_equal(getattr(otra, k), getattr(r, k), equal_nan=k not in ("iterations", "status"))
                for k in ARRAYS
            ]
            out[nombre] = [*iguales, json.loads(json.dumps(otra.parameters)) == par]
    return out


_SCRIPT_2D = """
import json, sys
sys.path.insert(0, sys.argv[1])
import test_reproducibility as t
print(json.dumps(getattr(t, sys.argv[2])(sys.argv[3]), sort_keys=True))
"""


def _proceso(funcion: str, path: Path, **entorno) -> dict:
    res = subprocess.run(
        [sys.executable, "-c", _SCRIPT_2D, str(Path(__file__).parent), funcion, str(path)],
        check=False,
        capture_output=True,
        text=True,
        timeout=300,
        env={**os.environ, **entorno},
    )
    assert res.returncode == 0, res.stderr
    return json.loads(res.stdout.strip().splitlines()[-1])


@pytest.fixture(scope="module")
def dos_procesos(tmp_path_factory):
    pytest.importorskip("h5py")
    d = tmp_path_factory.mktemp("dic2d")
    return d, [_proceso("run_dic2d", d / f"{i}.rdic.h5") for i in range(2)]


needs_core = pytest.mark.skipif(not core.HAVE_CORE, reason="núcleo C++ no compilado")


@needs_core
def test_dic2d_procesos_identicos(dos_procesos):
    """C-9, R-D5: arrays, parámetros, entradas y procedencia iguales en dos procesos."""
    a, b = dos_procesos[1]
    assert set(a) == {"orden1", "orden2", "roi", "giro", "semillas", "serie", "otros"}
    assert all(set(v) == {*ARRAYS, "roi", "grid_shape", "parameters", "inputs", "provenance"} for v in a.values())
    assert a == b
    assert len({v["p"] for v in a.values()}) == len(a)  # cada caso calcula algo distinto


@needs_core
def test_dic2d_un_hilo_identico(dos_procesos):
    """Con un solo hilo de BLAS y otra semilla de ``hash`` sale lo mismo (R-D5 no lo exige)."""
    d, (a, _) = dos_procesos
    uno = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "PYTHONHASHSEED": "7"}
    assert _proceso("run_dic2d", d / "un_hilo.rdic.h5", **uno) == a


@needs_core
def test_dic2d_se_rehace_desde_el_fichero(dos_procesos):
    """C-9, R-D4: lo guardado basta para rehacer cada resultado bit a bit en otro proceso."""
    out = _proceso("redo_dic2d", dos_procesos[0] / "0.rdic.h5")
    assert len(out) == 7 and all(all(v) for v in out.values()), out


@needs_core
def test_dic2d_casos_y_orden_de_las_semillas():
    """Los casos recorren los caminos previstos y el orden de las semillas dadas no cambia ningún array."""
    from richelieu_dic.dic2d import correlate

    images = make_series_2d()
    r = {caso: x for caso, _, x in correlaciones_2d(images)}
    metodos = {caso: [s["method"] for s in x.parameters["auto_seeds"]] for caso, x in r.items()}
    assert metodos["orden1"] == ["fft"] and metodos["giro"] == ["features"] and len(metodos["roi"]) == 2
    assert metodos["semillas"] == metodos["serie"] == []
    assert all((x.status == 0).mean() > 0.8 for x in r.values())
    inv = correlate(images[0], images[1], seeds=SEMILLAS[::-1])
    for k in ARRAYS:
        assert sha256(getattr(inv, k)) == sha256(getattr(r["semillas"], k)), k
