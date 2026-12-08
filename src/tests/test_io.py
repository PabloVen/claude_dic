import numpy as np
import pytest

from richelieu_dic.io import load_tiff, save_tiff


def test_tiff_roundtrip(tmp_path):
    img = np.random.default_rng(0).integers(0, 4096, size=(64, 80), dtype=np.uint16)
    meta = {"camera": "cam0", "frame": 3, "nota": "señal"}
    save_tiff(tmp_path / "a.tif", img, meta)
    back, m = load_tiff(tmp_path / "a.tif")
    assert np.array_equal(back, img)
    assert m == meta


def test_tiff_rejects_float(tmp_path):
    with pytest.raises(TypeError):
        save_tiff(tmp_path / "a.tif", np.zeros((4, 4)))


def test_project_roundtrip(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    path = tmp_path / "p.rdic.h5"
    frames = np.random.default_rng(1).integers(0, 4096, size=(3, 32, 48), dtype=np.uint16)
    with Project.create(path, description="prueba") as p:
        p.add_camera("cam0", model="DMK 38UX541", bit_depth=12)
        p.append_frames("cam0", frames[:2], timestamps=[0.0, 0.5])
        p.append_frames("cam0", frames[2], timestamps=[1.0])
        p.set_signal("load", [0.0, 1.5, 3.0], unit="kN", time=[0.0, 0.5, 1.0])
        p.set_ground_truth(1, {"type": "Translation", "ux": 0.5, "uy": 0.0}, {"seed": 42})
        r = p.new_result("dic2d", {"subset": 25, "step": 8}, {"camera": "cam0"})
        r.create_dataset("u", data=np.zeros(4))
    with Project.open(path) as p:
        assert p.n_frames("cam0") == 3
        assert np.array_equal(p.frame("cam0", 2), frames[2])
        assert p.f["images/cam0_timestamps"][:].tolist() == [0.0, 0.5, 1.0]
        assert p.f["signals/load"].attrs["unit"] == "kN"
        d, g = p.ground_truth(1)
        assert d["ux"] == 0.5 and g["seed"] == 42
        assert "software_version" in p.f["results/dic2d_000"].attrs["provenance"]


def test_project_rejects_non_uint16(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    with Project.create(tmp_path / "p.rdic.h5") as p:
        p.add_camera("cam0")
        with pytest.raises(TypeError):
            p.append_frames("cam0", np.zeros((2, 4, 4)))


# ---- append_frames atómico ante timestamps erróneos (T-06, D-024) ----

BAD_TIMESTAMPS = [
    [0.0],  # longitud 1 para 2 imágenes
    [0.0, 1.0, 2.0],  # longitud 3
    [[0.0, 1.0]],  # forma (1, 2)
    0.0,  # escalar
    ["a", "b"],  # no convertible a float64
]


@pytest.mark.parametrize("bad", BAD_TIMESTAMPS)
def test_append_frames_bad_timestamps_leave_file_unchanged(tmp_path, bad):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    path = tmp_path / "p.rdic.h5"
    frames = np.random.default_rng(2).integers(0, 4096, size=(4, 16, 24), dtype=np.uint16)
    with Project.create(path) as p:
        p.add_camera("cam0")
        p.append_frames("cam0", frames[:2], timestamps=[0.0, 0.5])
        with pytest.raises(ValueError):
            p.append_frames("cam0", frames[2:], timestamps=bad)
        assert p.n_frames("cam0") == 2
        assert p.f["images/cam0_timestamps"].shape == (2,)
    with Project.open(path) as p:
        assert p.n_frames("cam0") == 2
        assert p.f["images/cam0_timestamps"][:].tolist() == [0.0, 0.5]
        assert np.array_equal(p.f["images/cam0"][:], frames[:2])


def test_append_frames_bad_timestamps_on_first_append_create_nothing(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    frames = np.zeros((2, 8, 8), dtype=np.uint16)
    with Project.create(tmp_path / "p.rdic.h5") as p:
        p.add_camera("cam0")
        with pytest.raises(ValueError):
            p.append_frames("cam0", frames, timestamps=[0.0])
        assert p.n_frames("cam0") == 0
        assert "cam0" not in p.f["images"] and "cam0_timestamps" not in p.f["images"]


def test_append_frames_without_timestamps_stores_nan(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    with Project.create(tmp_path / "p.rdic.h5") as p:
        p.add_camera("cam0")
        p.append_frames("cam0", np.zeros((3, 8, 8), dtype=np.uint16))
        assert np.isnan(p.f["images/cam0_timestamps"][:]).all()
        assert p.f["images/cam0_timestamps"].shape == (3,)


# ---- Numeración de new_result sin colisiones (T-07) ----


def test_new_result_numbering_after_deleting_one(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    with Project.create(tmp_path / "p.rdic.h5") as p:
        names = [p.new_result("dic2d", {"i": i}).name.rsplit("/", 1)[-1] for i in range(3)]
        assert names == ["dic2d_000", "dic2d_001", "dic2d_002"]
        del p.f["results/dic2d_001"]
        assert p.new_result("dic2d", {"i": 3}).name.endswith("/dic2d_003")


def test_new_result_numbering_ignores_other_names(tmp_path):
    pytest.importorskip("h5py")
    from richelieu_dic.io import Project

    with Project.create(tmp_path / "p.rdic.h5") as p:
        p.new_result("dic2d", {})  # dic2d_000
        p.new_result("stereo", {})  # stereo_000: otro tipo
        p.f["results"].create_group("dic2d_extra")  # no sigue <kind>_<nnn>
        p.f["results"].create_group("dic2d_7b")
        p.f["results"].create_group("dic2d_x_005")  # otro tipo: "dic2d_x"
        assert p.new_result("dic2d", {}).name.endswith("/dic2d_001")
        assert p.new_result("dic2d_x", {}).name.endswith("/dic2d_x_006")
        assert p.new_result("strain", {}).name.endswith("/strain_000")
