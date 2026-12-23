"""Generador de la placa de círculos (T-07, D-077) y las piezas de la campaña E-17."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import tracemalloc
from pathlib import Path

import numpy as np
import pytest

from richelieu_dic.stereo import CirclePattern, project_ref, rotation_matrix_ref
from richelieu_dic.synthetic import (
    Camera,
    Lens,
    Plate,
    plate_series_truth,
    project_plate,
    render_plate_irradiance,
    render_plate_pair,
)
from richelieu_dic.synthetic import plate as gen

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

eg = pytest.importorskip("validacion.error_generador_placa", reason="sin la carpeta validacion/")

SHAPE = (4504, 4504)
WHITE_DN, BLACK_DN = gen.WHITE * 4095 + 240, gen.BLACK * 4095 + 240
FRONT = np.array([12774.0, 12774.0, 100.0, 80.0, 0, 0, 0, 0, 0])


def one_circle(diameter=3.0, z=0.0):
    return Plate([[0.0, 0.0, z]], [diameter])


def small_setup(size=600, n=6):
    """Par con una imagen pequeña alrededor del centro de la placa y los ``n`` círculos más cercanos."""
    params = eg.par()
    params[[2, 3, 11, 12]] = (size - 1) / 2
    full = Plate.from_pattern()
    near = np.argsort(np.hypot(*(full.points - eg.CENTRO)[:, :2].T))[:n]
    return Plate(full.points[near], full.diameters[near]), params, (size, size)


# --- Lens y Plate -------------------------------------------------------------------------------------------


def test_lens_thin_lens():
    """El círculo de confusión, por la distancia imagen de la lente delgada."""
    lens = Lens()
    Z = np.array([800.0, 950.0, 1000.0, 1200.0])

    def image_distance(z):
        return 1.0 / (1.0 / lens.focal_length - 1.0 / z)

    v, vz = image_distance(lens.focus_distance), image_distance(Z)
    expected = lens.focal_length / lens.f_number * np.abs(v - vz) / vz / lens.pixel_size
    assert lens.blur_diameter(Z) == pytest.approx(expected, rel=1e-9, abs=1e-9)
    assert lens.blur_diameter(1000.0) == 0.0


@pytest.mark.parametrize("kw", [{"f_number": 0.0}, {"pixel_size": np.nan}, {"focus_distance": 35.0}])
def test_lens_invalid(kw):
    with pytest.raises(ValueError):
        Lens(**kw)


def test_plate_nominal():
    pattern, plate = CirclePattern(), Plate.from_pattern()
    assert np.array_equal(plate.points, pattern.points)
    assert np.array_equal(plate.diameters, pattern.diameters)
    assert plate.points.shape == (357, 3)
    with pytest.raises(ValueError):
        plate.points[0, 0] = 1.0


def test_plate_manufacturing_errors():
    X0 = CirclePattern().points
    X = Plate.from_pattern(scale=(1e-3, -2e-3)).points
    assert X[:, 0] == pytest.approx(X0[:, 0] * 1.001)
    assert X[:, 1] == pytest.approx(X0[:, 1] * 0.998)

    X = Plate.from_pattern(arrow=0.3).points
    centre = np.all(X[:, :2] == eg.CENTRO[:2], axis=1)
    assert X[centre, 2] == pytest.approx(0.3)
    assert X[[0, 20, 336, 356], 2] == pytest.approx(0.0, abs=1e-15)
    assert np.array_equal(X[:, :2], X0[:, :2])

    a, b = (Plate.from_pattern(position_sigma=0.02, rng=4).points for _ in range(2))
    assert np.array_equal(a, b)
    assert (a - X0)[:, :2].std() == pytest.approx(0.02, rel=0.1)
    assert np.all(a[:, 2] == 0)
    with pytest.raises(ValueError, match="rng"):
        Plate.from_pattern(position_sigma=0.02)


@pytest.mark.parametrize(
    ("points", "diameters"),
    [
        ([[0, 0]], [1]),
        ([[0, 0, 0]], [1, 2]),
        ([[0, 0, np.nan]], [1]),
        ([[0, 0, 0]], [0]),
        (np.empty((0, 3)), []),
    ],
)
def test_plate_invalid(points, diameters):
    with pytest.raises(ValueError):
        Plate(points, diameters)


# --- Verdad -------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("camera", [1, 2])
def test_truth_against_polygon(camera):
    """Centroide de un polígono de 20 000 lados proyectado con ``project_ref``."""
    plate = Plate.from_pattern(arrow=0.5)
    q, rvec, T = gen._pose_in_camera(eg.par(), eg.pose(30.0), camera)
    view = project_plate(plate, q, rvec, T, SHAPE)
    assert np.array_equal(view.centers, project_ref(plate.points, q, rvec, T))
    a = 2 * np.pi * np.arange(20000) / 20000
    for i in (0, 178, 340):
        ring = np.stack([np.cos(a), np.sin(a), 0 * a], axis=-1) * plate.diameters[i] / 2
        x = project_ref(plate.points[i] + ring, q, rvec, T) - view.centers[i]
        y = np.roll(x, -1, axis=0)
        cross = x[:, 0] * y[:, 1] - y[:, 0] * x[:, 1]
        centroid = ((x + y) * cross[:, None]).sum(axis=0) / (3 * cross.sum())
        assert np.abs(view.centers[i] + centroid - view.centroids[i]).max() <= 1e-7
    assert np.hypot(*(view.centroids - view.centers).T).max() > 0.01  # la excentricidad no es despreciable
    Xc = plate.points @ rotation_matrix_ref(rvec).T + T
    assert view.depth == pytest.approx(Xc[:, 2], abs=1e-9)


def test_visible_needs_the_whole_circle():
    """Círculo de radio 19,161 px centrado en (100, 80): el borde de la imagen está en ``w − 0,5``."""
    r = 12774.0 * 1.5 / 1000.0
    T = np.array([0.0, 0.0, 1000.0])
    for w, ok in ((int(np.ceil(100 + r + 0.5)), True), (int(np.floor(100 + r + 0.5)), False)):
        assert project_plate(one_circle(), FRONT, np.zeros(3), T, (200, w)).visible[0] == ok
        assert project_plate(one_circle(), FRONT, np.zeros(3), T, (w - 20, 200)).visible[0] == ok
    # borde izquierdo en −0,4 y −0,6; borde derecho en 199,4 y 199,6
    for shift, ok in ((r - 100.4, True), (r - 100.6, False), (99.4 - r, True), (99.6 - r, False)):
        q = FRONT.copy()
        q[2] += shift
        assert project_plate(one_circle(), q, np.zeros(3), T, (200, 200)).visible[0] == ok


# --- Render -------------------------------------------------------------------------------------------------


def test_front_view_closed_form():
    """Círculo de frente: simétrico alrededor del píxel (100, 80), con el área y los niveles exactos."""
    cam = Camera(psf_sigma=0.7)
    args = (FRONT, np.zeros(3), np.array([0.0, 0.0, 1000.0]), (161, 201), cam)
    image = render_plate_irradiance(one_circle(), *args, i_white=1.0, i_black=0.0)
    D = 1.0 - image
    assert D.sum() == pytest.approx(np.pi * (12.774 * 1.5) ** 2, rel=1e-12)
    assert np.abs(D - D[:, ::-1]).max() <= 1e-12
    assert np.abs(D - D[::-1]).max() <= 1e-12
    assert D[80, 100] == pytest.approx(1.0, abs=1e-12)
    assert D.min() >= -1e-12
    # perfil por el centro frente a la integral directa en una malla fina
    x = np.linspace(-26, 26, 52 * 40 + 1)
    disc = (np.hypot(*np.meshgrid(x, x)) <= 12.774 * 1.5).astype(float)
    k = gen._pixel_kernel(x, 0.7) / 40
    for px in (17, 19, 21):
        value = k @ disc @ (gen._pixel_kernel(x - px, 0.7) / 40)
        assert D[80, 100 + px] == pytest.approx(value, abs=2e-3)


def test_kernels_are_consistent():
    t, h = np.linspace(-4, 4, 81), 1e-5
    for s in (0.5, 2.0):
        K, k = gen._pixel_primitive, gen._pixel_kernel
        assert (K(t + h, s) - K(t - h, s)) / (2 * h) == pytest.approx(k(t, s), abs=1e-9)
        assert (k(t + h, s) - k(t - h, s)) / (2 * h) == pytest.approx(gen._pixel_slope(t, s), abs=1e-9)
        assert K(np.array([-20.0, 20.0]), s) == pytest.approx([0.0, 1.0], abs=1e-12)


def test_image_border_crops():
    """Una imagen que corta la placa es el recorte de otra mayor; fuera de los círculos, blanco."""
    plate, params, _ = small_setup(n=9)
    q, rvec, T = gen._pose_in_camera(params, eg.pose(20.0), 2)
    big = render_plate_irradiance(plate, q, rvec, T, (600, 600), Camera(), Lens())
    r, c = 140, 135
    q[2:4] -= [c, r]
    small = render_plate_irradiance(plate, q, rvec, T, (300, 310), Camera(), Lens())
    assert np.abs(small - big[r : r + 300, c : c + 310]).max() <= 1e-10
    edge = np.r_[small[0], small[-1], small[:, 0], small[:, -1]]
    assert edge.min() < 0.3 < gen.WHITE - 1e-6 < edge.max()  # hay círculos cortados
    q[2] += 1e5
    assert np.all(render_plate_irradiance(plate, q, rvec, T, (50, 60), Camera(), Lens()) == gen.WHITE)


@pytest.mark.parametrize("focus", [900.0, 1000.0])
def test_blur_follows_depth(focus):
    """Anchura del borde: ``σ² = psf² + (diámetro/4)²``, medida en el perfil de un círculo de frente."""
    lens, Z = Lens(focus_distance=focus), 1000.0
    big = one_circle(12.0)
    q = FRONT.copy()
    image = render_plate_irradiance(
        big, q, np.zeros(3), [0, 0, Z], (161, 201), Camera(), lens, i_white=1.0, i_black=0.0
    )
    edge = np.diff(image[80, 100:201])  # derivada del borde: gaussiana ⊗ píxel ⊗ diferencia (1/12 cada uno)
    x = np.arange(len(edge))
    var = edge @ (x - edge @ x / edge.sum()) ** 2 / edge.sum()
    expected = 0.25 + (lens.blur_diameter(Z) / 4) ** 2 + 2 / 12
    assert var == pytest.approx(expected, rel=0.02)


def test_pair_uses_the_second_camera_pose():
    """La imagen 2 está donde dicen ``X2 = R·X1 + T`` y los intrínsecos de la cámara 2."""
    plate, params, shape = small_setup()
    params[9:14] += [30.0, -20.0, 12.0, -7.0, 0.01]
    rvec, t = eg.pose(15.0)
    images = render_plate_pair(plate, params, (rvec, t), shape, eg.DMK, Lens(), seed=0, noise=False)
    X1 = plate.points @ rotation_matrix_ref(rvec).T + t
    poses = ((params[:9], np.zeros(3), np.zeros(3)), (params[9:18], params[18:21], params[21:]))
    for image, (q, r, T) in zip(images, poses, strict=True):
        assert image.dtype == np.uint16
        dark = WHITE_DN - image.astype(float)
        for c, d in zip(project_ref(X1, q, r, T), plate.diameters, strict=True):
            i, j = np.rint(c[::-1]).astype(int)
            w = int(d * 6.387 * 1.15) + 6
            win = dark[i - w : i + w + 1, j - w : j + w + 1]
            y, x = np.indices(win.shape) - w
            found = np.array([j + (x * win).sum() / win.sum(), i + (y * win).sum() / win.sum()])
            assert np.abs(found - c).max() <= 0.06  # excentricidad y cuantización


def test_levels_and_noise():
    plate, params, shape = small_setup(n=1)
    args = (plate, params, eg.pose(0.0), shape, eg.DMK, Lens())
    images = np.array([render_plate_pair(*args, seed=5, view=v)[0] for v in range(8)], dtype=float)
    ideal = render_plate_irradiance(plate, params[:9], *eg.pose(0.0), shape, eg.DMK, Lens())
    for level, dn in ((gen.WHITE, WHITE_DN), (gen.BLACK, BLACK_DN)):
        zone = images[:, np.abs(ideal - level) < 1e-9]
        assert zone.size > 5000
        assert zone.mean() == pytest.approx(dn, rel=1e-3)
        assert zone.std() == pytest.approx(np.hypot(eg.DMK.noise_std_dn(level), 12**-0.5), rel=0.02)
    assert WHITE_DN < 2700  # zona lineal de las cámaras (D-065)


# --- Semillas, reproducibilidad y memoria -------------------------------------------------------------------


def test_seeds():
    plate, params, shape = small_setup(size=300, n=2)

    def pair(**kw):
        return render_plate_pair(plate, params, eg.pose(10.0), shape, eg.DMK, Lens(), **kw)

    def noise(**kw):
        return [a.astype(float) - b for a, b in zip(pair(**kw), pair(seed=0, noise=False), strict=True)]

    base = noise(seed=1, view=3)
    assert all(np.array_equal(a, b) for a, b in zip(base, noise(seed=1, view=3), strict=True))
    others = [base[1], *noise(seed=1, view=4), *noise(seed=2, view=3)]
    assert all(abs(np.corrcoef(base[0].ravel(), o.ravel())[0, 1]) < 0.02 for o in others)


def test_noise_blocks_are_independent():
    """El ruido se añade por bloques de 256 filas: en una imagen blanca no se repite de uno a otro."""
    plate, params, _ = small_setup(n=1)
    params[[2, 11]] = 1e5  # la placa queda fuera
    image = render_plate_pair(plate, params, eg.pose(0.0), (512, 300), eg.DMK, seed=3)[0].astype(float)
    assert abs(np.corrcoef(image[:256].ravel(), image[256:].ravel())[0, 1]) < 0.02


CODE = """
import hashlib, sys
sys.path[:0] = sys.argv[1:]
import test_plate as t
print(t.digest())
"""


def digest() -> str:
    """Huella de la imagen ideal y del par con ruido."""
    plate, params, shape = small_setup(size=900, n=20)
    h = hashlib.sha256()
    for k in (1, 2):
        cam = gen._pose_in_camera(params, eg.pose(25.0), k)
        h.update(render_plate_irradiance(plate, *cam, shape, eg.DMK, Lens()).tobytes())
    for image in render_plate_pair(plate, params, eg.pose(25.0), shape, eg.DMK, Lens(), seed=9):
        h.update(image.tobytes())
    return h.hexdigest()


def test_same_bits_in_other_processes_and_threads():
    runs = [
        subprocess.Popen(
            [sys.executable, "-c", CODE, str(RAIZ), str(Path(__file__).parent)],
            env={**os.environ, "OPENBLAS_NUM_THREADS": n},
            stdout=subprocess.PIPE,
            text=True,
        )
        for n in ("1", "8")
    ]
    out = [r.communicate(timeout=120)[0].strip() for r in runs]
    assert [r.returncode for r in runs] == [0, 0]
    assert out == [digest()] * 2


def test_memory_full_size():
    """Par de 4504 × 4504 px con ruido: pico ≤ 500 MB. Lo fija el tamaño de la imagen, no los círculos."""
    full = Plate.from_pattern()
    plate = Plate(full.points[::60], full.diameters[::60])
    tracemalloc.start()
    try:
        images = render_plate_pair(plate, eg.par(), eg.pose(20.0), SHAPE, eg.DMK, Lens(), seed=1)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert images[1].shape == SHAPE
    assert peak <= 500e6


# --- Verdad de la serie -------------------------------------------------------------------------------------


def test_series_truth_round_trip():
    """Del JSON sale la misma verdad y la misma imagen, bit a bit."""
    plate, params, shape = small_setup(size=300, n=3)
    plate = Plate(plate.points + [0.01, 0.0, 0.1], plate.diameters)
    poses = [eg.pose(a) for a in (0.0, 20.0)]
    truth = plate_series_truth(plate, params, poses, shape, eg.DMK, Lens(), seed=7)
    d = json.loads(json.dumps(truth, allow_nan=False))
    assert d == truth
    assert len(d["camera_param_names"]) == 24 and len(d["views"]) == 2
    again = (
        Plate(**d["plate"]),
        np.array(d["camera_params"]),
        [(v["rvec"], v["t"]) for v in d["views"]],
        tuple(d["image_shape"]),
        Camera(**d["camera"]),
        Lens(**d["lens"]),
    )
    assert plate_series_truth(*again, seed=d["seed"]) == truth
    a = render_plate_pair(plate, params, poses[1], shape, eg.DMK, Lens(), seed=7, view=1)
    b = render_plate_pair(again[0], again[1], again[2][1], *again[3:], seed=d["seed"], view=1)
    assert all(np.array_equal(x, y) for x, y in zip(a, b, strict=True))
    for k in (1, 2):
        view = project_plate(plate, *gen._pose_in_camera(params, poses[1], k), shape)
        for name in ("centers", "centroids", "depth", "visible"):
            assert np.array_equal(d["views"][1][f"camera{k}"][name], getattr(view, name))
    assert plate_series_truth(plate, params, poses, shape, eg.DMK, seed=7)["lens"] is None


# --- Errores ------------------------------------------------------------------------------------------------


def test_errors():
    shape, T = (100, 100), [0.0, 0.0, 1000.0]
    turned = [0.0, np.pi, 0.0]  # se ve por detrás
    for f in (
        lambda r, t: project_plate(one_circle(), FRONT, r, t, shape),
        lambda r, t: render_plate_irradiance(one_circle(), FRONT, r, t, shape, Camera()),
    ):
        with pytest.raises(ValueError, match="por detrás"):
            f(turned, T)
        with pytest.raises(ValueError, match="detrás de la cámara"):
            f(np.zeros(3), [0.0, 0.0, -1000.0])
        with pytest.raises(ValueError, match="no se puede proyectar"):
            f([0.0, 1.5, 0.0], [0.0, 0.0, 1.0])  # el plano de la cámara corta el círculo
    with pytest.raises(ValueError, match="psf_sigma"):
        render_plate_irradiance(one_circle(), FRONT, np.zeros(3), T, shape, Camera(psf_sigma=0.0))
    with pytest.raises(ValueError, match=r"\(24,\)"):
        render_plate_pair(one_circle(), np.zeros(23), (np.zeros(3), T), shape, Camera(), seed=0)


# --- Campaña E-17 -------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def campaign():
    return eg.campana(("cinco",), (30.0,), (1100.0,), mallas=(3, 9), procesos=1, shape_coste=None)


def test_generator_error(campaign):
    """Las dos cámaras a 30° y 1100 mm, con distorsión: ≤ 0,002 px, y mucho menos con la malla de 9."""
    r = campaign["resumen"]
    assert len(campaign["casos"]) == 2
    assert r["cumple"] and r["converge"]
    assert r["analitico"] <= 2e-5
    assert r["malla"]["9"] <= 2e-4 < r["malla"]["3"]
    assert r["elipse"] <= 1e-4
    assert r["por_inclinacion"]["30.0"]["desenfoque_variable"] > 2e-3  # por eso lo incluye el generador


def test_campaign_output(campaign):
    json.dumps(campaign, allow_nan=False)
    assert "Cumple (≤ 0.002 px): True" in eg.tabla(campaign)
    cost = eg.coste((256, 256), Plate([eg.CENTRO], [6.0]))
    assert cost["s_por_imagen"] > 0 and cost["pico_mb_par"] > 0
    assert "256 × 256 px con ruido" in eg.tabla({**campaign, "coste": cost})


def test_grid_map_inverts_the_projection():
    cam = gen._pose_in_camera(eg.par(), eg.pose(-30.0), 2)
    X = Plate.from_pattern(arrow=0.4).points[[0, 100, 200]]
    for p in X:
        assert eg.imagen_a_placa(project_ref(p, *cam), *cam, p[2]) == pytest.approx(p[:2], abs=1e-8)


def test_displacement_estimate():
    """Un desplazamiento conocido de 0,002 px se mide como tal."""
    T = np.array([0.0, 0.0, 1000.0])
    q = FRONT.copy()
    a = render_plate_irradiance(one_circle(), q, np.zeros(3), T, (161, 201), Camera())
    q[2:4] += [0.0016, 0.0012]
    b = render_plate_irradiance(one_circle(), q, np.zeros(3), T, (161, 201), Camera())
    assert eg.desplazamiento(a, b) == pytest.approx(0.002, rel=0.25)
