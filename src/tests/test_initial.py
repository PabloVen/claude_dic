"""Estimación inicial automática (T-11; ``dic2d/initial.py``, Anexo A.6, D-033, D-045 y D-046)."""

from __future__ import annotations

import inspect
import json
import math
import subprocess
import sys
from pathlib import Path

import cv2
import numpy as np
import pytest

from richelieu_dic import core
from richelieu_dic.dic2d import SeedError, SeedResult, estimate_seed, icgn_ref
from richelieu_dic.dic2d import initial as ini
from richelieu_dic.synthetic import Affine, Camera, Translation, generate_speckle, render_image

SIZE = 512
CENTER = (SIZE / 2, SIZE / 2)
TRUTH_TOL = 0.1  # px: IC-GN convergido a la verdad (umbral de E-10)
P0_TOL = {1: 2.25, 2: 1.75}  # px: mitad del radio de convergencia con subset 25 (D-045)


# --- Escena -----------------------------------------------------------------------------------


def _render(pattern, deformation, shape, seed) -> np.ndarray:
    return render_image(pattern, deformation, shape, Camera(), rng=np.random.default_rng(seed))


@pytest.fixture(scope="module")
def scene():
    pattern = generate_speckle((SIZE, SIZE), 4.0, rng=np.random.default_rng(2026))
    cache = {}

    def cur(deformation):
        key = json.dumps(deformation.describe() if deformation is not None else None, sort_keys=True)
        if key not in cache:
            cache[key] = _render(pattern, deformation, (SIZE, SIZE), 100 + len(cache))
        return cache[key]

    return _render(pattern, None, (SIZE, SIZE), 1), cur


def _truth(deformation, x, y, order=1) -> np.ndarray:
    u, v = deformation.displacement(np.array([float(x)]), np.array([float(y)]))
    g = deformation.grad(np.array([float(x)]), np.array([float(y)]))[0]
    p = np.zeros(6 * order)
    p[:6] = (u[0], v[0], g[0, 0], g[0, 1], g[1, 0], g[1, 1])
    return p


def _icgn(ref, cur, x, y, p0, order):
    r = icgn_ref(ref, cur, x, y, p0, order=order)
    return r.p[0], int(r.status[0])


def _uv_err(p, truth) -> float:
    return float(math.hypot(p[0] - truth[0], p[1] - truth[1]))


# --- 1. ZNCC por FFT frente a la búsqueda exhaustiva ------------------------------------------


def _exhaustive(t, w):
    th, tw = t.shape
    out = np.empty((w.shape[0] - th + 1, w.shape[1] - tw + 1))
    for i in range(out.shape[0]):
        for j in range(out.shape[1]):
            out[i, j] = core.zncc_ref(t, w[i : i + th, j : j + tw])
    return out


@pytest.mark.parametrize("offset", [0.0, 60000.0])
@pytest.mark.parametrize(("tshape", "wshape"), [((21, 21), (31, 31)), ((15, 21), (27, 29))])
def test_zncc_fft_igual_a_busqueda_exhaustiva(scene, offset, tshape, wshape):
    ref, cur = scene
    img = cur(Translation(1.3, -0.8)).astype(np.float64) + offset
    r0, c0 = 200, 150
    t = ref.astype(np.float64)[r0 : r0 + tshape[0], c0 : c0 + tshape[1]] + offset
    dr, dc = (wshape[0] - tshape[0]) // 2, (wshape[1] - tshape[1]) // 2
    w = img[r0 - dr : r0 - dr + wshape[0], c0 - dc : c0 - dc + wshape[1]]
    a = ini.zncc_fft(t, w)
    b = _exhaustive(t, w)
    assert a.shape == b.shape
    assert np.unravel_index(np.argmax(a), a.shape) == np.unravel_index(np.argmax(b), b.shape)
    assert np.max(np.abs(a - b)) <= 1e-10


def test_zncc_fft_tipos_enteros(scene):
    ref, _ = scene
    t = ref[100:121, 100:121]  # uint16
    w = ref[95:126, 95:126]
    a = ini.zncc_fft(t, w)
    assert a[5, 5] == pytest.approx(1.0, abs=1e-12)
    assert np.max(np.abs(a - _exhaustive(t, w))) <= 1e-10


def test_zncc_fft_plantilla_constante_y_ventana_constante():
    with pytest.raises(ValueError, match="constante"):
        ini.zncc_fft(np.full((5, 5), 7.0), np.random.default_rng(0).random((9, 9)))
    w = np.random.default_rng(1).random((20, 20))
    w[:, :10] = 3.0  # la mitad izquierda, constante
    c = ini.zncc_fft(np.random.default_rng(2).random((5, 5)), w)
    assert np.all(np.isnan(c[:, :6])) and np.all(np.isfinite(c[:, 6:]))
    with pytest.raises(ValueError, match="no cabe"):
        ini.zncc_fft(np.ones((7, 7)), np.ones((5, 9)))


# --- 2. Traslaciones -------------------------------------------------------------------------

TRASLACIONES = [(3.4, -2.7), (35.5, 12.2), (120.3, -80.1)]
SEMILLA = (240, 270)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("t", TRASLACIONES)
def test_traslaciones_estimate_seed(scene, t, order):
    ref, cur = scene
    d = Translation(*t)
    r = estimate_seed(ref, cur(d), *SEMILLA, order=order)
    truth = _truth(d, *SEMILLA, order)
    assert isinstance(r, SeedResult) and r.method == "fft"
    assert r.p0.shape == (6 * order,) and r.p.shape == (6 * order,)
    assert _uv_err(r.p0, truth) <= P0_TOL[order]
    assert _uv_err(r.p, truth) <= TRUTH_TOL
    assert 1.0 - r.znssd / 2.0 >= ini.ZNCC_MIN


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("t", TRASLACIONES)
def test_traslaciones_cada_metodo(scene, t, order):
    ref, cur = scene
    d = Translation(*t)
    img = cur(d)
    truth = _truth(d, *SEMILLA, order)
    u, v, c1, ratio = ini.estimate_translation_fft(ref, img, *SEMILLA)
    p_fft = np.zeros(6 * order)
    p_fft[:2] = (u, v)
    A, inliers = ini.estimate_affine_features(ref, img, *SEMILLA)
    p_feat = ini.affine_to_params(A, *SEMILLA, order)
    assert c1 > 0.9 and ratio >= ini.MIN_PEAK_RATIO and inliers >= ini.MIN_INLIERS
    # Diagnóstico, más estricto que el criterio (medido: FFT ≤ 0,032 px, características ≤ 0,0063 px):
    # detecta el signo del refinamiento parabólico y un desfase de medio píxel en los recortes.
    assert _uv_err(p_fft, truth) <= 0.1 and _uv_err(p_feat, truth) <= 0.05
    for p0 in (p_fft, p_feat):
        assert _uv_err(p0, truth) <= P0_TOL[order]
        p, st = _icgn(ref, img, *SEMILLA, p0, order)
        assert st == 0 and _uv_err(p, truth) <= TRUTH_TOL


# --- 3. Rotaciones ---------------------------------------------------------------------------

SEMILLA_ROT = (190, 320)  # fuera del centro de giro: la rotación también desplaza la semilla


@pytest.mark.parametrize("traslacion", [0.0, 50.0])
@pytest.mark.parametrize("grados", [2.0, 5.0, 10.0, -10.0])
def test_rotaciones(scene, grados, traslacion):
    ref, cur = scene
    d = Affine.from_strain(rotation=math.radians(grados), center=CENTER, t=(traslacion, 0.0))
    img = cur(d)
    truth = _truth(d, *SEMILLA_ROT)
    A, _ = ini.estimate_affine_features(ref, img, *SEMILLA_ROT)
    p0 = ini.affine_to_params(A, *SEMILLA_ROT)
    assert _uv_err(p0, truth) <= P0_TOL[1]
    assert _uv_err(p0, truth) <= 0.15  # diagnóstico; medido ≤ 0,066 px con 10°
    assert np.max(np.abs(p0[2:6] - truth[2:6])) <= 1e-3  # la afín da también las derivadas (medido ≤ 6e-5)
    p, st = _icgn(ref, img, *SEMILLA_ROT, p0, 1)
    assert st == 0 and _uv_err(p, truth) <= TRUTH_TOL
    r = estimate_seed(ref, img, *SEMILLA_ROT)
    assert _uv_err(r.p0, truth) <= P0_TOL[1] and _uv_err(r.p, truth) <= TRUTH_TOL


def test_eleccion_automatica_recurre_a_caracteristicas(scene):
    """Traslación mayor que la búsqueda de la FFT (``search`` = 30 px): solo la encuentra la afín, cuyo
    recorte en ``cur`` tiene semilado ``2R``."""
    ref, cur = scene
    d = Translation(45.0, -20.0)
    r = estimate_seed(ref, cur(d), *SEMILLA, search=30)
    truth = _truth(d, *SEMILLA)
    assert r.method == "features" and r.quality >= ini.MIN_INLIERS
    assert _uv_err(r.p0, truth) <= P0_TOL[1] and _uv_err(r.p, truth) <= TRUTH_TOL


# --- 3b. Imágenes grandes: recorte de la referencia y emparejado por bloques (D-062) ----------


def test_dos_vecinos_por_bloques_igual_que_de_una_vez():
    rng = np.random.default_rng(8)
    da = rng.integers(0, 256, (60, 128)).astype(np.float32)
    db = rng.integers(0, 256, (1000, 128)).astype(np.float32)
    db[[5, 700]] = da[0] + 1  # empate entre bloques: gana el índice menor
    idx, dist = ini._two_nearest(da, db, block=10**6)
    assert idx[0].tolist() == [5, 700] and dist[0, 0] == dist[0, 1]
    d = np.sqrt(((da[:, None].astype(float) - db[None].astype(float)) ** 2).sum(axis=2))  # exhaustivo
    np.testing.assert_array_equal(idx, np.argsort(d, axis=1, kind="stable")[:, :2])
    for block in (1, 7, 333, 999, 1000):
        i, e = ini._two_nearest(da, db, block=block)
        np.testing.assert_array_equal(i, idx)
        np.testing.assert_array_equal(e, dist)
    i, e = ini._two_nearest(da, db[:1])  # un solo candidato: no hay segundo vecino
    assert np.all(i[:, 1] == -1) and np.all(np.isinf(e[:, 1]))


def test_caracteristicas_iguales_con_cualquier_bloque(scene, monkeypatch):
    ref, cur = scene
    img = cur(Affine.from_strain(rotation=math.radians(15.0), center=CENTER))
    A, n = ini.estimate_affine_features(ref, img, 250, 262)
    monkeypatch.setattr(ini, "SIFT_BLOCK", 500)
    B, m = ini.estimate_affine_features(ref, img, 250, 262)
    assert np.array_equal(A, B) and n == m


def _espia_recortes(monkeypatch) -> list:
    formas = []
    real = ini._to_uint8
    monkeypatch.setattr(ini, "_to_uint8", lambda a: formas.append(a.shape) or real(a))
    return formas


def test_recorte_de_la_referencia(scene, monkeypatch):
    """Semilado ``R`` (o ``half_ref`` si es menor) en ``ref`` y ``2R`` en ``cur``."""
    ref, _ = scene
    grande = np.pad(ref, 256, mode="reflect")
    formas = _espia_recortes(monkeypatch)
    ini.estimate_affine_features(ref, ref, 256, 256)  # R = 128
    ini.estimate_affine_features(ref, ref, 256, 256, search=60, half_ref=128)
    ini.estimate_affine_features(grande, grande, 512, 512)  # R = 256
    ini.estimate_affine_features(grande, grande, 512, 512, half_ref=128)
    lado = [(2 * h + 1,) * 2 for h in (128, 60, 120, 256)]
    assert formas == [lado[0], (512, 512), lado[1], lado[2], lado[3], (1024, 1024), lado[0], (1024, 1024)]


def test_recorte_pequeno_y_despues_el_completo(scene, monkeypatch):
    """``estimate_seed``: si 128 px no bastan, recorte completo; con lado ≤ 512 px, un solo intento (D-062)."""
    ref, _ = scene
    grande = np.pad(ref, 256, mode="reflect")
    llamadas = []
    real = ini.estimate_affine_features

    def falla_el_pequeno(*a, half_ref=None, **k):
        llamadas.append(half_ref)
        if half_ref == 128:
            raise SeedError("el recorte pequeño no basta")
        return real(*a, half_ref=half_ref, **k)

    def sin_fft(*a, **k):
        raise SeedError("sin FFT")

    monkeypatch.setattr(ini, "estimate_translation_fft", sin_fft)
    monkeypatch.setattr(ini, "estimate_affine_features", falla_el_pequeno)
    r = estimate_seed(grande, grande, 512, 512)
    assert llamadas == [128, 256] and r.method == "features" and _uv_err(r.p, np.zeros(6)) <= TRUTH_TOL
    llamadas.clear()
    with pytest.raises(SeedError, match="no basta"):
        estimate_seed(ref, ref, 256, 256)  # R = 128: no se repite
    assert llamadas == [128]


def test_tope_de_puntos_de_la_referencia(scene, monkeypatch):
    """Con más de ``SIFT_MAX_REF`` puntos se usan los más cercanos al POI, y la afín sigue siendo buena."""
    ref, cur = scene
    d = Affine.from_strain(rotation=math.radians(15.0), center=CENTER)
    x, y = 250, 262
    usados = []
    real = ini._two_nearest
    monkeypatch.setattr(ini, "_two_nearest", lambda da, db: usados.append(da) or real(da, db))
    ini.estimate_affine_features(ref, cur(d), x, y)
    monkeypatch.setattr(ini, "SIFT_MAX_REF", 200)
    A, n = ini.estimate_affine_features(ref, cur(d), x, y)
    todos, cerca = usados
    assert len(todos) > 1000 and len(cerca) == 200 and n <= 200
    puntos = cv2.SIFT_create().detect(ini._to_uint8(ref[y - 128 : y + 129, x - 128 : x + 129]), None)
    r2 = np.array([(k.pt[0] - 128) ** 2 + (k.pt[1] - 128) ** 2 for k in puntos])
    esperados = np.sort(np.argsort(r2, kind="stable")[:200])
    assert np.array_equal(cerca, todos[esperados])
    assert _uv_err(ini.affine_to_params(A, x, y), _truth(d, x, y)) <= P0_TOL[1]


# --- 4. 50 realizaciones ---------------------------------------------------------------------

N_REAL = 50
SIZE_REAL = 256


def _realizacion(k: int, seq: np.random.SeedSequence):
    """Patrón, ruido y movimiento propios: traslación de hasta ¼ del campo por eje, rotación en ±10°."""
    s_pat, s_mov, s_ref, s_cur = seq.spawn(4)
    rng = np.random.default_rng(s_mov)
    q = SIZE_REAL / 4
    t = (0.0, 0.0) if k % 3 == 1 else tuple(rng.uniform(-q, q, 2))
    ang = 0.0 if k % 3 == 0 else math.radians(rng.uniform(-10.0, 10.0))
    c = (SIZE_REAL / 2, SIZE_REAL / 2)
    d = Affine.from_strain(rotation=ang, center=c, t=t)
    x, y = (int(v) for v in rng.integers(112, 145, 2))
    shape = (SIZE_REAL, SIZE_REAL)
    pattern = generate_speckle(shape, 4.0, margin=SIZE_REAL / 2, rng=np.random.default_rng(s_pat))
    return _render(pattern, None, shape, s_ref), _render(pattern, d, shape, s_cur), d, x, y


def test_50_realizaciones():
    metodos = []
    for k, seq in enumerate(np.random.SeedSequence(11).spawn(N_REAL)):
        ref, img, d, x, y = _realizacion(k, seq)
        r = estimate_seed(ref, img, x, y)
        truth = _truth(d, x, y)
        assert _uv_err(r.p0, truth) <= P0_TOL[1], (k, r.method)
        assert _uv_err(r.p, truth) <= TRUTH_TOL, (k, r.method)
        metodos.append(r.method)
    print("métodos:", {m: metodos.count(m) for m in set(metodos)})


# --- 5. Sin textura --------------------------------------------------------------------------


def test_sin_textura_falla_de_forma_explicita(scene):
    ref, _ = scene
    plana = np.full((SIZE, SIZE), 1000.0)
    ruido = plana + np.random.default_rng(3).normal(0.0, 2.0, plana.shape)
    for a, b in ((plana, plana), (ruido, ruido[::-1].copy()), (ref, ruido)):
        with pytest.raises(SeedError, match="sin estimación inicial"):
            estimate_seed(a, b, 256, 256)
    otra = _render(generate_speckle((SIZE, SIZE), 4.0, rng=np.random.default_rng(77)), None, (SIZE, SIZE), 5)
    with pytest.raises(SeedError):
        estimate_seed(ref, otra, 256, 256)  # imagen sin relación con la referencia
    with pytest.raises(SeedError):
        ini.estimate_translation_fft(plana, plana, 256, 256)
    with pytest.raises(SeedError):
        ini.estimate_affine_features(plana, plana, 256, 256)


# --- 6. Reproducibilidad ---------------------------------------------------------------------


def _rotada(scene):
    ref, cur = scene
    return ref, cur(Affine.from_strain(rotation=math.radians(10.0), center=CENTER, t=(50.0, 0.0)))


def test_doble_ejecucion_identica(scene):
    ref, img = _rotada(scene)
    a1 = ini.estimate_affine_features(ref, img, *SEMILLA_ROT)
    a2 = ini.estimate_affine_features(ref, img, *SEMILLA_ROT)
    assert np.array_equal(a1[0], a2[0]) and a1[1] == a2[1]
    r1 = estimate_seed(ref, img, *SEMILLA_ROT)
    r2 = estimate_seed(ref, img, *SEMILLA_ROT)
    assert np.array_equal(r1.p0, r2.p0) and np.array_equal(r1.p, r2.p) and r1.method == r2.method


def test_independiente_del_numero_de_hilos(scene):
    ref, img = _rotada(scene)
    previo = cv2.getNumThreads()
    try:
        cv2.setNumThreads(1)
        a1 = ini.estimate_affine_features(ref, img, *SEMILLA_ROT)
    finally:
        cv2.setNumThreads(previo)
    a2 = ini.estimate_affine_features(ref, img, *SEMILLA_ROT)
    assert np.array_equal(a1[0], a2[0]) and a1[1] == a2[1]


_SCRIPT = """
import json, math, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import test_initial as t
from richelieu_dic.dic2d import estimate_seed
from richelieu_dic.dic2d import initial as ini
ref, img, d, x, y = t._realizacion(2, np.random.SeedSequence(5))
A, n = ini.estimate_affine_features(ref, img, x, y)
r = estimate_seed(ref, img, x, y)
print(json.dumps([[v.hex() for v in A.ravel()], n, [v.hex() for v in r.p0], [v.hex() for v in r.p], r.method]))
"""


def test_dos_procesos_identicos():
    out = []
    for _ in range(2):
        res = subprocess.run(
            [sys.executable, "-c", _SCRIPT, str(Path(__file__).parent)],
            check=False,
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert res.returncode == 0, res.stderr
        out.append(json.loads(res.stdout.strip().splitlines()[-1]))
    assert out[0] == out[1]


# --- 7. Argumentos, afín y elección del punto semilla ----------------------------------------


def test_argumentos_invalidos(scene):
    ref, cur = scene
    img = cur(Translation(3.4, -2.7))
    with pytest.raises(ValueError):
        estimate_seed(ref, img[:-1], 256, 256)
    with pytest.raises(ValueError):
        estimate_seed(ref, img, 256.5, 256)
    with pytest.raises(ValueError):
        estimate_seed(ref, img, 5, 256)  # el subset no cabe
    for kw in ({"subset": 24}, {"subset": 3}, {"order": 3}, {"degree": 4}, {"zncc_min": 1.5}, {"search": 0}):
        with pytest.raises(ValueError):
            estimate_seed(ref, img, 256, 256, **kw)
    with pytest.raises(ValueError):
        ini.estimate_translation_fft(ref, img, 256, 256, template=20)
    with pytest.raises(ValueError):
        ini.estimate_affine_features(ref, img, 256, 256, ratio=1.0)
    with pytest.raises(ValueError):
        ini.affine_to_params(np.eye(3), 0, 0)
    with pytest.raises(ValueError):
        ini.zncc_fft(np.ones((3, 3, 1)), np.ones((5, 5)))


def test_valores_por_defecto_iguales_a_icgn_ref():
    sig = inspect.signature(icgn_ref).parameters
    assert ini.TOL == sig["tol"].default and ini.MAX_ITER == sig["max_iter"].default


@pytest.mark.parametrize("order", [1, 2])
def test_affine_to_params_exacto(order):
    d = Affine.from_strain(exx=0.02, eyy=-0.01, exy=0.005, rotation=0.3, center=(40.0, 70.0), t=(5.0, -3.0))
    c = np.asarray(d.center)
    A = np.column_stack([d.F, c - d.F @ c + np.asarray(d.t)])
    for x, y in ((0, 0), (120, 35), (300, 410)):
        p = ini.affine_to_params(A, x, y, order)
        assert np.max(np.abs(p - _truth(d, x, y, order))) <= 1e-12


def test_sssig_y_choose_seed():
    yy, xx = np.mgrid[0:60, 0:80].astype(np.float64)
    rampa = 3.0 * xx - 2.0 * yy
    s = ini.sssig(rampa, [20, 40], [20, 30], subset=11)
    assert np.allclose(s, 13.0 * 121, rtol=0, atol=1e-9)  # |∇f|² = 9 + 4 en el interior
    assert ini.choose_seed(rampa, [20, 40], [20, 30], subset=11) == 0  # empate → menor índice
    img = np.zeros((60, 80))
    img[25:36, 45:56] = np.random.default_rng(0).random((11, 11)) * 100
    assert ini.choose_seed(img, [15, 50, 30], [15, 30, 40], subset=11) == 1
    with pytest.raises(ValueError):
        ini.sssig(rampa, [3], [30], subset=11)
