"""Corrección de extrínsecos con puntos emparejados (etapa 3, T-15; D-070, D-080)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

from richelieu_dic.stereo import (
    correct_extrinsics,
    epipolar_residual_ref,
    extrinsics,
    project_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
)

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import aceptacion_calibracion as ac

P0 = ac.par()  # montaje de D-072
COV = ac.AjusteLineal(ac.placa("nominal"), P0, ac.vistas(P0)).cov  # calibración con 25 vistas de la placa
NULA = np.zeros((24, 24))  # calibración exacta
SD = np.sqrt(np.diag(COV))
FACTOR = SD[:, None] * np.linalg.cholesky(COV / SD / SD[:, None])
W = np.array([2e-4, -3e-4, 1e-4, -1e-4, 3e-4, 2e-4])


def _gira(p, w):
    """Escrito aparte: R' = R2·R·R1ᵀ y T' = R2·T."""
    R1, R2 = rotation_matrix_ref(w[:3]), rotation_matrix_ref(w[3:])
    return np.r_[p[:18], rotation_vector_ref(R2 @ rotation_matrix_ref(p[18:21]) @ R1.T), R2 @ p[21:]]


def _puntos(p, ancho=300.0, alto=300.0, paso=10.0):
    x, y = np.meshgrid(np.arange(-ancho / 2, ancho / 2, paso), np.arange(-alto / 2, alto / 2, paso))
    X = np.stack([x, y, 1000.0 + 0.2 * x + x**2 / 800.0], axis=-1).reshape(-1, 3)
    return project_ref(X, p[:9]), project_ref(X, p[9:18], p[18:21], p[21:])


def _ruido(x1, x2, sigma, semilla):
    rng = np.random.default_rng(semilla)
    return x1 + rng.normal(0, sigma, x1.shape), x2 + rng.normal(0, sigma, x2.shape)


def _sin_conjunto(w, p=P0):
    """Quita el giro conjunto alrededor de la base, que no se ve."""
    Q = extrinsics._observable(p)
    return Q @ (Q.T @ w)


def test_giro_exacto():
    """Sin ruido y con la calibración exacta, recupera el giro de cada cámara y los parámetros."""
    x1, x2 = _puntos(_gira(P0, W))
    r = correct_extrinsics(x1, x2, P0, NULA, drift=1.0)
    assert r.applied and r.reasons == () and r.significant
    np.testing.assert_allclose(np.r_[r.rotation1, r.rotation2], _sin_conjunto(W), rtol=0, atol=2e-8)
    assert np.abs(epipolar_residual_ref(x1, x2, r.params)).max() < 1e-6
    np.testing.assert_array_equal(r.params[:18], P0[:18])
    assert np.linalg.norm(r.params[21:]) == pytest.approx(np.linalg.norm(P0[21:]), rel=1e-13)
    # la forma triangulada es la cierta, girada con la cámara 1
    a, b = triangulate_ref(x1, x2, r.params).X, triangulate_ref(x1, x2, _gira(P0, W)).X
    d = np.linalg.norm(a[1:] - a[:-1], axis=1) / np.linalg.norm(b[1:] - b[:-1], axis=1) - 1
    assert np.abs(d).max() < 1e-7


def test_giro_conjunto_no_se_ve():
    t = P0[21:] / np.linalg.norm(P0[21:])
    w = 1e-3 * np.r_[rotation_matrix_ref(P0[18:21]).T @ t, t]
    x1, x2 = _puntos(P0)
    assert np.abs(epipolar_residual_ref(x1, x2, _gira(P0, w))).max() < 1e-9
    np.testing.assert_allclose(_sin_conjunto(w), 0.0, atol=1e-15)
    Q = extrinsics._observable(P0)
    np.testing.assert_allclose(Q.T @ Q, np.eye(5), atol=1e-14)


def _al_reves(p):
    """El mismo par con las cámaras intercambiadas."""
    R = rotation_matrix_ref(p[18:21]).T
    return np.r_[p[9:18], p[:9], rotation_vector_ref(R), -R @ p[21:]]


@pytest.mark.parametrize("al_reves", [False, True])
def test_derivadas(al_reves):
    """``H`` es la derivada del residuo respecto a los 24 parámetros, y el residuo, el de Sampson."""
    x1, x2 = _puntos(_gira(P0, 0.02 * W), paso=60.0)
    p = P0
    if al_reves:
        x1, x2, p = x2, x1, _al_reves(P0)
    _, e, H = extrinsics._linearize(x1, x2, p)
    # en px con distorsión; el de Sampson, sin ella
    np.testing.assert_allclose(e, epipolar_residual_ref(x1, x2, p), rtol=1.5e-2, atol=1e-7)
    pasos = np.r_[np.tile([1e-2] * 4 + [1e-5, 1e-4, 1e-6, 1e-6, 1e-3], 2), [1e-7] * 3, [1e-3] * 3]
    for k, h in enumerate(pasos):
        d = h * np.eye(24)[k]
        num = (extrinsics._linearize(x1, x2, p + d)[1] - extrinsics._linearize(x1, x2, p - d)[1]) / (2 * h)
        np.testing.assert_allclose(
            H[:, k], num, rtol=2e-3, atol=2e-3 * np.abs(H[:, k]).max() + 1e-12, err_msg=str(k)
        )


def test_signo_del_residuo(monkeypatch):
    """El signo del vector singular es arbitrario: no puede cambiar el resultado."""
    x1, x2 = _puntos(_gira(P0, 0.02 * W), paso=60.0)
    esperado = extrinsics._linearize(x1, x2, P0)
    svd = np.linalg.svd

    def otro_signo(a, *args, **kw):
        U, S, Vt = svd(a, *args, **kw)
        return U * np.where(np.arange(len(U)) % 2, 1.0, -1.0)[:, None, None], S, Vt

    monkeypatch.setattr(np.linalg, "svd", otro_signo)
    for a, b in zip(extrinsics._linearize(x1, x2, P0), esperado, strict=True):
        np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("drift", [2e-5, 1.0])
def test_covarianza_y_p_valor_exactos(drift):
    """Con la calibración exacta hay fórmula cerrada: información de los puntos más la previa."""
    x1, x2 = _ruido(*_puntos(P0, 40.0, 240.0, 4.0), 0.005, 21)
    r = correct_extrinsics(x1, x2, P0, NULA, drift=drift, max_scale_u=1.0)
    H = extrinsics._linearize(x1, x2, r.params)[2]
    Q = extrinsics._observable(P0)
    w = np.r_[r.rotation1, r.rotation2]
    U = extrinsics._rotation_jac(P0, w) @ Q
    informacion = (H @ U).T @ (H @ U) / (r.correlation * r.sigma**2)
    P = np.linalg.inv(informacion + np.eye(5) / drift**2)
    np.testing.assert_allclose(r.cov, U @ P @ U.T, rtol=1e-3, atol=1e-6 * np.abs(r.cov).max())
    if drift == 1.0:  # sin previa, el estadístico es el de mínimos cuadrados
        b = Q.T @ w
        assert r.p_value == pytest.approx(chi2.sf(b @ informacion @ b, 5), rel=1e-3)


def test_residuo_que_el_modelo_no_explica():
    """Un residuo suave no entra en el ruido de un punto, pero sí en la incertidumbre."""
    x1, x2 = _ruido(*_puntos(P0, paso=5.0), 0.004, 22)
    r = correct_extrinsics(x1, x2, P0, NULA)
    x2[:, 1] += 0.03 * np.sin(x1[:, 0] / 500.0) * np.sin(x1[:, 1] / 500.0)
    s = correct_extrinsics(x1, x2, P0, NULA)
    todo = 1.4826 * np.median(np.abs(epipolar_residual_ref(x1, x2, P0)))
    assert s.sigma < 0.6 * todo and s.rejected < 0.01 * s.points
    assert s.correlation > 10 * r.correlation and s.scale_u_added > 3 * r.scale_u_added


def test_longitudes_de_la_escala():
    """Cuentan solo las de más de media extensión, y solo lo que se añade a la calibración."""
    x1, x2 = _puntos(P0, paso=20.0)
    X = triangulate_ref(x1, x2, P0).X
    zona = np.arange(len(X))
    g = 0.1 * np.eye(24)[4]  # k1 de la cámara 1: cambia más la escala en los bordes
    extra = np.outer(g, g)
    assert extrinsics._scale_u_added(X, zona, P0, COV, COV) == 0.0
    i, j = np.triu_indices(len(X), 1)
    L = np.linalg.norm(X[i] - X[j], axis=1)
    Y = triangulate_ref(x1, x2, P0 + 1e-3 * g).X
    cambio = 1e3 * np.abs(np.linalg.norm(Y[i] - Y[j], axis=1) / L - 1)
    largas = L > 0.5 * L.max()
    assert cambio.max() > 1.01 * cambio[largas].max()
    obtenido = extrinsics._scale_u_added(X, zona, P0, COV, COV + extra)
    assert obtenido == pytest.approx(cambio[largas].max(), rel=2e-3)


def test_covarianza_con_repeticiones():
    """Con calibraciones erróneas al azar, el error de los parámetros sigue la covarianza devuelta."""
    ciertos, z, falsas = _gira(P0, W), [], 0
    x1, x2 = _puntos(ciertos, paso=15.0)
    x3, x4 = _puntos(P0, paso=15.0)
    for i in range(80):
        cal = P0 + FACTOR @ np.random.default_rng([5, i]).normal(size=24)
        r = correct_extrinsics(*_ruido(x1, x2, 0.003, [6, i]), cal, COV, max_scale_u=1.0)
        e = (r.params - ciertos)[18:]
        # con la base fija, solo se compara lo que se ve: el giro conjunto no cambia la geometría
        J = np.linalg.pinv(extrinsics._rotation_jac(P0, np.zeros(6))[18:] @ extrinsics._observable(P0))
        S = J @ r.cov[18:, 18:] @ J.T
        z.append((J @ e) @ np.linalg.solve(S, J @ e))
        falsas += correct_extrinsics(*_ruido(x3, x4, 0.003, [7, i]), cal, COV, max_scale_u=1.0).significant
    assert np.mean(z) == pytest.approx(5.0, abs=3 * np.sqrt(10 / 80))
    assert falsas <= 11  # esperadas, 4


def test_error_de_la_calibracion_no_se_cuenta_dos_veces():
    """El residuo suave que deja el error de los intrínsecos no aumenta el ruido estimado."""
    x1, x2 = _puntos(P0, paso=6.0)
    rng = np.random.default_rng(8)
    f = [
        correct_extrinsics(*_ruido(x1, x2, 5e-4, [9, i]), P0 + FACTOR @ rng.normal(size=24), COV).correlation
        for i in range(12)
    ]
    assert np.mean(f) < 1.5


def test_parametros_gastados(monkeypatch):
    """Con la calibración exacta, el ajuste gasta los 5 giros; con error, también lo que explique este."""
    gastados = []
    original = extrinsics._correlation
    monkeypatch.setattr(extrinsics, "_correlation", lambda *a: gastados.append(a[-1]) or original(*a))
    x1, x2 = _ruido(*_puntos(P0), 5e-4, 23)
    correct_extrinsics(x1, x2, P0, NULA, drift=1.0)
    assert gastados[-1] == pytest.approx(5.0, abs=0.01)
    correct_extrinsics(x1, x2, P0, COV, drift=1.0)
    assert 5.5 < gastados[-1] < 23.0


def test_ruido_correlacionado():
    """Puntos repetidos: la correlación da cuántos equivalen a uno, y la incertidumbre no baja."""
    x1, x2 = _ruido(*_puntos(P0, paso=6.0), 0.005, 1)
    uno = correct_extrinsics(x1, x2, P0, NULA)
    seis = correct_extrinsics(np.repeat(x1, 6, axis=0), np.repeat(x2, 6, axis=0), P0, NULA)
    assert uno.sigma == pytest.approx(0.005, rel=0.05) and uno.correlation < 1.6
    assert seis.correlation == pytest.approx(6 * uno.correlation, rel=0.35)
    assert seis.scale_u_added == pytest.approx(uno.scale_u_added, rel=0.1)
    # cuatro pares independientes sí la bajan
    y = [_ruido(*_puntos(P0, 40.0, 240.0, 3.0), 0.005, i) for i in range(4)]
    a = correct_extrinsics(*y[0], P0, NULA, max_scale_u=1.0)
    b = correct_extrinsics(*(np.concatenate(v) for v in zip(*y, strict=True)), P0, NULA, max_scale_u=1.0)
    assert 1.5 < a.scale_u_added / b.scale_u_added < 2.7


def test_incertidumbre_anadida():
    """La escala que se mueve es la de las longitudes: se compara con repeticiones, con la calibración exacta."""
    x1, x2 = _puntos(P0, 40.0, 240.0, 4.0)
    lejos = np.array([0, len(x1) - 1])
    L0 = np.linalg.norm(np.diff(triangulate_ref(x1[lejos], x2[lejos], P0).X, axis=0))
    e, u = [], []
    for i in range(60):
        r = correct_extrinsics(*_ruido(x1, x2, 0.005, [2, i]), P0, NULA, max_scale_u=1.0)
        e.append(np.linalg.norm(np.diff(triangulate_ref(x1[lejos], x2[lejos], r.params).X, axis=0)) / L0 - 1)
        u.append(r.scale_u_added)
    assert np.std(e) == pytest.approx(np.median(u), rel=0.3)


def test_atipicos_y_orden():
    ciertos = _gira(P0, W)
    x1, x2 = _ruido(*_puntos(ciertos), 0.005, 3)
    limpio = correct_extrinsics(x1, x2, P0, COV)
    y2 = x2.copy()
    malos = np.random.default_rng(4).choice(len(x2), 45, replace=False)  # 5 %
    y2[malos[:40]] += [3.0, 8.0]
    y2[malos[40:]] = np.nan
    r = correct_extrinsics(x1, y2, P0, COV)
    assert r.applied and r.points == len(x1) and 45 <= r.rejected <= 50
    np.testing.assert_allclose(r.rotation2, limpio.rotation2, atol=1.5e-5)
    orden = np.random.default_rng(5).permutation(len(x1))
    s = correct_extrinsics(x1[orden], y2[orden], P0, COV)
    np.testing.assert_allclose(s.params, r.params, rtol=1e-12, atol=1e-9)
    np.testing.assert_allclose(s.cov, r.cov, rtol=1e-6, atol=1e-20)


def test_sin_movimiento_se_aplica_y_se_dice():
    r = correct_extrinsics(*_ruido(*_puntos(P0), 0.002, 11), P0, COV)
    assert r.applied and r.significant is False and r.p_value > 0.05
    assert not np.array_equal(r.params, P0)
    assert r.residual_after["mean_abs"] < 0.002
    assert np.linalg.eigvalsh(r.cov / np.sqrt(np.outer(d := np.diag(r.cov) + 1e-30, d))).min() > -1e-9
    # fuera de los extrínsecos, la covarianza es la de la calibración
    np.testing.assert_allclose(r.cov[:18, :18], COV[:18, :18], rtol=1e-9)


def _rechazo(r, texto):
    assert not r.applied and len(r.reasons) == 1 and texto in r.reasons[0], r.reasons
    np.testing.assert_array_equal(r.params, P0)
    np.testing.assert_array_equal(r.cov, COV)


def test_rechazos():
    """Cada motivo por separado: devuelve la calibración original y lo dice."""
    ciertos = _gira(P0, W)
    x1, x2 = _ruido(*_puntos(ciertos), 0.005, 12)
    assert correct_extrinsics(x1, x2, P0, COV).applied
    r = correct_extrinsics(x1, x2, P0, COV, max_scale_u=1e-6)
    _rechazo(r, "ppm a la escala")
    assert r.significant and r.residual_before["mean_abs"] > 1.0 > r.residual_after["mean_abs"]
    _rechazo(correct_extrinsics(x1, x2, P0, COV, drift=4e-5), "drift")
    franja = _ruido(*_puntos(ciertos, 40.0, 240.0, 3.0), 0.005, 13)
    _rechazo(correct_extrinsics(*franja, P0, COV), "ppm a la escala")

    y2 = x2.copy()
    y2[::4] += np.random.default_rng(1).normal(0, 50.0, y2[::4].shape)
    _rechazo(correct_extrinsics(x1, y2, P0, COV), "descartados")

    r = correct_extrinsics(x1[::5], x2[::5], P0, COV)
    _rechazo(r, "puntos útiles")
    assert r.significant is None and r.rotation1 is None and r.scale_u_added is None
    juntos = np.repeat(np.arange(0, 12), 20)
    _rechazo(correct_extrinsics(x1[juntos], x2[juntos], P0, COV), "zonas")
    vacio = correct_extrinsics(np.zeros((0, 2)), np.zeros((0, 2)), P0, COV)
    assert not vacio.applied and vacio.zones == 0 and len(vacio.reasons) == 2


def test_pocos_despues_de_descartar():
    x1, x2 = _ruido(*_puntos(P0, paso=20.0), 0.005, 14)
    assert len(x1) == 225
    x2[:30, 1] += np.random.default_rng(2).normal(0, 50.0, 30)
    _rechazo(correct_extrinsics(x1, x2, P0, COV, max_scale_u=1e-3), "puntos útiles")


def test_a_json():
    x1, x2 = _ruido(*_puntos(P0), 0.005, 15)
    for r in (correct_extrinsics(x1, x2, P0, COV), correct_extrinsics(x1[:50], x2[:50], P0, COV)):
        d = json.loads(json.dumps(r.to_dict(), allow_nan=False))
        assert (
            d["applied"] is r.applied
            and d["reasons"] == list(r.reasons)
            and d["significant"] is r.significant
        )
        np.testing.assert_array_equal(d["params"], r.params)
        np.testing.assert_array_equal(d["cov"], r.cov)
        assert (d["drift"], d["max_scale_u"], d["points"]) == (5e-4, 20e-6, len(x1) if r.applied else 50)


def test_errores():
    x1, x2 = _puntos(P0, paso=20.0)
    with pytest.raises(ValueError, match="formato 1"):
        correct_extrinsics(x1, x2, P0, None)
    for cov, texto in (
        (np.eye(23), "24, 24"),
        (np.full((24, 24), np.nan), "finita"),
        (-COV, "negativas"),
        (COV + np.triu(np.full((24, 24), 1e-6), 1), "simétrica"),
        (COV + 2 * (np.outer(SD, SD) - COV), "semidefinida"),
    ):
        with pytest.raises(ValueError, match=texto):
            correct_extrinsics(x1, x2, P0, cov)
    for kw in ({"drift": 0.0}, {"max_scale_u": -1.0}, {"drift": np.nan}):
        with pytest.raises(ValueError, match=next(iter(kw))):
            correct_extrinsics(x1, x2, P0, COV, **kw)
    with pytest.raises(ValueError, match="n, 2"):
        correct_extrinsics(x1[0], x2[0], P0, COV)
    entrada = [a.copy() for a in (x1, x2, P0, COV)]
    correct_extrinsics(x1, x2, P0, COV)
    for a, b in zip((x1, x2, P0, COV), entrada, strict=True):
        np.testing.assert_array_equal(a, b)


def test_zonas():
    x, y = np.meshgrid(np.arange(0.0, 700.0, 10), np.arange(0.0, 400.0, 10))
    zona, n = extrinsics._zones(np.c_[x.ravel(), y.ravel()])
    assert 35 <= n <= 54 and np.array_equal(np.unique(zona), np.arange(n))
    linea = np.c_[np.arange(500.0), np.zeros(500)]
    assert extrinsics._zones(linea)[1] >= extrinsics.MIN_ZONES  # una recta también se reparte
    e = np.random.default_rng(0).normal(size=len(zona))
    m = extrinsics._zone_median(e, zona, n)
    for k in range(n):
        assert m[zona == k] == pytest.approx(np.median(e[zona == k]))
