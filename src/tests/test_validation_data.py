"""Datos de validación del DIC Challenge 2D (T-02).

Necesita la carpeta ``datasets/`` (fuera de git) o ``RDIC_DATASETS``; si no está, todo el módulo se omite. Es la
única omisión admitida con ``RDIC_REQUIRE_CORE=1`` (marcador ``data``; la CI no tiene los datos).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

RAIZ = Path(__file__).resolve().parents[2]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

datos = pytest.importorskip("validacion.datos", reason="sin la carpeta validacion/ del repositorio")

pytestmark = [
    pytest.mark.data,
    pytest.mark.skipif(not datos.hay_datos(), reason="sin datos del DIC Challenge (datasets/ o RDIC_DATASETS)"),
]


def _desplazamiento_fase(ref: np.ndarray, cur: np.ndarray) -> tuple[float, float]:
    """Estimación independiente de (u, v), con cur(x) = ref(x − (u, v)), por correlación de fase.

    Solo sirve para comprobar signos y órdenes de magnitud: su ajuste parabólico tiene sesgo subpíxel.
    """
    a = ref.astype(np.float64) - ref.mean()
    b = cur.astype(np.float64) - cur.mean()
    w = np.outer(np.hanning(a.shape[0]), np.hanning(a.shape[1]))
    F = np.fft.fft2(b * w) * np.conj(np.fft.fft2(a * w))
    R = np.real(np.fft.ifft2(F / np.maximum(np.abs(F), 1e-12)))
    i, j = np.unravel_index(np.argmax(R), R.shape)
    n0, n1 = R.shape

    def par(m, p, q):
        return 0.5 * (m - q) / (m - 2 * p + q)

    di = par(R[(i - 1) % n0, j], R[i, j], R[(i + 1) % n0, j])
    dj = par(R[i, (j - 1) % n1], R[i, j], R[i, (j + 1) % n1])
    return (j if j < n1 // 2 else j - n1) + dj, (i if i < n0 // 2 else i - n0) + di


@pytest.fixture(scope="module")
def catalogo():
    pytest.importorskip("openpyxl", reason="openpyxl hace falta para la verdad de las muestras 14 a 16")
    pytest.importorskip("scipy")
    return {s.id: s for s in datos.catalogo_challenge_1() + datos.catalogo_challenge_2()}


def test_inventario_coincide_con_los_ficheros():
    inv = datos.cargar_inventario()
    base = datos.carpeta_datos()
    en_disco = {p.relative_to(base).as_posix() for p in base.rglob("*") if p.suffix.lower() in (".tif", ".tiff")}
    assert en_disco == set(inv), "el inventario no corresponde a los ficheros de datasets/"
    for nombre, meta in inv.items():
        assert datos.sha256(base / nombre) == meta["sha256"], nombre


def test_una_imagen_de_cada_conjunto(catalogo):
    inv = datos.cargar_inventario()
    for s in catalogo.values():
        for nombre in (s.referencia, s.imagenes[0].nombre):
            img = datos.leer_imagen(datos.carpeta_datos() / nombre)
            assert list(img.shape) == inv[nombre]["shape"], nombre
            assert str(img.dtype) == inv[nombre]["dtype"] == "uint8", nombre
            assert (int(img.min()), int(img.max())) == (inv[nombre]["min"], inv[nombre]["max"]), nombre
        assert s.cargar_referencia().shape == s.cargar(s.imagenes[-1].nombre).shape, s.id


def test_catalogo_completo(catalogo):
    inv = datos.cargar_inventario()
    usados = set()
    for s in catalogo.values():
        usados |= {s.referencia} | {i.nombre for i in s.imagenes}
        if s.imagen_ruido:
            usados.add(s.imagen_ruido)
    assert usados <= set(inv)
    assert len(catalogo) == 25  # 19 del Challenge 1.0 y 6 del 2.0
    # Todas las imágenes del inventario están en el catálogo
    assert set(inv) == usados


def test_lista_cerrada_r_u():
    assert datos.conjuntos_ru() == ["Sample3", "Sample6", "Sample16"]


def test_paleta_gris_de_la_muestra12(catalogo):
    import tifffile

    nombre = catalogo["Sample12"].referencia
    with tifffile.TiffFile(datos.carpeta_datos() / nombre) as tf:
        assert tf.pages[0].photometric == tifffile.PHOTOMETRIC.PALETTE
        indices = tf.pages[0].asarray()
    # La paleta es la identidad en gris: los niveles coinciden con los índices.
    assert np.array_equal(datos.leer_imagen(datos.carpeta_datos() / nombre), indices)


def test_muestra14_recorta_a_la_anchura_de_la_referencia(catalogo):
    s = catalogo["Sample14"]
    bruta = datos.leer_imagen(datos.carpeta_datos() / s.imagenes[0].nombre)
    assert bruta.shape == (589, 2049)
    assert s.cargar(s.imagenes[0].nombre).shape == s.cargar_referencia().shape == (589, 2048)


@pytest.mark.parametrize(
    ("conjunto", "indice", "tol"),
    [("Sample1", -1, 0.05), ("Sample3", -1, 0.05), ("Sample6", -1, 0.05), ("Sample16", -1, 0.05),
     ("Sample5", -1, 0.05)],
)
def test_signo_de_las_traslaciones(catalogo, conjunto, indice, tol):
    """La verdad (≈ 1 px en la última imagen) coincide en signo y magnitud con una estimación independiente."""
    s = catalogo[conjunto]
    im = s.imagenes[indice]
    u, v = _desplazamiento_fase(s.cargar_referencia(), s.cargar(im.nombre))
    assert abs(u - im.verdad.u) < tol and abs(v - im.verdad.v) < tol, (conjunto, (u, v), im.verdad)


def test_escalon_muestra3b(catalogo):
    s = catalogo["Sample3b"]
    ref = s.cargar_referencia()
    im = next(i for i in s.imagenes if i.nombre.endswith("Half05.tif"))
    assert im.verdad == datos.Escalon(0.5, 256.0)
    cur = s.cargar(im.nombre)
    assert np.array_equal(cur[:256], ref[:256])  # la mitad superior no se mueve
    u, v = _desplazamiento_fase(ref[272:], cur[272:])
    assert abs(u) < 0.02 and abs(v - 0.5) < 0.02


def test_rotacion_muestra8(catalogo):
    """La imagen de 10° es la referencia girada −10° (convención propia) alrededor de (256, 256)."""
    from scipy import ndimage

    s = catalogo["Sample8"]
    ref = s.cargar_referencia().astype(np.float64)
    im = s.imagenes[-1]
    cur = s.cargar(im.nombre).astype(np.float64)
    assert im.verdad == datos.Rotacion(-10 * np.pi / 180, (256.0, 256.0))

    def girar(t, c):
        # I_cur(x) = I_ref(X), X = c + R(−t)(x − c); affine_transform trabaja en (fila, columna)
        ct, st = np.cos(t), np.sin(t)
        M = np.array([[ct, -st], [st, ct]])
        cc = np.array([c[1], c[0]])
        return ndimage.affine_transform(ref, M, offset=cc - M @ cc, order=3, mode="nearest")

    z = slice(136, 376)
    rms = {c: np.sqrt(np.mean((girar(im.verdad.angulo, (c, c))[z, z] - cur[z, z]) ** 2)) for c in (255.5, 256.0)}
    rms_signo = np.sqrt(np.mean((girar(-im.verdad.angulo, (256.0, 256.0))[z, z] - cur[z, z]) ** 2))
    assert rms[256.0] < 1.0 < rms[255.5] and rms_signo > 20.0, (rms, rms_signo)


def test_muestra14_lagrangiano_como_los_autores(catalogo):
    """L5 convertido aquí (desde el .mat) coincide con la hoja lagrangiana de los autores (3 cifras)."""
    from openpyxl import load_workbook

    ruta = datos.carpeta_datos() / datos.C1 / "2D Challenge 1.0 set descriptions.xlsx"
    ws = load_workbook(ruta, data_only=True, read_only=True)["Sample14_EulerCorrected"]
    hoja = np.array([[float(c) for c in f[:7]] for f in ws.iter_rows(min_row=3, values_only=True)
                     if all(c is not None for c in f[:7])])
    verdad = {i.nombre.split()[-2]: i.verdad for i in catalogo["Sample14"].imagenes}
    for col, k in ((1, "L1"), (3, "L3"), (5, "L5")):
        u, v = verdad[k].desplazamiento(hoja[:, 0], np.zeros(len(hoja)))
        assert np.max(np.abs(u - hoja[:, col])) < 2e-5, k
        assert np.all(v == 0)


def test_muestra15_k250_igual_que_el_mat(catalogo):
    from scipy.interpolate import PchipInterpolator
    from scipy.io import loadmat

    m = loadmat(datos.carpeta_datos() / datos.C1 / "2D-DIC-Challenge-Matlab-Analysis/Sample15/Sample15Commanded.mat")
    ye, ve = m["Sample15Commanded"][:, 0], m["Sample15Commanded"][:, 1]
    vl = PchipInterpolator(ye - ve, ve)(ye)
    im = next(i for i in catalogo["Sample15"].imagenes if "_K250_" in i.nombre)
    np.testing.assert_allclose(im.verdad.desplazamiento(np.zeros_like(ye), ye)[1], vl, rtol=0, atol=1e-12)
    assert vl[0] < -9.0  # arriba la imagen se mueve hacia −y (comprobado con las imágenes)


def test_muestra16_posiciones(catalogo):
    s = catalogo["Sample16"]
    assert len(s.imagenes) == 10
    assert s.imagenes[-1].verdad.u == pytest.approx(-1.0019, abs=1e-3)
    assert all(i.verdad.v == 0.0 for i in s.imagenes)


def test_estrella_maximo_en_la_fila_central(catalogo):
    s = catalogo["Star1"]
    e = s.imagenes[0].verdad
    # nota al pie del artículo de 2022: 10 + 140·x/2000, x = columna + 1 (D-058)
    assert e.periodo(np.array([0.0, 1999.0])) == pytest.approx([10.07, 150.0])
    e5 = catalogo["Star5"].imagenes[0].verdad  # ec. 1: 10 + 290·(x − 1)/4000
    assert e5.periodo(np.array([0.0, 3999.0])) == pytest.approx([10.0, 299.9275])
    _, v = e.desplazamiento(np.arange(2000.0), np.full(2000, 250.0))
    assert np.allclose(v, 0.5)
    # Comprobación grosera con las imágenes sin ruido: en la fila central v > 0 a la derecha.
    ref, cur = s.cargar_referencia(), s.cargar(s.imagenes[0].nombre)
    _, vm = _desplazamiento_fase(ref[242:258, 1850:1990], cur[242:258, 1850:1990])
    assert 0.2 < vm < 0.7


def test_resultados_challenge_2():
    base = datos.carpeta_datos() / datos.C2 / "Results"
    r = datos.resultados_challenge_2(base / "DisplacementResults_Star6" / "Local.Affine.B.csv")
    assert r["pixel"][0] == 1 and len(r["pixel"]) == 4000
    assert set(r["ruido"]) == set(r["deformada"]) == {str(n) for n in range(9, 50, 4)}
    assert 0.4 < np.nanmax(np.abs(r["deformada"]["49"])) < 0.6  # desplazamiento de Star 5, ±0,5 px
