"""Datos de validación de la etapa 2: DIC Challenge 2D 1.0 y 2.0 (T-02).

Los datos no están en git (D-013, `.gitignore`): se leen de ``datasets/`` en la raíz del repositorio o de la
carpeta que indique la variable de entorno ``RDIC_DATASETS``. Su descripción está en
``docs/validacion_etapa2.md`` §1. El inventario con el SHA-256, la forma y el tipo de cada imagen está en
``validacion/inventario_datasets.json`` (sí va a git) y se regenera con::

    python validacion/datos.py inventario

Convenciones (``docs/convenciones.md``):

- Las imágenes se devuelven con su ``dtype`` original (todas son de 8 bit), sin reescalar. Las TIFF de paleta
  (muestra 12) se convierten a gris con su tabla de color, tras comprobar que es gris.
- Toda verdad de referencia está en la convención propia: ``x`` = columna, ``y`` = fila, centro del píxel
  ``(r, c)`` en ``(x = c, y = r)``, desplazamiento **lagrangiano** ``u(X)`` en coordenadas de la imagen de
  referencia y ángulos en radianes, positivos de ``+x`` hacia ``+y``. Los signos y centros se han comprobado con
  las propias imágenes (correlación de fase); donde el fichero o el artículo usan otra convención, aquí ya está
  convertida y se indica en ``notas``.

Criterio de aceptación de T-02 (escrito antes del código): ``src/tests/test_validation_data.py`` carga una
imagen de cada conjunto y comprueba forma, ``dtype`` y SHA-256 frente al inventario; comprueba también los
signos de las traslaciones con una estimación independiente y la conversión euleriana → lagrangiana de las
muestras 14 y 15 frente a la de los autores. Se omite (marcador ``data``) si no hay datos.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import tifffile

RAIZ = Path(__file__).resolve().parents[1]
INVENTARIO = Path(__file__).with_name("inventario_datasets.json")
C1 = "dic_challenge_1/2D-Challenge 1.0"
C2 = "dic_challenge_2/2D-Challenge 2.0"


def carpeta_datos() -> Path:
    """Carpeta de datos: ``RDIC_DATASETS`` o ``datasets/`` en la raíz del repositorio."""
    return Path(os.environ.get("RDIC_DATASETS", RAIZ / "datasets"))


def hay_datos() -> bool:
    return (carpeta_datos() / C1).is_dir() and (carpeta_datos() / C2).is_dir()


# --------------------------------------------------------------------------------------------- imágenes


def leer_imagen(ruta: str | Path) -> np.ndarray:
    """Imagen en escala de grises con su ``dtype`` original, sin reescalar.

    Si es una TIFF de paleta, aplica la tabla de color (solo se admite una paleta gris). Rechaza imágenes en
    color o de varias muestras por píxel.
    """
    with tifffile.TiffFile(Path(ruta)) as tf:
        pg = tf.pages[0]
        img = pg.asarray()
        if pg.photometric == tifffile.PHOTOMETRIC.PALETTE:
            cmap = np.asarray(pg.colormap)
            if not (np.array_equal(cmap[0], cmap[1]) and np.array_equal(cmap[1], cmap[2])):
                raise ValueError(f"{ruta}: paleta en color, no admitida")
            nivel_max = 2 ** pg.bitspersample - 1
            lut = np.rint(cmap[0].astype(np.float64) * nivel_max / 65535.0).astype(img.dtype)
            img = lut[img]
    if img.ndim != 2:
        raise ValueError(f"{ruta}: se esperaba una imagen en gris 2D, forma {img.shape}")
    return img


def sha256(ruta: str | Path) -> str:
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for bloque in iter(lambda: f.read(1 << 20), b""):
            h.update(bloque)
    return h.hexdigest()


# ------------------------------------------------------------------------------- verdades de referencia


@dataclass(frozen=True)
class Traslacion:
    """Traslación uniforme ``(u, v)`` en px."""

    u: float
    v: float

    def desplazamiento(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        return np.full(X.shape, self.u), np.full(X.shape, self.v)


@dataclass(frozen=True)
class Rotacion:
    """Rotación rígida de ``angulo`` rad (positivo de +x hacia +y) alrededor de ``centro`` = (x, y)."""

    angulo: float
    centro: tuple[float, float]

    def desplazamiento(self, X, Y):
        c, s = np.cos(self.angulo), np.sin(self.angulo)
        dx = np.asarray(X, dtype=np.float64) - self.centro[0]
        dy = np.asarray(Y, dtype=np.float64) - self.centro[1]
        return (c - 1.0) * dx - s * dy, s * dx + (c - 1.0) * dy


@dataclass(frozen=True)
class Escalon:
    """Muestra 3b: las filas ``y >= fila_corte`` se desplazan ``v`` px en y; las demás no se mueven."""

    v: float
    fila_corte: float

    def desplazamiento(self, X, Y):
        Y = np.asarray(Y, dtype=np.float64)
        return np.zeros(Y.shape), np.where(Y >= self.fila_corte, self.v, 0.0)


@dataclass(frozen=True)
class Campo1D:
    """Desplazamiento lagrangiano que depende de una sola coordenada.

    ``eje = "x"``: ``u = f(X)``, ``v = 0`` (muestra 14). ``eje = "y"``: ``u = 0``, ``v = f(Y)`` (muestra 15).
    Entre muestras se interpola linealmente (la verdad viene en una rejilla de 1 o 5 px).
    """

    eje: str
    posiciones: np.ndarray = field(repr=False)
    valores: np.ndarray = field(repr=False)

    def desplazamiento(self, X, Y):
        X = np.asarray(X, dtype=np.float64)
        Y = np.asarray(Y, dtype=np.float64)
        if self.eje == "x":
            return np.interp(X, self.posiciones, self.valores), np.zeros(X.shape)
        return np.zeros(Y.shape), np.interp(Y, self.posiciones, self.valores)


@dataclass(frozen=True)
class Estrella:
    """DIC Challenge 2.0 (verdad confirmada en T-23, D-058).

    ``v(X, Y) = A cos(2π (Y − y_c) / λ(X))`` (desplazamiento) o el campo con ``∂v/∂Y = A cos(2π (Y − y_c) /
    λ(X))`` (deformación: gradiente del desplazamiento, no Green-Lagrange), con ``y_c = 250``: el máximo en la fila
    central. ``λ`` es lineal en la columna con las fórmulas del artículo, que cuenta las columnas desde 1
    (``x = X + 1``): ``λ = lam_izq + (lam_der − lam_izq)·(x − origen)/ancho``, con ``origen = 0`` en Star 1 a 4
    (nota al pie: ``10 + 140·x/2000``) y ``origen = 1`` en Star 5 y 6 (ec. 1: ``10 + 290·(x − 1)/4000``).
    Comprobado con las imágenes sin ruido de Star 1 y Star 3 (``validacion/challenge_2.py``).
    """

    tipo: str  # "desplazamiento" o "deformacion"
    amplitud: float
    lam_izq: float
    lam_der: float
    ancho: int
    origen: int = 0
    y_c: float = 250.0

    def periodo(self, X):
        x1 = np.asarray(X, dtype=np.float64) + 1.0  # el artículo cuenta las columnas desde 1
        return self.lam_izq + (self.lam_der - self.lam_izq) * (x1 - self.origen) / self.ancho

    def desplazamiento(self, X, Y):
        lam = self.periodo(X)
        fase = 2.0 * np.pi * (np.asarray(Y, dtype=np.float64) - self.y_c) / lam
        if self.tipo == "desplazamiento":
            v = self.amplitud * np.cos(fase)
        else:
            v = self.amplitud * lam / (2.0 * np.pi) * np.sin(fase)
        return np.zeros(np.shape(v)), v


@dataclass(frozen=True)
class SinVerdad:
    """Conjunto sin verdad de referencia utilizable; ``motivo`` dice por qué."""

    motivo: str


# ----------------------------------------------------------------------------------------- catálogo


@dataclass
class Imagen:
    nombre: str  # ruta relativa a la carpeta de datos
    verdad: object


@dataclass
class Conjunto:
    id: str
    reto: str  # "1.0" o "2.0"
    referencia: str  # ruta relativa a la carpeta de datos
    imagenes: list[Imagen]
    ruido_gl: float | None  # σ nominal del artículo, en niveles de gris de 8 bit
    cuenta_para_ru: bool  # entra en la lista cerrada de C-7 (R-U1 y R-U3)
    notas: str = ""
    ancho_comun: int | None = None  # recorte de columnas para igualar con la referencia (muestra 14)
    imagen_ruido: str | None = None  # imagen sin deformar con ruido independiente (Challenge 2.0)
    roi_columnas: tuple[int, int] | None = None  # columnas [c0, c1) que se mueven (muestra 16; D-056)

    def roi(self, forma: tuple[int, int]) -> np.ndarray | None:
        """Máscara de la ROI fija del conjunto (``None`` si no tiene): las columnas ``roi_columnas``."""
        if self.roi_columnas is None:
            return None
        m = np.zeros(forma, dtype=bool)
        m[:, self.roi_columnas[0] : self.roi_columnas[1]] = True
        return m

    def cargar(self, nombre: str) -> np.ndarray:
        img = leer_imagen(carpeta_datos() / nombre)
        if self.ancho_comun is not None:
            img = img[:, : self.ancho_comun]
        return img

    def cargar_referencia(self) -> np.ndarray:
        return self.cargar(self.referencia)


def _rel(*partes: str) -> str:
    return "/".join(partes)


def _lista(carpeta: str, patron: str) -> list[str]:
    base = carpeta_datos() / carpeta
    return sorted(_rel(carpeta, p.name) for p in base.glob(patron))


_XY = re.compile(r"X(-?\d+\.\d+) Y(-?\d+\.\d+)")


def _traslacion_por_nombre(nombre: str) -> Traslacion:
    m = _XY.search(nombre)
    if m is None:
        raise ValueError(f"sin desplazamiento en el nombre: {nombre}")
    return Traslacion(float(m.group(1)), float(m.group(2)))


def _leer_xlsx(ruta: Path, hoja: str | None = None) -> list[tuple]:
    try:
        import openpyxl
    except ImportError as e:  # dependencia de validación (extra "dev")
        raise ImportError("hace falta openpyxl para leer la verdad de referencia (pip install openpyxl)") from e
    wb = openpyxl.load_workbook(ruta, data_only=True, read_only=True)
    ws = wb[hoja] if hoja else wb.worksheets[0]
    filas = [tuple(f) for f in ws.iter_rows(values_only=True)]
    wb.close()
    return filas


def verdad_muestra14() -> dict[str, Campo1D]:
    """Muestra 14: ``u(X)`` lagrangiano de L1, L3 y L5.

    L5 sale del ``.mat`` de los autores (euleriano, cada píxel) y L1 y L3 de la hoja ``Sample14_EulerCorrected``
    (euleriano, cada 5 px). La conversión a lagrangiano repite la de los autores
    (``Sample14_Euler2Lagrangian.m``): ``X_L = X_E − u_E`` y spline cúbico (not-a-knot) de ``(X_L, u_E)``
    evaluado en ``X_E``.
    """
    from scipy.interpolate import CubicSpline
    from scipy.io import loadmat

    base = carpeta_datos() / C1
    m = loadmat(base / "2D-DIC-Challenge-Matlab-Analysis/Sample14/Sample14Commanded.mat")["Sample14Commanded"]
    euler = {"L5": (m[:, 0], m[:, 1])}
    filas = _leer_xlsx(base / "2D Challenge 1.0 set descriptions.xlsx", "Sample14_EulerCorrected")
    datos = np.array([[float(c) for c in f[9:16]] for f in filas[2:] if f[9] is not None])
    euler["L1"] = (datos[:, 0], datos[:, 1])
    euler["L3"] = (datos[:, 0], datos[:, 3])
    out = {}
    for k, (xe, ue) in euler.items():
        out[k] = Campo1D("x", xe.astype(np.float64), CubicSpline(xe - ue, ue)(xe))
    return out


def verdad_muestra15() -> dict[str, Campo1D]:
    """Muestra 15: ``v(Y)`` lagrangiano para K50 … K400.

    Fuente: ``CommandedDisplacementLineCut.xlsx`` (euleriano, cada píxel; la columna K250 coincide exactamente
    con ``Sample15Commanded.mat``). Conversión de los autores (``Sample15_Euler2Lagrangian.m``):
    ``Y_L = Y_E − v_E`` e interpolación de Hermite (PCHIP) de ``(Y_L, v_E)`` en ``Y_E``.
    """
    from scipy.interpolate import PchipInterpolator

    filas = _leer_xlsx(carpeta_datos() / C1 / "Sample15/CommandedDisplacementLineCut.xlsx")
    cab = filas[0]
    datos = np.array([[float(c) for c in f[: len(cab)]] for f in filas[1:] if f[0] is not None])
    ye = datos[:, 0]
    out = {}
    for j, nombre in enumerate(cab[1:], start=1):
        ve = datos[:, j]
        out[str(nombre).upper()] = Campo1D("y", ye, PchipInterpolator(ye - ve, ve)(ye))
    return out


def posiciones_muestra16() -> np.ndarray:
    """Posiciones de la mesa de la muestra 16, en px (encoder; exactitud ±0,00084 px según el fichero)."""
    filas = _leer_xlsx(carpeta_datos() / C1 / "Sample16/Sample16/Stage position information.xlsx")
    pos = [f[0] for f in filas[3:] if isinstance(f[0], (int, float))]
    return np.asarray(pos, dtype=np.float64)


def catalogo_challenge_1(con_verdad_tabular: bool = True) -> list[Conjunto]:
    """Conjuntos del DIC Challenge 2D 1.0. Con ``con_verdad_tabular=False`` no lee Excel ni ``.mat``."""
    c = C1
    S = []
    deg = np.pi / 180.0

    def tras_k(carpeta, patron, paso_u, paso_v, ref_primera=True):
        f = _lista(carpeta, patron)
        ref, resto = (f[0], f[1:]) if ref_primera else (None, f)
        return ref, [Imagen(n, Traslacion(paso_u * k, paso_v * k)) for k, n in enumerate(resto, 1)]

    for sid, ruido in (("Sample1", 1.5), ("Sample2", 8.0)):
        ref, ims = tras_k(_rel(c, sid), "*.tif", 0.05, -0.05)
        S.append(Conjunto(sid, "1.0", ref, ims, ruido, False,
                          "TexGen. Imagen k = 0,05·k px en x y −0,05·k px en y: la «Y» del generador apunta hacia "
                          "arriba (signo comprobado con las imágenes). Contraste variable en la 1"))
    for sid, ref, ruido, ru, nota in (
        ("Sample3", "Sample3/Sample3 Reference.tif", 1.5, True,
         ("FFT. Desplazamiento en el nombre (X, Y), mismo signo que la convención propia. La referencia parece "
          "sin ruido: la imagen 000 difiere de ella con σ ≈ 1,5 GL, el ruido nominal de una sola imagen")),
        ("Sample4", "Sample4/Sample 4 Reference.tif", 8.0, False, "FFT; contraste 0–50 y ruido alto"),
        ("Sample5", "Sample5/Sample5 Reference.tif", 1.5, False,
         "FFT; contraste distinto en cada imagen (C y R del nombre)"),
    ):
        ims = [Imagen(n, _traslacion_por_nombre(n)) for n in _lista(_rel(c, sid), f"{sid}-*.tif")]
        S.append(Conjunto(sid, "1.0", _rel(c, ref), ims, ruido, ru, nota))
    for sid, ref, patron, ruido, ru in (
        ("Sample6", "Sample6/Sample 6 Reference Image.tif", "Sample6-Pro Dot*.tif", 0.26, True),
        ("Sample7", "Sample7/Sample7-Reference Image.tif", "Sample7-LCG*.tif", 0.66, False),
    ):
        ims = [Imagen(n, Traslacion(0.1 * k, 0.1 * k)) for k, n in enumerate(_lista(_rel(c, sid), patron))]
        S.append(Conjunto(sid, "1.0", _rel(c, ref), ims, ruido, ru,
                          "Seudoexperimental por agrupación de píxeles: 0,1·k px en x e y (k del nombre)"))
    s3b = []
    for n in _lista(_rel(c, "Sample3b/Sample3b"), "Sample3 Half*.tif"):
        m = re.search(r"Half(\d+)\.tif$", n)
        if m is None:
            s3b.append(Imagen(n, SinVerdad("«Half01 02»: no documentada; toda la imagen se mueve ≈ 0,1 px en x")))
        else:
            v = float("0." + m.group(1)[1:]) if m.group(1).startswith("0") else float(m.group(1))
            s3b.append(Imagen(n, Escalon(v, 256.0)))
    S.append(Conjunto("Sample3b", "1.0", _rel(c, "Sample3b/Sample3b/Sample3 Reference.tif"), s3b, 1.5, False,
                      "Escalón: las filas y ≥ 256 se desplazan v px **en y** (las de arriba son idénticas bit a bit "
                      "a la referencia, sin ruido). Referencia idéntica a la de la muestra 3"))
    f8 = _lista(_rel(c, "Sample8/Rot_s1"), "*.tif")
    S.append(Conjunto("Sample8", "1.0", f8[0], [Imagen(n, Rotacion(-k * deg, (256.0, 256.0)))
                                                 for k, n in enumerate(f8[1:], 1)], 2.0, False,
                      "TexGen. Rotación de k° antihoraria en pantalla (−k° en la convención propia) alrededor de "
                      "(256, 256), como la ecuación 4 del artículo; comprobado con la imagen de 10°"))
    f9 = _lista(_rel(c, "Sample9"), "Sample9-*.tif")
    S.append(Conjunto("Sample9", "1.0", _rel(c, "Sample9/Sample9 Reference.tif"),
                      [Imagen(n, Rotacion(-k * deg, (256.0, 256.0))) for k, n in enumerate(f9, 1)], 2.0, False,
                      "FFT. Igual que la muestra 8"))
    for sid, sub in (("Sample10", "Sample10/Sample10"), ("Sample11", "Sample11/Sample11")):
        f = _lista(_rel(c, sub), "*.tif")
        S.append(Conjunto(sid, "1.0", f[0], [Imagen(n, SinVerdad("función de Fazzini y Laurent (ref. [25] del "
                                                                 "artículo) no incluida en la descarga"))
                                             for n in f[1:]], 2.0, False))
    f11b = _lista(_rel(c, "Sample11b/Sample11b"), "Sample 11b Tri-*.tif")
    S.append(Conjunto("Sample11b", "1.0", _rel(c, "Sample11b/Sample11b/Sample11b Reference.tif"),
                      [Imagen(n, SinVerdad("triangular: amplitud en el nombre; periodo y posición no documentados"))
                       for n in f11b], 1.5, False))
    f12 = _lista(_rel(c, "Sample12"), "*.tiff")
    S.append(Conjunto("Sample12", "1.0", f12[0], [Imagen(n, SinVerdad("experimental")) for n in f12[1:]],
                      None, False, "Placa con agujero (CFRP). TIFF de paleta gris"))
    f13 = _lista(_rel(c, "Sample13"), "*.tif")
    S.append(Conjunto("Sample13", "1.0", f13[0], [Imagen(n, SinVerdad("experimental")) for n in f13[1:]],
                      None, False, "Soldadura; necesita correlación incremental (etapa 6)"))

    v14 = verdad_muestra14() if con_verdad_tabular else {}
    S.append(Conjunto("Sample14", "1.0", _rel(c, "Sample14/Sample14 Reference.tif"),
                      [Imagen(_rel(c, f"Sample14/Sample14 {k} Amp0.1.tif"), v14.get(k, SinVerdad("sin leer")))
                       for k in ("L1", "L3", "L5")], 5.0, False,
                      "Seno de periodo variable en x, amplitud 0,1 px. La referencia mide 2048 px de ancho y las "
                      "deformadas 2049: se recortan a 2048 (las 2048 primeras columnas coinciden con la referencia "
                      "en la zona sin deformar)", ancho_comun=2048))
    v15 = verdad_muestra15() if con_verdad_tabular else {}
    f15 = _lista(_rel(c, "Sample15"), "P200_K*_N2.tif")
    S.append(Conjunto("Sample15", "1.0", _rel(c, "Sample15/Reference.tif"),
                      [Imagen(n, v15.get(re.search(r"_(K\d+)_", n).group(1), SinVerdad("sin leer"))) for n in f15],
                      2.0, False, "v(Y) con discontinuidad; el artículo analiza K250"))
    f16 = _lista(_rel(c, "Sample16/Sample16"), "*.tif")
    if con_verdad_tabular:
        pos = posiciones_muestra16()
        v16 = [Traslacion(-(p - pos[0]), 0.0) for p in pos[1:]]
    else:
        v16 = [SinVerdad("sin leer")] * (len(f16) - 1)
    S.append(Conjunto("Sample16", "1.0", f16[0], [Imagen(n, t) for n, t in zip(f16[1:], v16)], 0.26, True,
                      "Experimental, mesa con encoder (±0,00084 px). La imagen se mueve hacia −x: u = −(posición − "
                      "posición inicial), v = 0 (signo comprobado con las imágenes). Ruido 0,26 GL según el "
                      "artículo (0,026 en el Excel de descripciones). Solo se mueven las columnas 36 a 454: las "
                      "franjas de los lados no siguen a la mesa (ROI fija, D-056). La distorsión del objetivo da "
                      "≈ ±3 % del desplazamiento (artículo, A.8)", roi_columnas=(36, 455)))
    f17 = _lista(_rel(c, "Sample17/Sample17"), "*.tif")
    S.append(Conjunto("Sample17", "1.0", f17[0], [Imagen(n, SinVerdad("fuera del plano; sin verdad en la "
                                                                      "descarga")) for n in f17[1:]],
                      None, False, "Traslación fuera del plano (dilatación aparente); 2448 × 2048 px"))
    return S


def catalogo_challenge_2() -> list[Conjunto]:
    """Conjuntos del DIC Challenge 2D 2.0 (verdad en :class:`Estrella`)."""
    c = C2
    w = "DIC_Challenge_Wave_"
    s = "DIC_Challenge_Star_"
    S = []
    for sid, carpeta, ref, ruido_img, dfm, tipo, amp, ancho, lam_der, ruido in (
        ("Star1", "Star1NoNoise/Star1NoNoise", w + "Reference_NoiseFree", None, w + "Deformed_NoiseFree",
         "desplazamiento", 0.5, 2000, 150.0, False),
        ("Star2", "Star2Noise/Star2Noise", w + "Reference_Noisy", w + "Noisy2", w + "Deformed_Noisy",
         "desplazamiento", 0.5, 2000, 150.0, True),
        ("Star3", "Star3NoNoiseStrain/Star3NoNoiseStrain", w + "Reference_Strain", None, w + "Deformed_Strain",
         "deformacion", 0.05, 2000, 150.0, False),
        ("Star4", "Star4NoiseStrain/Star4NoiseStrain", w + "Reference_Strain_Noise", w + "Strain_Noise2",
         w + "Deformed_Strain_Noise", "deformacion", 0.05, 2000, 150.0, True),
        ("Star5", "Star5LargeNoisy/Star5LargeNoisy", s + "Noise_Ref", s + "Noise", s + "Noise_Def",
         "desplazamiento", 0.5, 4000, 300.0, True),
        ("Star6", "Star6StrainNoisy/Star6StrainNoisy", s + "Strain_Noise_Ref", s + "Strain_Noise",
         s + "Strain_Noise_Def", "deformacion", 0.05, 4000, 300.0, True),
    ):
        verdad = Estrella(tipo, amp, 10.0, lam_der, ancho, origen=0 if ancho == 2000 else 1)
        S.append(Conjunto(sid, "2.0", _rel(c, carpeta, ref + ".tif"),
                          [Imagen(_rel(c, carpeta, dfm + ".tif"), verdad)], None, False,
                          "Modelo booleano de Sur et al., 8 bit, PSF gaussiana σ = 1 px; ruido heterocedástico "
                          "(GRAS-50S5) si lo tiene. Verdad: ver Estrella" if ruido else
                          "Sin ruido añadido (solo cuantización a 8 bit). Verdad: ver Estrella",
                          imagen_ruido=_rel(c, carpeta, ruido_img + ".tif") if ruido_img else None))
    return S


def _numero(x: str) -> float:
    try:
        return float(x)
    except ValueError:
        return float("nan")


def _sin_ceros_de_borde(v: np.ndarray) -> np.ndarray:
    """NaN en las rachas de ceros exactos de los extremos: algunos códigos los escriben donde no hay dato."""
    v = v.copy()
    con_dato = np.flatnonzero(np.isfinite(v) & (v != 0.0))
    if con_dato.size:
        v[: con_dato[0]] = np.nan
        v[con_dato[-1] + 1 :] = np.nan
    return v


def _longitudes(cabeceras: list[list[str]], cols: list[int]) -> list[str]:
    """Primer número de la cabecera de cada columna, en la primera fila que lo tiene en todas; si no, ``#k``."""
    for fila in cabeceras:
        nums = [re.search(r"\d+(?:\.\d+)?", fila[c]) for c in cols]
        if all(nums):
            claves = [f"{float(m.group()):g}" for m in nums]
            return [f"{k}#{n + 1}" if claves.count(k) > 1 else k for n, k in enumerate(claves)]
    return [f"#{n + 1}" for n in range(len(cols))]


def resultados_challenge_2(ruta: str | Path) -> dict:
    """Lee un CSV de ``Results/`` del Challenge 2.0 (línea central, cada píxel).

    Devuelve ``{"pixel": (N,), "ruido": {L: (N,)}, "deformada": {L: (N,)}}`` con ``L`` el parámetro de longitud
    (subset, VSG o elemento) de la cabecera y los píxeles como los numera el fichero (normalmente desde 1). Un
    fichero vacío (``*_None.csv``) da los tres vacíos. Cada participante usó su formato (T-24):

    - La cabecera acaba en la fila que empieza por ``Pixel``; las longitudes están en la última ``Subset`` anterior
      o, si ahí no hay números, en las filas siguientes. Si se repiten, la clave lleva ``#k``.
    - Las columnas con «noise» en la cabecera son de ruido y las demás con datos, deformadas, en el mismo orden. Si
      ninguna lo dice, van alternadas (ruido, deformada).
    - La deformación en % (mediana de ``|deformada|`` > 1) se pasa a fracción; el desplazamiento llega a 0,5 px.
    - Los ceros de los bordes pasan a NaN, y el píxel se reconstruye desde el primero (hay ficheros redondeados a
      tres cifras).

    Aviso: las carpetas se llaman ``DisplacementResults_Star6`` y ``StrainResults_Star5``, pero por su contenido
    (amplitud ≈ 0,5 px en la primera y ≈ 0,05 en la segunda) son el desplazamiento de Star 5 y la deformación
    de Star 6, como en el artículo.
    """
    with open(ruta, newline="", encoding="utf-8-sig", errors="replace") as f:
        filas = list(csv.reader(f))
    if not filas:
        return {"pixel": np.empty(0), "ruido": {}, "deformada": {}}
    inicio = [fila[0].strip().lower() if fila else "" for fila in filas]
    i = next((k for k, t in enumerate(inicio) if t.startswith("pixel")), None)
    if i is None:
        raise ValueError(f"{ruta}: no hay fila «Pixel»")
    j = max((k for k in range(i) if inicio[k].startswith("subset")), default=i)
    cuerpo = [fila for fila in filas[i + 1 :] if fila and fila[0].strip()]
    ancho = max(len(fila) for fila in filas[j:])

    def completa(fila):
        return [x.strip() for x in fila] + [""] * (ancho - len(fila))

    cab = [completa(fila) for fila in filas[j : i + 1]]
    tabla = np.array([[_numero(x) for x in completa(fila)] for fila in cuerpo], dtype=np.float64)
    cols = [c for c in range(1, ancho) if np.any(np.isfinite(tabla[:, c]))]
    ruido = [c for c in cols if any("noise" in fila[c].lower() for fila in cab)]
    if ruido:
        deformada = [c for c in cols if c not in ruido]
    else:
        ruido, deformada = cols[::2], cols[1::2]
    if len(ruido) != len(deformada):
        raise ValueError(f"{ruta}: {len(ruido)} columnas de ruido y {len(deformada)} deformadas")
    claves = _longitudes(cab, ruido)
    n = {k: _sin_ceros_de_borde(tabla[:, c]) for k, c in zip(claves, ruido)}
    d = {k: _sin_ceros_de_borde(tabla[:, c]) for k, c in zip(claves, deformada)}
    if np.nanmedian(np.abs(np.concatenate(list(d.values())))) > 1.0:
        n = {k: v / 100.0 for k, v in n.items()}
        d = {k: v / 100.0 for k, v in d.items()}
    return {"pixel": tabla[0, 0] + np.arange(len(tabla), dtype=np.float64), "ruido": n, "deformada": d}


def conjuntos_ru() -> list[str]:
    """Lista cerrada de conjuntos del Challenge 1.0 que cuentan para R-U1 y R-U3 en C-7."""
    return [s.id for s in catalogo_challenge_1(con_verdad_tabular=False) if s.cuenta_para_ru]


# ---------------------------------------------------------------------------------------- inventario


def imagenes_challenge() -> list[Path]:
    """Los TIFF del DIC Challenge que hay en la carpeta de datos.

    El resto de la carpeta, como las imágenes de la cámara (T-30), no está en el inventario.
    """
    carpetas = [carpeta_datos() / c.split("/")[0] for c in (C1, C2)]
    ficheros = [p for c in carpetas for p in c.rglob("*") if p.suffix.lower() in (".tif", ".tiff") and p.is_file()]
    return sorted(ficheros)


def generar_inventario() -> dict:
    """SHA-256, forma, ``dtype`` y rango de cada TIFF del DIC Challenge (rutas relativas, con «/»)."""
    base = carpeta_datos()
    inv = {}
    for p in imagenes_challenge():
        img = leer_imagen(p)
        inv[p.relative_to(base).as_posix()] = {
            "sha256": sha256(p), "shape": list(img.shape), "dtype": str(img.dtype),
            "min": int(img.min()), "max": int(img.max()),
        }
    return inv


def cargar_inventario() -> dict:
    with open(INVENTARIO, encoding="utf-8") as f:
        return json.load(f)


if __name__ == "__main__":
    if sys.argv[1:] == ["inventario"]:
        with open(INVENTARIO, "w", encoding="utf-8", newline="\n") as f:
            json.dump(generar_inventario(), f, indent=1, ensure_ascii=False)
            f.write("\n")
        print(f"escrito {INVENTARIO}")
    else:
        for s in catalogo_challenge_1() + catalogo_challenge_2():
            print(f"{s.id:10s} {s.reto} {len(s.imagenes):3d} imágenes  RU={s.cuenta_para_ru!s:5s} {s.notas[:70]}")
