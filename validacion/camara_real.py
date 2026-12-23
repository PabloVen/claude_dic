"""Campañas E-15 y E-16 (T-26): ruido real de las DMK 38UX541 y speckle real; umbral definitivo de R-S5.

Datos en ``datasets/dmk38ux541/`` (fuera de git), una carpeta por serie y ficheros
``camera<cámara>_<serie>_<exposición en ms>_<número>.tiff``; huellas en ``inventario_dmk38ux541.json`` (en git).
Series y ajustes en ``docs/validacion_etapa2.md`` §13 y §14. Decisiones: D-065 (cámara) y D-066 (umbral).

**E-15, cámara** (serie A). Modelo lineal: ``DN = negro + K·e⁻``.

- *Oscuro* (A1, A2): nivel de negro y varianza temporal por píxel, ``v₀``.
- *Transferencia de fotones* (A3): en bloques de 32 × 32 px de cada par, ``v = var(b − a)/2`` y ``m = media``. La
  ganancia de un par es ``K = Σ(v − v₀)/Σ(m − negro)`` con los bloques de ``m ≤ LINEAL``; ``K̂`` y su incertidumbre
  salen de la dispersión entre exposiciones. Lectura: ``√(v₀ − 1/12)/K`` (se quita la cuantización).
- *Linealidad* (A3): ``(m − negro)/t`` de cada bloque frente a la de 100 ms.
- *Comprobación independiente* (A4): varianza temporal de 20 imágenes frente a ``K·(m − negro) + v₀``.
- *Ruido fijo* (información): DSNU y PRNU. No se ve en un par estático, porque no se mueve respecto a la imagen.

**E-1 con el ruido medido**: los mismos patrones y semillas de ``ruido_sesgo.py`` con la cámara medida.

**E-16, speckle real** (serie B): pares disjuntos de imágenes consecutivas; en cada zona, MIG, ``σ_ruido``, ``σ_u`` y
``k = σ_u·MIG/σ_ruido`` como en E-9. Umbral de R-S5: ``max(3,9; k_P95/0,02)`` con los pares de B2 a B4.

Uso::

    python validacion/camara_real.py --procesos 8 --linea-base   # campaña completa (≈ 4 min)
    python validacion/camara_real.py --rapido                    # prueba corta
    python validacion/camara_real.py --inventario                # rehace el inventario

Resultados en ``salida/t26/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import datetime
import itertools
import json
import math
import os
import platform
import re
import sys
import time
from pathlib import Path

import cv2
import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate, mig
from richelieu_dic.io import load_camera_tiff
from richelieu_dic.synthetic import Camera
from richelieu_dic.synthetic.render import render_irradiance

try:
    from validacion import datos
    from validacion import ruido_sesgo as rs
    from validacion.mig_umbral import sigma_ruido, sigma_u
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import datos
    import ruido_sesgo as rs
    from mig_umbral import sigma_ruido, sigma_u

RAIZ = Path(__file__).resolve().parents[1]
INVENTARIO = Path(__file__).with_name("inventario_dmk38ux541.json")
CARPETA = "dmk38ux541"
NOMBRE = re.compile(r"camera([12])_([AB]\d)_([\d.]+)_(\d+)\.tiff")
SERIES = {"A1": 10, "A2": 10, "A3": 22, "A4": 20, "B1": 25, "B2": 10, "B3": 10, "B4": 10, "B5": 10}
CAMARAS = (1, 2)
SATURACION = 4094  # DN (D-064)
BLOQUE = 32
LINEAL = 2000.0  # DN: nivel máximo de los bloques con los que se ajusta la ganancia
CUANTIZACION = 1.0 / 12.0  # DN²
T_REF = 100.0  # ms: exposición de referencia de la linealidad
DESVIO_CODO = 0.01  # el codo es el primer nivel que se aparta de la recta más de esto
MARGEN = 12  # px: medio subset; ROI = zona menos MARGEN, recorte = zona más MARGEN
UMBRAL_PREVIO, OBJETIVO = 3.9, 0.02  # D-052 y R-U1 (px)
SERIES_UMBRAL = ("B2", "B3", "B4")  # donde domina el ruido de la cámara
SERIES_REQUISITO = ("B1", "B5")  # exposición normal: R-U1 con imágenes reales
# Zonas de la hoja (columna y fila inicial y final, en px), dentro del patrón de cada cámara.
ZONAS = {
    1: {"1": (937, 3387, 432, 1381), "2": (913, 3363, 1627, 2654), "3": (889, 3339, 2859, 3897)},
    2: {"1": (1099, 3555, 390, 1429), "2": (1069, 3531, 1645, 2642), "3": (1033, 3495, 2907, 3861)},
}
MOTAS_MM = {"1": 0.23, "2": 0.30, "3": 0.38}
AJUSTES = {
    "PixelFormat": "Mono16", "Gain": 0.0, "GainAuto": "Off", "ExposureAuto": "Off", "Gamma": 1.0, "Sharpness": 0,
    "Denoise": 0, "Contrast": 0, "LUTEnable": False, "ToneMappingEnable": False, "BlackLevel": 240.0,
    "Width": 4504, "Height": 4504,
}  # fmt: skip
COMPLETA = {"camaras": CAMARAS, "n_oscuro": 10, "n_a4": 20, "exposiciones": None, "pares": 12, "zonas": ("1", "2", "3"),
            "e1": {"size": 512, "pares": 20}}  # fmt: skip
RAPIDA = {"camaras": (1,), "n_oscuro": 3, "n_a4": 4, "exposiciones": ("40", "100", "200"), "pares": 2, "zonas": ("3",),
          "e1": {"size": 128, "pares": 3}}  # fmt: skip


# --- Datos -----------------------------------------------------------------------------------------------


def carpeta() -> Path:
    return datos.carpeta_datos() / CARPETA


def leer_nombre(nombre: str) -> dict:
    m = NOMBRE.fullmatch(nombre)
    if m is None:
        raise ValueError(f"nombre de fichero no reconocido: {nombre!r}")
    return {"camara": int(m[1]), "serie": m[2], "exposicion": m[3], "numero": int(m[4])}


def ficheros(base: Path, camara: int, serie: str, exposicion: str | None = None) -> list[Path]:
    """Imágenes de una serie y cámara (y exposición), en el orden de captura."""
    out = []
    for p in (base / serie).glob("*.tiff"):
        d = leer_nombre(p.name)
        if d["serie"] != serie:
            raise ValueError(f"{p.name} está en la carpeta de la serie {serie}")
        if d["camara"] == camara and exposicion in (None, d["exposicion"]):
            out.append((d["numero"], p))
    return [p for _, p in sorted(out)]


def exposiciones(base: Path, camara: int, serie: str) -> list[str]:
    e = {leer_nombre(p.name)["exposicion"] for p in ficheros(base, camara, serie)}
    return sorted(e, key=float)


def pares_disjuntos(fs: list, maximo: int | None = None) -> list[tuple]:
    """Pares consecutivos sin imágenes en común: (0, 1), (2, 3)…"""
    p = [(fs[i], fs[i + 1]) for i in range(0, len(fs) - 1, 2)]
    return p[:maximo]


def comprobar_ajustes(cfg: dict) -> list[str]:
    """Diferencias entre un fichero de ajustes de IC Capture y los acordados (vacía si coincide)."""
    if len(cfg["devices"]) != len(CAMARAS):
        return [f"{len(cfg['devices'])} cámaras en el fichero"]
    return [
        f"cámara {i}: {k} = {d['state'].get(k)!r}, se esperaba {v!r}"
        for i, d in enumerate(cfg["devices"], 1)
        for k, v in AJUSTES.items()
        if d["state"].get(k) != v
    ]


def _entrada(p: Path) -> tuple[str, dict]:
    img, meta = load_camera_tiff(p)
    return f"{p.parent.name}/{p.name}", {
        **leer_nombre(p.name), "sha256": meta["file_sha256"], "shape": list(img.shape),
        "min": int(img.min()), "max": int(img.max()),
    }  # fmt: skip


def generar_inventario(procesos: int = 1) -> dict:
    fs = [p for s in SERIES for c in CAMARAS for p in ficheros(carpeta(), c, s)]
    return dict(rs._mapa(_entrada, fs, procesos))


def cargar_inventario() -> dict:
    return json.loads(INVENTARIO.read_text(encoding="utf-8"))


# --- E-15: estadística de la cámara ------------------------------------------------------------------------


def media_y_varianza(imagenes) -> tuple[np.ndarray, np.ndarray, int]:
    """Media y varianza temporal (ddof = 1) por píxel de un iterable de imágenes; exactas, con enteros."""
    s = s2 = None
    n = 0
    for img in imagenes:
        a = np.asarray(img, dtype=np.int64)
        if s is None:
            s, s2 = np.zeros_like(a), np.zeros_like(a)
        s += a
        s2 += a * a
        n += 1
    if n < 2:
        raise ValueError("hacen falta al menos dos imágenes")
    return s / n, (s2 - s * s / n) / (n - 1), n


def _bloques(z: np.ndarray, b: int = BLOQUE) -> np.ndarray:
    """Bloques ``b × b`` completos, uno por fila."""
    f, c = z.shape[0] // b, z.shape[1] // b
    return z[: f * b, : c * b].reshape(f, b, c, b).swapaxes(1, 2).reshape(f * c, b * b)


def par_uniforme(a, b) -> tuple[np.ndarray, np.ndarray]:
    """Por bloque de un par de imágenes de la misma escena: nivel medio y varianza temporal ``var(b − a)/2``."""
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    return _bloques((a + b) / 2).mean(1), _bloques(b - a).var(1, ddof=1) / 2


def ganancia(m, v, negro: float, v0: float, lineal: float = LINEAL) -> float:
    """``K`` (DN/e⁻) de un par, con los bloques de la zona lineal."""
    k = m <= lineal
    if not k.any():
        raise ValueError("ningún bloque en la zona lineal")
    return float((v[k] - v0).sum() / (m[k] - negro).sum())


def ruido_lectura(v0: float, k: float) -> float:
    """Ruido de lectura en electrones, sin la cuantización."""
    return math.sqrt(v0 - CUANTIZACION) / k


def correlacion_vecinos(a, b) -> tuple[float, float]:
    """Correlación del ruido entre píxeles vecinos (horizontal y vertical), sin las variaciones lentas."""
    d = np.asarray(b, dtype=np.float64) - np.asarray(a, dtype=np.float64)
    d = (d - cv2.blur(d, (31, 31)))[16:-16, 16:-16]
    v = (d * d).mean()
    return float((d[:, 1:] * d[:, :-1]).mean() / v), float((d[1:] * d[:-1]).mean() / v)


def linealidad(niveles: dict[str, np.ndarray], negro: float, paso: float = 250.0) -> list[dict]:
    """Desviación relativa de la recta por nivel (DN), con ``T_REF`` como referencia.

    Solo usa bloques en la zona lineal a ``T_REF``. La mediana en la zona lineal de cada exposición quita los
    cambios de la luz y del tiempo real entre imágenes.
    """
    ref = niveles[f"{T_REF:g}"]
    usar = ref <= LINEAL
    tasa = (ref[usar] - negro) / T_REF
    m_todos, q_todos = [], []
    for t, m in niveles.items():
        q = (m[usar] - negro) / float(t) / tasa
        en_recta = m[usar] <= LINEAL
        if en_recta.sum() < 10:
            continue
        m_todos.append(m[usar])
        q_todos.append(q / np.median(q[en_recta]) - 1.0)
    m, q = np.concatenate(m_todos), np.concatenate(q_todos)
    filas = []
    for lo in np.arange(250.0, 4250.0, paso):
        k = (m >= lo) & (m < lo + paso) & (m < SATURACION - 60)
        if k.sum() >= 30:
            filas.append({"nivel": float(m[k].mean()), "desvio": float(np.median(q[k])), "n": int(k.sum())})
    return filas


def codo(filas: list[dict], desvio: float = DESVIO_CODO) -> float | None:
    """Nivel (DN) en que la respuesta se aparta ``desvio`` de la recta por debajo, interpolado."""
    for a, b in itertools.pairwise(filas):
        if a["desvio"] > -desvio >= b["desvio"]:
            f = (a["desvio"] + desvio) / (a["desvio"] - b["desvio"])
            return a["nivel"] + f * (b["nivel"] - a["nivel"])
    return None


# --- E-15: tareas ------------------------------------------------------------------------------------------


def _leer(p) -> np.ndarray:
    return load_camera_tiff(p)[0]


def tarea_oscuro(t: dict) -> dict:
    media, var, n = media_y_varianza(_leer(p) for p in t["ficheros"])
    v0 = float(var.mean())
    return {
        **t["id"], "n": n, "negro": float(media.mean()), "v0": v0,
        "dsnu_dn": math.sqrt(max(0.0, float(media.var()) - v0 / n)),
        "pixeles_ruidosos": int((var > 25.0).sum()),
    }  # fmt: skip


def tarea_par(t: dict) -> dict:
    a, b = (_leer(p) for p in t["ficheros"])
    m, v = par_uniforme(a, b)
    return {
        **t["id"], "m": m, "v": v, "rho": correlacion_vecinos(a, b), "max": int(max(a.max(), b.max())),
        "saturados": int((a >= SATURACION).sum()),
    }  # fmt: skip


def tarea_a4(t: dict) -> dict:
    """Varianza temporal de la serie A4 (cada imagen escalada a la luz media) y PRNU."""
    ims = [_leer(p) for p in t["ficheros"]]
    luz = np.array([float(i.mean()) for i in ims]) - t["negro"]
    esc = luz.mean() / luz
    n = len(ims)
    s = np.zeros(ims[0].shape)
    for i, e in zip(ims, esc, strict=True):
        s += (i - t["negro"]) * e
    s /= n
    v = np.zeros_like(s)
    for i, e in zip(ims, esc, strict=True):
        v += ((i - t["negro"]) * e - s) ** 2
    v /= n - 1
    r = (s - cv2.blur(s, (9, 9)))[8:-8, 8:-8]
    c = s[8:-8, 8:-8]
    fijo = max(0.0, float((r**2 / c**2).mean()) / (1 - 1 / 81) - float((v[8:-8, 8:-8] / n / c**2).mean()))
    return {
        **t["id"], "n": n, "m": _bloques(s).mean(1) + t["negro"], "v": _bloques(v).mean(1),
        "luz_dispersion": float(luz.std(ddof=1) / luz.mean()), "prnu": math.sqrt(fijo),
    }  # fmt: skip


def resumen_camara(oscuro: list[dict], pares: list[dict], a4: dict | None) -> dict:
    """Valores de una cámara (P-9) a partir de sus tareas."""
    negro = float(np.mean([o["negro"] for o in oscuro]))
    v0 = float(np.mean([o["v0"] for o in oscuro]))
    ks = [ganancia(p["m"], p["v"], negro, v0) for p in pares if (p["m"] <= LINEAL).sum() >= 100]
    k = rs.sesgo(ks)
    lec = ruido_lectura(v0, k["b"])
    u_v0 = float(np.std([o["v0"] for o in oscuro], ddof=1)) if len(oscuro) > 1 else 0.0
    u_lec = lec * math.hypot(k["u"] / k["b"], 0.5 * u_v0 / (v0 - CUANTIZACION))
    lin = linealidad({p["exposicion"]: p["m"] for p in pares}, negro)
    nivel_codo = codo(lin)
    out = {
        "negro": negro,
        "v0": v0,
        "K": k["b"],
        "u_K": k["u"],
        "K_por_exposicion": ks,
        "lectura_e": lec,
        "u_lectura_e": u_lec,
        "saturacion": max(p["max"] for p in pares),
        "saturados": max(p["saturados"] for p in pares),
        "pozo_e": (SATURACION - negro) / k["b"],
        "pozo_max_dn_e": Camera().max_dn / k["b"],
        "linealidad": lin,
        "codo_dn": nivel_codo,
        "codo_e": None if nivel_codo is None else (nivel_codo - negro) / k["b"] / (1 - DESVIO_CODO),
        "rho_max": max(abs(r) for p in pares for r in p["rho"]),
        "oscuro": oscuro,
    }
    if a4 is not None:
        s = a4["m"] <= LINEAL
        out["a4"] = {
            "razon_varianza": float(a4["v"][s].sum() / (k["b"] * (a4["m"][s] - negro) + v0).sum()),
            "prnu": a4["prnu"],
            "luz_dispersion": a4["luz_dispersion"],
            "n": a4["n"],
        }
    return out


def camara_medida(c: dict) -> Camera:
    """Cámara sintética con la ganancia, la lectura y el negro medidos (sin la no linealidad)."""
    return Camera(full_well=c["pozo_max_dn_e"], read_noise=c["lectura_e"], black_level=round(c["negro"]))


def campana_e15(cfg: dict, procesos: int) -> dict:
    base = carpeta()
    osc, par = [], []
    for c in cfg["camaras"]:
        for s in ("A1", "A2"):
            osc.append({"id": {"camara": c, "serie": s}, "ficheros": ficheros(base, c, s)[: cfg["n_oscuro"]]})
        for e in cfg["exposiciones"] or exposiciones(base, c, "A3"):
            (f,) = pares_disjuntos(ficheros(base, c, "A3", e))
            par.append({"id": {"camara": c, "exposicion": e}, "ficheros": f})
    memoria = min(procesos, 4)  # ≈ 1,5 GB por proceso con imágenes de 4504 px
    r_osc = rs._mapa(tarea_oscuro, osc, memoria)
    r_par = rs._mapa(tarea_par, par, memoria)
    negro = {c: float(np.mean([o["negro"] for o in r_osc if o["camara"] == c])) for c in cfg["camaras"]}
    a4 = [
        {"id": {"camara": c}, "negro": negro[c], "ficheros": ficheros(base, c, "A4")[: cfg["n_a4"]]}
        for c in cfg["camaras"]
    ]
    r_a4 = rs._mapa(tarea_a4, a4, min(procesos, 2))
    return {
        str(c): resumen_camara(
            [o for o in r_osc if o["camara"] == c],
            [p for p in r_par if p["camara"] == c],
            next(a for a in r_a4 if a["camara"] == c),
        )
        for c in cfg["camaras"]
    }


def tarea_e1(t: dict) -> dict:
    """Un par de la configuración de referencia de E-1 (mismo patrón y semillas) con otra cámara."""
    cam = Camera(**t["camara"])
    irr = render_irradiance(
        rs._patron(t["size"], t["diametro"], t["semilla"]), None, (t["size"], t["size"]), cam
    )
    return rs.par_estatico(irr, cam, (*t["semilla"], 10))


def campana_e1(camara: Camera, cfg: dict, procesos: int) -> dict:
    d = rs.REFERENCIA["diametro"]
    tareas = [
        {"camara": camara.to_dict(), "size": cfg["size"], "diametro": d,
         "semilla": (rs.SEMILLA, 1, int(d * 10), i)}
        for i in range(cfg["pares"])
    ]  # fmt: skip
    fs = rs._mapa(tarea_e1, tareas, procesos)
    u, v = (rs.ruido([f[c] for f in fs]) for c in ("sigma_u", "sigma_v"))
    return {
        "camara": camara.to_dict(), "u": u, "v": v, "validos_min": min(f["validos"] for f in fs),
        "cumple": rs.cumple_ruido(u) and rs.cumple_ruido(v),
    }  # fmt: skip


# --- E-16: speckle real --------------------------------------------------------------------------------------


def recortar(img: np.ndarray, zona) -> np.ndarray:
    """Zona con ``MARGEN`` px de contexto a cada lado."""
    x0, x1, y0, y1 = zona
    return img[y0 - MARGEN : y1 + MARGEN, x0 - MARGEN : x1 + MARGEN]


def roi_zona(forma) -> np.ndarray:
    """Centros de POI cuyo subset queda dentro de la zona."""
    r = np.zeros(forma, dtype=bool)
    r[2 * MARGEN : forma[0] - 2 * MARGEN, 2 * MARGEN : forma[1] - 2 * MARGEN] = True
    return r


def fraccion_oscura(img: np.ndarray) -> float:
    """Cobertura de negro, con el umbral de Otsu."""
    a = (img >> 4).astype(np.uint8)
    t, _ = cv2.threshold(a, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    return float((a <= t).mean())


def sin_plano(x, y, z) -> np.ndarray:
    a = np.column_stack([np.ones(len(x)), x - np.mean(x), y - np.mean(y)])
    return z - a @ np.linalg.lstsq(a, z, rcond=None)[0]


def medir_par(a, b) -> dict:
    """Un par de recortes: como ``mig_umbral.par``, con ROI y los estadísticos de E-1."""
    a, b = np.ascontiguousarray(a), np.ascontiguousarray(b)
    roi = roi_zona(a.shape)
    r = correlate(a, b, roi)
    ok = r.status == 0
    zona = (slice(MARGEN, -MARGEN),) * 2
    az, bz = a[zona], b[zona]
    m, sn = mig(az), sigma_ruido(az, bz)
    su, _ = sigma_u(r)
    elegible = roi[np.rint(r.y).astype(int), np.rint(r.x).astype(int)]  # los demás no se calculan (estado 6)
    validos = float(ok[elegible].mean())
    x, y = r.x[ok], r.y[ok]
    p1, p99 = np.percentile(az, [1, 99])
    return {
        "mig": m, "sigma_ruido": sn, "razon": m / sn, "sigma_uv": su, "k": su * m / sn, "validos": validos,
        "poi": int(elegible.sum()), "sigma_u": float(np.std(r.u[ok])), "sigma_v": float(np.std(r.v[ok])),
        "sigma_u_sin_plano": float(np.std(sin_plano(x, y, r.u[ok]))),
        "sigma_v_sin_plano": float(np.std(sin_plano(x, y, r.v[ok]))),
        "media_u": float(np.mean(r.u[ok])), "media_v": float(np.mean(r.v[ok])),
        "oscura": fraccion_oscura(az), "contraste": float((p99 - p1) / Camera().max_dn), "p99": float(p99),
        "saturados": int((az >= SATURACION).sum() + (bz >= SATURACION).sum()),
    }  # fmt: skip


def tarea_speckle(t: dict) -> list[dict]:
    a, b = (_leer(p) for p in t["ficheros"])
    c = t["id"]["camara"]
    return [
        {**t["id"], "zona": z, **medir_par(recortar(a, ZONAS[c][z]), recortar(b, ZONAS[c][z]))}
        for z in t["zonas"]
    ]


def umbral_rs5(ks, previo: float = UMBRAL_PREVIO, objetivo: float = OBJETIVO) -> dict:
    """Regla de D-066: ``max(previo, k_P95/objetivo)``, redondeado hacia arriba a una décima."""
    k95 = float(np.percentile(np.asarray(ks, dtype=np.float64), 95))
    medido = k95 / objetivo
    return {
        "k_p95": k95, "medido": medido, "umbral": max(previo, math.ceil(round(medido * 10, 9)) / 10),
        "k_mediana": float(np.median(ks)), "k_p5": float(np.percentile(ks, 5)), "n": len(ks),
    }  # fmt: skip


def resumen_speckle(filas: list[dict]) -> dict:
    """R-U1 por cámara, serie y zona; umbral de R-S5 y su comprobación directa."""
    pares = [f for f in filas if f["serie"] in SERIES and f["serie"].startswith("B")]
    grupos = []
    for c, s, z in sorted({(f["camara"], f["serie"], f["zona"]) for f in pares}):
        g = [f for f in pares if (f["camara"], f["serie"], f["zona"]) == (c, s, z)]
        u, v = (rs.ruido([f[q] for f in g]) for q in ("sigma_u", "sigma_v"))
        medias = ("mig", "sigma_ruido", "razon", "k", "oscura", "contraste", "p99",
                  "sigma_u_sin_plano", "sigma_v_sin_plano")  # fmt: skip
        grupos.append({
            "camara": c, "serie": s, "zona": z, "u": u, "v": v, "validos_min": min(f["validos"] for f in g),
            "saturados": max(f["saturados"] for f in g), "poi": g[0]["poi"],
            **{q: float(np.mean([f[q] for f in g])) for q in medias},
            "cumple": rs.cumple_ruido(u) and rs.cumple_ruido(v) and min(f["validos"] for f in g) == 1.0,
        })  # fmt: skip
    umbral = umbral_rs5([f["k"] for f in pares if f["serie"] in SERIES_UMBRAL])
    dentro = [f for f in pares if f["razon"] >= umbral["umbral"]]
    fuera = [f for f in pares if f["razon"] < umbral["umbral"]]
    requisito = [g for g in grupos if g["serie"] in SERIES_REQUISITO]
    return {
        "grupos": grupos,
        "cumple_ru1": bool(requisito) and all(g["cumple"] for g in requisito),
        "peor_ru1": max((max(g["u"]["valor"], g["v"]["valor"]) for g in requisito), default=None),
        "umbral": umbral,
        "comprobacion": {
            "n_sobre": len(dentro),
            "sigma_max_sobre": max((f["sigma_uv"] for f in dentro), default=None),
            "n_bajo": len(fuera),
            "sigma_min_bajo": min((f["sigma_uv"] for f in fuera), default=None),
            "cumple": bool(dentro) and all(f["sigma_uv"] <= OBJETIVO for f in dentro),
        },
    }


def no_linealidad(filas: list[dict]) -> list[dict]:
    """B1 (blanco por encima del codo) frente a B2 (en la zona lineal): σ medida y la que daría solo el ruido."""
    out = []
    for f in filas:
        if f["serie"] != "B1-B2":
            continue
        s2 = [
            np.mean([g["sigma_uv"] ** 2 for g in filas
                     if (g["serie"], g["camara"], g["zona"]) == (s, f["camara"], f["zona"])])
            for s in ("B1", "B2")
        ]  # fmt: skip
        out.append({"camara": f["camara"], "zona": f["zona"], "sigma": f["sigma_uv"],
                    "esperada": float(math.sqrt(sum(s2) / 2))})  # fmt: skip
    return out


def campana_e16(cfg: dict, procesos: int) -> dict:
    base = carpeta()
    tareas = []
    for c in cfg["camaras"]:
        for s in (s for s in SERIES if s.startswith("B")):
            fs = ficheros(base, c, s)
            for i, f in enumerate(pares_disjuntos(fs, cfg["pares"])):
                tareas.append(
                    {"id": {"camara": c, "serie": s, "par": i}, "ficheros": f, "zonas": cfg["zonas"]}
                )
        cruzado = (ficheros(base, c, "B1")[-1], ficheros(base, c, "B2")[0])
        tareas.append(
            {"id": {"camara": c, "serie": "B1-B2", "par": 0}, "ficheros": cruzado, "zonas": cfg["zonas"]}
        )
    filas = [f for fs in rs._mapa(tarea_speckle, tareas, procesos) for f in fs]
    return {"filas": filas, "resumen": resumen_speckle(filas), "no_linealidad": no_linealidad(filas)}


# --- Campaña y salida ------------------------------------------------------------------------------------------


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False) -> dict:
    t0 = time.perf_counter()

    def aviso(texto):
        if progreso:
            print(f"[{time.perf_counter() - t0:5.0f} s] {texto}", flush=True)

    ajustes = {
        p.name: comprobar_ajustes(json.loads(p.read_text(encoding="utf-8-sig")))
        for p in sorted(carpeta().glob("config_cam*.json"))
    }
    aviso(f"ajustes: {ajustes}")
    e15 = campana_e15(cfg, procesos)
    aviso("E-15 hecha")
    e1 = {c: campana_e1(camara_medida(r), cfg["e1"], procesos) for c, r in e15.items()}
    aviso("E-1 con la cámara medida, hecha")
    e16 = campana_e16(cfg, procesos)
    aviso("E-16 hecha")
    return {
        "parametros": {"configuracion": cfg, "bloque": BLOQUE, "lineal": LINEAL, "margen": MARGEN, "zonas": ZONAS,
                       "series_umbral": SERIES_UMBRAL, "umbral_previo": UMBRAL_PREVIO, "objetivo": OBJETIVO},
        "ajustes": ajustes,
        "e15": e15,
        "e1": e1,
        "e16": e16,
        "entorno": {"commit": rs._git(), "python": platform.python_version(), "numpy": np.__version__,
                    "opencv": cv2.__version__, "plataforma": platform.platform(),
                    "core": core._core.version() if core.HAVE_CORE else None},
        "tiempo_s": time.perf_counter() - t0,
    }  # fmt: skip


def linea_base(res: dict) -> dict:
    comun = {"commit": res["entorno"]["commit"], "fecha": datetime.date.today().isoformat()}
    claves = (
        "negro",
        "v0",
        "K",
        "u_K",
        "lectura_e",
        "u_lectura_e",
        "saturacion",
        "pozo_e",
        "codo_dn",
        "rho_max",
    )
    r = res["e16"]["resumen"]
    return {
        "E-15": {
            **comun,
            "camaras": {
                c: {**{k: v[k] for k in claves}, "a4": v["a4"],
                    "E-1": {k: res["e1"][c][k] for k in ("camara", "u", "v", "cumple")}}
                for c, v in res["e15"].items()
            },
        },
        "E-16": {
            **comun, "umbral": r["umbral"], "comprobacion": r["comprobacion"], "cumple_ru1": r["cumple_ru1"],
            "peor_ru1": r["peor_ru1"],
            "grupos": [{k: g[k] for k in ("camara", "serie", "zona", "u", "v", "razon", "k")} for g in r["grupos"]],
        },
    }  # fmt: skip


def tabla(res: dict) -> str:
    out = ["| Cámara | Negro (DN) | K (DN/e⁻) | Lectura (e⁻) | Pozo (e⁻) | Codo (DN) | Saturación | ρ máx. | A4: var/predicha | PRNU | E-1: σ̂ + 2u |",
           "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]  # fmt: skip
    for c, r in res["e15"].items():
        e1 = res["e1"][c]
        nivel = "—" if r["codo_dn"] is None else f"{r['codo_dn']:.0f}"
        out.append(
            f"| {c} | {r['negro']:.2f} | {r['K']:.4f} ± {2 * r['u_K']:.4f} | {r['lectura_e']:.2f} ± {2 * r['u_lectura_e']:.2f} | "
            f"{r['pozo_e']:.0f} | {nivel} | {r['saturacion']} ({r['saturados']} px) | {r['rho_max']:.4f} | "
            f"{r['a4']['razon_varianza']:.4f} | {100 * r['a4']['prnu']:.2f} % | {max(e1['u']['valor'], e1['v']['valor']):.5f} |"
        )
    for c, r in res["e15"].items():
        out += ["", f"Linealidad, cámara {c}: " + ", ".join(f"{f['nivel']:.0f}: {100 * f['desvio']:+.2f} %" for f in r["linealidad"])]  # fmt: skip
    out += ["", "| Cám. | Serie | Zona | MIG | σ_ruido | MIG/σ | σ̂_u + 2u | σ̂_v + 2u | sin plano u/v | k | Oscura | Contraste | Válidos mín. | Sat. |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]  # fmt: skip
    for g in res["e16"]["resumen"]["grupos"]:
        out.append(
            f"| {g['camara']} | {g['serie']} | {g['zona']} | {g['mig']:.1f} | {g['sigma_ruido']:.2f} | {g['razon']:.1f} | "
            f"{g['u']['valor']:.4f} | {g['v']['valor']:.4f} | {g['sigma_u_sin_plano']:.4f}/{g['sigma_v_sin_plano']:.4f} | "
            f"{g['k']:.3f} | {g['oscura']:.2f} | {g['contraste']:.2f} | {g['validos_min']:.4f} | {g['saturados']} |"
        )
    return "\n".join(out)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "t26")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: una cámara, una zona, pocos pares")
    ap.add_argument("--inventario", action="store_true", help=f"solo rehace {INVENTARIO.name}")
    ap.add_argument(
        "--linea-base", action="store_true", help=f"actualiza E-15 y E-16 en {rs.LINEA_BASE.name}"
    )
    args = ap.parse_args()
    if args.inventario:
        texto = json.dumps(generar_inventario(args.procesos), indent=1, ensure_ascii=False)
        INVENTARIO.write_text(texto + "\n", encoding="utf-8", newline="\n")
        print("inventario:", INVENTARIO)
        return
    res = campana(RAPIDA if args.rapido else COMPLETA, procesos=args.procesos, progreso=True)
    args.out.mkdir(parents=True, exist_ok=True)
    fichero = args.out / ("resultados_rapido.json" if args.rapido else "resultados.json")
    fichero.write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    r = res["e16"]["resumen"]
    print(
        "\nR-U1 real:",
        r["cumple_ru1"],
        r["peor_ru1"],
        "\nUmbral:",
        r["umbral"],
        "\nComprobación:",
        r["comprobacion"],
    )
    print("B1 frente a B2:", res["e16"]["no_linealidad"])
    if args.linea_base:
        if args.rapido:
            print("--linea-base no se aplica con --rapido")
        else:
            rs.escribir_linea_base(rs.LINEA_BASE, linea_base(res))
            print("línea base:", rs.LINEA_BASE)
    print("resultados:", fichero)


if __name__ == "__main__":
    main()
