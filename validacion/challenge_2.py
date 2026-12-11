"""Campaña E-8 (T-23, C-8 segunda parte): DIC Challenge 2D 2.0 (imágenes «Star»).

Resolución espacial, ruido y MEI con las definiciones del artículo (Reu et al., 2022; D-058):

- Corte: la fila central (y = 250), donde la amplitud de la verdad es constante: ``v = 0,5`` px (Star 1, 2 y 5) o
  ``∂v/∂Y = 0,05`` (Star 3, 4 y 6). Razón = medida / amplitud, frente al periodo ``λ(x)`` de ``datos.Estrella``.
- ``ℓ₁₀%``: periodo en el que un polinomio de orden 12 ajustado a la razón cruza por primera vez 0,9, recorriendo
  desde el mayor periodo hacia los menores. ``inf`` si ya está por debajo en el mayor periodo (fuera del rango).
- Ruido ``σ``: desviación típica (ddof = 1) del mismo corte en la imagen sin deformar con ruido.
- MEI: ``σ·ℓ₁₀%`` (desplazamiento) y ``σ·ℓ₁₀%²`` (deformación); el MEI de un código es la media de sus tres menores
  valores entre tamaños de subset.

Configuraciones: referencia (``correlate`` por defecto: subset 25, paso 8, orden 1; deformación por ajuste de plano
de 7 POI, VSG 73) y fina (subset 21, paso 4, ventana 5, VSG 37), con la rejilla anclada en la fila 250. Imágenes de
8 bit en ``float64`` (D-031), sin opciones por conjunto.

Criterio (coherencia con T-21): en cada conjunto y configuración, ``|ℓ₁₀%,medido / ℓ₁₀%,teo − 1| ≤ 5 %``, con
``ℓ₁₀%,teo`` el mismo ajuste aplicado a la razón teórica (proyección sobre la función de forma, A.10, y en
deformación por la transferencia del ajuste de plano) en las mismas x; si la teoría no es determinable en el rango,
la medida tampoco. Además, ≥ 99 % de POI válidos en el corte de desplazamiento y la verdad de ``datos.Estrella``
comprobada con las imágenes sin ruido (Star 1 y Star 3). Como información, un barrido de subsets 9–49 (órdenes 1
y 2) en Star 2 y 5 para T-24.

Uso::

    python validacion/challenge_2.py                  # campaña completa (necesita datasets/)
    python validacion/challenge_2.py --linea-base     # además añade E-8 a linea_base_etapa2.json
    python validacion/challenge_2.py --rapido         # prueba corta (Star 1, 2 y 3 con la referencia)

Resultados en ``salida/e8/`` (fuera de git): ``resultados.json`` y los cortes en CSV.
"""

from __future__ import annotations

import argparse
import datetime
import functools
import json
import math
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial

from richelieu_dic import core
from richelieu_dic.dic2d import correlate
from richelieu_dic.dic2d.strain import plane_fit_gradient_ref

try:
    from validacion import datos
    from validacion import resolucion as rz
    from validacion import ruido_sesgo as rs
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import datos
    import resolucion as rz
    import ruido_sesgo as rs

RAIZ = rs.RAIZ
LINEA_BASE = rs.LINEA_BASE
FILA = 250  # fila central (máximo de la verdad)
UMBRAL = 0.9  # 10 % de atenuación
GRADO_POLI = 12
TOL_COHERENCIA = 0.05  # |ℓ_medido/ℓ_teo − 1| (provisional, D-058)
VALIDOS_MIN = 0.99
TRES = 3  # MEI de un código: media de los tres menores

CONFIGS = {
    "referencia": {"subset": 25, "step": 8, "order": 1, "ventana": 7},  # VSG 73
    "fina": {"subset": 21, "step": 4, "order": 1, "ventana": 5},  # VSG 37 (D-054)
}
TODOS = ("Star1", "Star2", "Star3", "Star4", "Star5", "Star6")
COMPLETA = {
    "conjuntos": TODOS,
    "configs": ("referencia", "fina"),
    "verdad": True,
    "barrido": {
        "conjuntos": ("Star2", "Star5"),
        "subsets": tuple(range(9, 50, 4)),
        "ordenes": (1, 2),
        "paso": 4,
    },
}
RAPIDA = {
    "conjuntos": ("Star1", "Star2", "Star3"),
    "configs": ("referencia",),
    "verdad": False,
    "barrido": None,
}


# --- Análisis de cortes (sobre arrays; T-24 lo aplica a los CSV de Results/) ---------------------------------


def l10(lam, razon, grado: int = GRADO_POLI, umbral: float = UMBRAL, paso: float = 0.01) -> float:
    """Periodo en el que el polinomio de orden ``grado`` ajustado a ``razon(lam)`` cruza ``umbral`` por primera vez,
    desde el mayor ``lam`` hacia los menores (interpolación lineal en una malla de ``paso`` px).

    ``inf`` si el ajuste ya está por debajo del umbral en el mayor periodo (ℓ₁₀% fuera del rango); ``nan`` si no lo
    cruza en todo el rango o no hay puntos suficientes.
    """
    lam = np.asarray(lam, dtype=np.float64)
    razon = np.asarray(razon, dtype=np.float64)
    m = np.isfinite(lam) & np.isfinite(razon)
    if m.sum() <= grado:
        return math.nan
    P = Polynomial.fit(lam[m], razon[m], grado)
    hi, lo = float(lam[m].max()), float(lam[m].min())
    g = hi - paso * np.arange(int((hi - lo) / paso) + 1)
    f = P(g)
    bajo = np.flatnonzero(f < umbral)
    if bajo.size == 0:
        return math.nan
    i = int(bajo[0])
    if i == 0:
        return math.inf
    return float(g[i - 1] + (g[i] - g[i - 1]) * (umbral - f[i - 1]) / (f[i] - f[i - 1]))


def transferencia_plano(lam, ventana: int, paso: int):
    """Razón entre la pendiente del ajuste lineal (ventana de ``ventana`` POI a ``paso`` px, pesos uniformes) de
    ``sin(2πy/λ)`` y su derivada en 0: ``Σ k·sin(ωk) / (ω Σ k²)``."""
    lam = np.atleast_1d(np.asarray(lam, dtype=np.float64))
    k = (np.arange(ventana) - ventana // 2) * float(paso)
    w = 2.0 * np.pi / lam[:, None]
    out = np.sum(k * np.sin(w * k), axis=1) / (2.0 * np.pi / lam * np.sum(k * k))
    return out


@functools.cache
def _razon_teo(subset: int, order: int, lam: float) -> float:
    return rz.razon_teorica(subset, order, lam)


def razon_teorica_corte(lam, subset: int, order: int, tipo: str, ventana: int = 7, paso: int = 8):
    """Razón teórica en cada periodo: proyección sobre la función de forma (A.10) y, en deformación, por la
    transferencia del ajuste de plano (D-051)."""
    lam = np.asarray(lam, dtype=np.float64)
    r = np.array([_razon_teo(int(subset), int(order), round(float(x), 6)) for x in lam])
    if tipo == "deformacion":
        r = r * transferencia_plano(lam, ventana, paso)
    return r


def l10_exacto(subset: int, order: int, tipo: str, ventana: int = 7, paso: int = 8, lam_max: float = 2000.0):
    """ℓ₁₀% de la razón teórica continua: primer cruce de 0,9 desde ``lam_max`` (malla de 0,5 px y bisección)."""

    def f(x):
        return float(razon_teorica_corte([x], subset, order, tipo, ventana, paso)[0]) - UMBRAL

    g = np.arange(lam_max, float(subset), -0.5)
    prev = g[0]
    if f(prev) < 0:
        return math.inf
    for x in g[1:]:
        if f(x) < 0:
            lo, hi = float(x), float(prev)
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                if f(mid) < 0:
                    lo = mid
                else:
                    hi = mid
            return 0.5 * (lo + hi)
        prev = x
    return math.nan


def mei(sigma: float, l: float, tipo: str) -> float:
    """MEI del artículo: ``σ·ℓ₁₀%`` (desplazamiento) o ``σ·ℓ₁₀%²`` (deformación)."""
    return float(sigma) * float(l) ** (1 if tipo == "desplazamiento" else 2)


def mei_codigo(valores) -> float:
    """Media de los tres menores MEI finitos (el MEI de un código en el artículo)."""
    v = np.sort(np.asarray([x for x in valores if x is not None and math.isfinite(x)], dtype=np.float64))
    return float(v[:TRES].mean()) if v.size >= TRES else math.nan


def ruido_corte(valores) -> float:
    """σ (ddof = 1) de los valores finitos del corte."""
    v = np.asarray(valores, dtype=np.float64)
    v = v[np.isfinite(v)]
    return float(np.std(v, ddof=1)) if v.size > 1 else math.nan


def coherente(l_med: float, l_teo: float, tol: float = TOL_COHERENCIA) -> bool:
    """Criterio de coherencia: los dos fuera del rango (``inf``), o ``|l_med/l_teo − 1| ≤ tol``."""
    if math.isinf(l_teo) or math.isinf(l_med):
        return math.isinf(l_teo) and math.isinf(l_med)
    if not (math.isfinite(l_med) and math.isfinite(l_teo)):
        return False
    return abs(l_med / l_teo - 1.0) <= tol


# --- Correlación ---------------------------------------------------------------------------------------------


def corte(r, ventana: int, fila: int = FILA) -> dict:
    """Corte en la fila ``fila`` de un ``Dic2DResult``: ``x``, ``v`` y ``eyy`` (= ∂v/∂Y por ajuste de plano de
    ``ventana`` POI) y ``estado``. NaN donde el POI no es válido o la ventana no está completa."""
    fila_m = np.asarray(r.y) == fila
    if not fila_m.any():
        raise ValueError(f"la rejilla no tiene POI en la fila {fila}")
    v = np.where(np.asarray(r.status) == 0, r.v, np.nan)
    e = plane_fit_gradient_ref(r, ventana).H[:, 1, 1]
    return {
        "x": np.asarray(r.x)[fila_m].astype(np.float64),
        "v": v[fila_m],
        "eyy": e[fila_m],
        "estado": np.asarray(r.status)[fila_m],
    }


@functools.lru_cache(maxsize=1)
def _catalogo() -> dict:
    return {c.id: c for c in datos.catalogo_challenge_2()}


def _correlar(c, imagen: str, p: dict):
    ref = c.cargar_referencia().astype(np.float64)
    nombre = c.imagenes[0].nombre if imagen == "deformada" else c.imagen_ruido
    cur = c.cargar(nombre).astype(np.float64)
    return correlate(ref, cur, subset=p["subset"], step=p["step"], order=p["order"], grid_origin=(0, FILA))


def medir_deformada(cr: dict, verdad, p: dict) -> dict:
    """Métricas de la imagen deformada a partir de un corte (``corte``) y la verdad (``datos.Estrella``)."""
    tipo = verdad.tipo
    lam = verdad.periodo(cr["x"])
    med = cr["v"] if tipo == "desplazamiento" else cr["eyy"]
    razon = med / verdad.amplitud
    teo = razon_teorica_corte(lam, p["subset"], p["order"], tipo, p["ventana"], p["step"])
    l_med, l_teo = l10(lam, razon), l10(lam, teo)
    lejos = lam >= 1.5 * p["subset"]
    d = np.abs(razon - teo)
    return {
        "tipo": tipo,
        "n_corte": int(cr["x"].size),
        "validos_corte": float(np.mean(cr["estado"] == 0)),
        "finitos_medida": float(np.mean(np.isfinite(med))),
        "l10_medido": l_med,
        "l10_teo_ajuste": l_teo,
        "l10_teo_exacto": l10_exacto(p["subset"], p["order"], tipo, p["ventana"], p["step"]),
        "desviacion": (l_med / l_teo - 1.0) if math.isfinite(l_med) and math.isfinite(l_teo) else math.nan,
        "coherente": coherente(l_med, l_teo),
        "lam_max": float(np.max(lam)),
        "dispersion_mediana": float(np.nanmedian(d)),
        "dispersion_max_lejos": float(np.nanmax(d[lejos])) if np.any(lejos & np.isfinite(d)) else math.nan,
        "razon_lam_max": float(np.nanmean(razon[-5:])),
        "teo_lam_max": float(teo[-1]),
    }


def tarea(args: dict) -> dict:
    """Una correlación: ``{"conjunto", "config", "params", "imagen": "deformada" | "ruido", "out"}``."""
    t0 = time.perf_counter()
    c = _catalogo()[args["conjunto"]]
    p = args["params"]
    r = _correlar(c, args["imagen"], p)
    cr = corte(r, p["ventana"])
    fila = {
        "conjunto": c.id,
        "config": args["config"],
        "imagen": args["imagen"],
        **{k: p[k] for k in ("subset", "step", "order", "ventana")},
        "vsg": (p["ventana"] - 1) * p["step"] + p["subset"],
        "validos": float(np.mean(r.status == 0)),
    }
    verdad = c.imagenes[0].verdad
    if args["imagen"] == "deformada":
        fila.update(medir_deformada(cr, verdad, p))
    else:
        fila.update(
            {
                "tipo": verdad.tipo,
                "validos_corte": float(np.mean(cr["estado"] == 0)),
                "sigma_v": ruido_corte(cr["v"]),
                "sigma_eyy": ruido_corte(cr["eyy"]),
            }
        )
    if args.get("out") is not None:
        lam = verdad.periodo(cr["x"])
        base = Path(args["out"]) / f"{c.id}_{args['config']}_{args['imagen']}.csv"
        cab = "x,lambda,v,eyy,estado"
        np.savetxt(
            base,
            np.column_stack([cr["x"], lam, cr["v"], cr["eyy"], cr["estado"]]),
            delimiter=",",
            header=cab,
            comments="",
            fmt=["%.0f", "%.4f", "%.8g", "%.8g", "%d"],
        )
    fila["tiempo_s"] = time.perf_counter() - t0
    return fila


def verdad_columnas(sid: str, x_min: int = 1050, paso: int = 4, subset: int = 41, order: int = 2) -> dict:
    """Comprueba la verdad de ``datos.Estrella`` con una imagen sin ruido (Star 1 o Star 3).

    Correlación con subset grande y orden 2 en las columnas ``x ≥ x_min`` (λ ≥ 85 px en Star 1 a 4) y, en cada
    columna de POI, ajuste por mínimos cuadrados a lo largo de ``y``. Star 1 (desplazamiento): ``v ≈ a cos θ + b sin
    θ + c`` con ``θ = 2π(y − 250)/λ``; da la amplitud relativa a ``0,5·teoría`` y la fila del máximo. Star 3
    (deformación): ``v ≈ a sin θ + b cos θ + c₂ sin 2θ + d₂ cos 2θ + e + s·(y − 250)``; da la amplitud de ``∂v/∂Y``
    relativa a ``0,05·teoría``, el desfase y la pendiente media ``s`` (Green-Lagrange daría −A²/4 = −6,25e-4).
    """
    c = _catalogo()[sid]
    verdad = c.imagenes[0].verdad
    ref = c.cargar_referencia().astype(np.float64)
    cur = c.cargar(c.imagenes[0].nombre).astype(np.float64)
    roi = np.zeros(ref.shape, dtype=bool)
    roi[:, x_min:] = True
    r = correlate(ref, cur, roi, subset=subset, step=paso, order=order, grid_origin=(0, FILA))
    ny, nx = r.grid_shape
    X, Y = r.x.reshape(ny, nx), r.y.reshape(ny, nx)
    V, ok = r.v.reshape(ny, nx), (r.status == 0).reshape(ny, nx)
    cols = []
    for j in range(nx):
        m = ok[:, j]
        if m.sum() < 20 or X[0, j] < x_min:
            continue
        y, v = Y[m, j], V[m, j]
        lam = float(verdad.periodo(X[0, j]))
        w = 2.0 * np.pi / lam
        th = w * (y - FILA)
        teo = rz.razon_teorica(subset, order, lam)
        if verdad.tipo == "desplazamiento":
            A = np.column_stack([np.cos(th), np.sin(th), np.ones_like(y)])
            k, *_ = np.linalg.lstsq(A, v, rcond=None)
            amp = float(np.hypot(k[0], k[1]))
            cols.append(
                {
                    "x": float(X[0, j]),
                    "lam": lam,
                    "amplitud_rel": amp / (verdad.amplitud * teo),
                    "y_max": FILA + float(np.arctan2(k[1], k[0])) / w,
                }
            )
        else:
            A = np.column_stack(
                [np.sin(th), np.cos(th), np.sin(2 * th), np.cos(2 * th), np.ones_like(y), y - FILA]
            )
            k, *_ = np.linalg.lstsq(A, v, rcond=None)
            amp = float(np.hypot(k[0], k[1])) * w
            cols.append(
                {
                    "x": float(X[0, j]),
                    "lam": lam,
                    "amplitud_rel": amp / (verdad.amplitud * teo),
                    "desfase": float(np.arctan2(-k[1], k[0])) / w,
                    "pendiente": float(k[5]),
                    "armonico_2": float(np.hypot(k[2], k[3])) * 2 * w,
                }
            )
    out = {
        "conjunto": sid,
        "tipo": verdad.tipo,
        "subset": subset,
        "order": order,
        "paso": paso,
        "columnas": cols,
    }
    a = np.array([q["amplitud_rel"] for q in cols])
    out["amplitud_rel_max_desv"] = float(np.max(np.abs(a - 1.0)))
    if verdad.tipo == "desplazamiento":
        out["y_max_max_desv"] = float(np.max(np.abs(np.array([q["y_max"] for q in cols]) - FILA)))
        out["cumple"] = out["amplitud_rel_max_desv"] <= 0.01 and out["y_max_max_desv"] <= 0.1
    else:
        out["pendiente_max"] = float(np.max(np.abs([q["pendiente"] for q in cols])))
        out["cumple"] = out["amplitud_rel_max_desv"] <= 0.01 and out["pendiente_max"] <= 1e-4
    return out


def tarea_verdad(args: dict) -> dict:
    return verdad_columnas(args["conjunto"])


# --- Campaña -------------------------------------------------------------------------------------------------


def tareas_campana(cfg: dict, out: Path | None) -> list[tuple]:
    t = []
    if cfg.get("barrido"):
        b = cfg["barrido"]
        for sid in b["conjuntos"]:
            for order in b["ordenes"]:
                for L in b["subsets"]:
                    p = {"subset": L, "step": b["paso"], "order": order, "ventana": 5}
                    for im in ("deformada", "ruido"):
                        t.append(
                            (
                                "barrido",
                                {"conjunto": sid, "config": f"L{L}o{order}", "params": p, "imagen": im},
                            )
                        )
    for sid in cfg["conjuntos"]:
        c = _catalogo()[sid]
        for nombre in cfg["configs"]:
            for im in ("deformada", "ruido") if c.imagen_ruido else ("deformada",):
                args = {
                    "conjunto": sid,
                    "config": nombre,
                    "params": CONFIGS[nombre],
                    "imagen": im,
                    "out": out,
                }
                t.append(("principal", args))
    if cfg.get("verdad"):
        t += [("verdad", {"conjunto": "Star1"}), ("verdad", {"conjunto": "Star3"})]
    # las más pesadas primero (Star 5 y 6 miden 4000 px; orden 2; paso 4)
    t.sort(key=lambda q: -(("5" in q[1]["conjunto"] or "6" in q[1]["conjunto"]) * 2 + (q[0] == "barrido")))
    return t


def _ejecutar(q: tuple):
    tipo, args = q
    return tipo, (tarea_verdad(args) if tipo == "verdad" else tarea(args))


def mei_configs(principal: list[dict]) -> dict:
    """MEI por conjunto con ruido y configuración: σ del corte de ruido y ℓ₁₀% medido de la deformada."""
    por = {(f["conjunto"], f["config"], f["imagen"]): f for f in principal}
    out = {}
    for (sid, cfg, im), f in sorted(por.items()):
        if im != "deformada" or (sid, cfg, "ruido") not in por:
            continue
        n = por[(sid, cfg, "ruido")]
        sigma = n["sigma_v"] if f["tipo"] == "desplazamiento" else n["sigma_eyy"]
        out[f"{sid}/{cfg}"] = {
            "conjunto": sid,
            "config": cfg,
            "tipo": f["tipo"],
            "vsg": f["vsg"],
            "sigma": sigma,
            "l10": f["l10_medido"],
            "mei": mei(sigma, f["l10_medido"], f["tipo"]) if math.isfinite(f["l10_medido"]) else math.nan,
        }
    return out


def resumen_barrido(filas: list[dict]) -> dict:
    por = {(f["conjunto"], f["subset"], f["order"], f["imagen"]): f for f in filas}
    out = {}
    for sid in sorted({f["conjunto"] for f in filas}):
        for order in sorted({f["order"] for f in filas}):
            pts = []
            for L in sorted({f["subset"] for f in filas}):
                d, n = por.get((sid, L, order, "deformada")), por.get((sid, L, order, "ruido"))
                if d is None or n is None:
                    continue
                m = (
                    mei(n["sigma_v"], d["l10_medido"], "desplazamiento")
                    if math.isfinite(d["l10_medido"])
                    else None
                )
                pts.append(
                    {
                        "subset": L,
                        "l10": d["l10_medido"],
                        "l10_teo_exacto": d["l10_teo_exacto"],
                        "desviacion": d["desviacion"],
                        "sigma": n["sigma_v"],
                        "mei": m,
                        "validos_corte": d["validos_corte"],
                    }
                )
            out[f"{sid}/o{order}"] = {"puntos": pts, "mei_codigo": mei_codigo([q["mei"] for q in pts])}
    return out


def c8(principal: list[dict], verdad: list[dict], cfg: dict) -> dict:
    """Criterio de T-23: coherencia de ℓ₁₀% con la teoría, válidos en el corte y verdad confirmada."""
    casos = {}
    for f in principal:
        if f["imagen"] != "deformada":
            continue
        ok_val = f["validos_corte"] >= VALIDOS_MIN
        casos[f"{f['conjunto']}/{f['config']}"] = {
            "l10_medido": f["l10_medido"],
            "l10_teo_ajuste": f["l10_teo_ajuste"],
            "desviacion": f["desviacion"],
            "validos_corte": f["validos_corte"],
            "cumple": bool(f["coherente"] and ok_val),
        }
    esperados = {f"{s}/{k}" for s in cfg["conjuntos"] for k in cfg["configs"]}
    faltan = sorted(esperados - set(casos))
    ver = {v["conjunto"]: v["cumple"] for v in verdad}
    falta_verdad = cfg.get("verdad") and set(ver) != {"Star1", "Star3"}
    cumple = bool(casos) and all(v["cumple"] for v in casos.values()) and not faltan and not falta_verdad
    cumple = cumple and all(ver.values())
    return {"casos": casos, "faltan": faltan, "verdad": ver, "cumple": cumple}


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False, out: Path | None = None) -> dict:
    t0 = time.perf_counter()
    commit = rs._git()
    hechos = rs._mapa(_ejecutar, tareas_campana(cfg, out), procesos)
    principal = sorted(
        (f for t, f in hechos if t == "principal"), key=lambda f: (f["conjunto"], f["config"], f["imagen"])
    )
    barrido = sorted(
        (f for t, f in hechos if t == "barrido"),
        key=lambda f: (f["conjunto"], f["order"], f["subset"], f["imagen"]),
    )
    verdad = sorted((f for t, f in hechos if t == "verdad"), key=lambda f: f["conjunto"])
    res = {
        "campana": "E-8",
        "parametros": {
            "configuracion": limpio(cfg),
            "configs": CONFIGS,
            "fila": FILA,
            "umbral": UMBRAL,
            "grado_polinomio": GRADO_POLI,
            "tol_coherencia": TOL_COHERENCIA,
            "validos_min": VALIDOS_MIN,
            "procesos": procesos,
        },
        "filas": principal,
        "verdad": verdad,
        "mei": mei_configs(principal),
        "barrido": resumen_barrido(barrido),
        "filas_barrido": barrido,
        "c8": c8(principal, verdad, cfg),
        "entorno": {
            "commit": commit,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version() if core.HAVE_CORE else None,
            "plataforma": platform.platform(),
            "procesos": procesos,
        },
    }
    res["tiempo_s"] = time.perf_counter() - t0
    if progreso:
        print(f"E-8: {res['tiempo_s']:.0f} s", flush=True)
    return res


def limpio(x):
    """Copia apta para JSON estricto: los flotantes no finitos pasan a ``None``; las tuplas, a listas."""
    if isinstance(x, dict):
        return {k: limpio(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [limpio(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(x) if math.isfinite(x) else None
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


# --- Línea base de R-T3 ----------------------------------------------------------------------------------


def linea_base(res: dict) -> dict:
    return {
        "E-8": limpio(
            {
                "commit": res["entorno"]["commit"],
                "fecha": datetime.date.today().isoformat(),
                "configuracion": "referencia (25/8/7, VSG 73) y fina (21/4/5, VSG 37), orden 1, fila 250",
                "c8": res["c8"]["casos"],
                "verdad": res["c8"]["verdad"],
                "cumple": res["c8"]["cumple"],
                "mei": {k: {q: v[q] for q in ("sigma", "l10", "mei")} for k, v in res["mei"].items()},
                "mei_codigo": {k: v["mei_codigo"] for k, v in res["barrido"].items()},
            }
        )
    }


def guardar_linea_base(path: Path, res: dict) -> dict:
    """Añade E-8 a la línea base sin tocar las demás claves."""
    return rs.escribir_linea_base(path, linea_base(res))


# --- Tablas ----------------------------------------------------------------------------------------------


def _f(x, fmt="{:.1f}"):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "—"
    if isinstance(x, float) and math.isinf(x):
        return "> λmax"
    return fmt.format(x)


def tabla(res: dict) -> str:
    f = [
        "E-8, ℓ₁₀% en la fila 250 (ajuste de orden 12) frente al mismo ajuste sobre la teoría:",
        "",
        (
            "| Conjunto | Config. | Tipo | VSG | ℓ₁₀% medido | ℓ₁₀% teo. (ajuste) | ℓ₁₀% teo. (exacto) | Desv. | "
            "Válidos corte | Cumple |"
        ),
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for q in res["filas"]:
        if q["imagen"] != "deformada":
            continue
        caso = res["c8"]["casos"][f"{q['conjunto']}/{q['config']}"]
        f.append(
            f"| {q['conjunto']} | {q['config']} | {q['tipo']} | {q['vsg']} | {_f(q['l10_medido'])} | "
            f"{_f(q['l10_teo_ajuste'])} | {_f(q['l10_teo_exacto'])} | {_f(q['desviacion'], '{:+.2%}')} | "
            f"{q['validos_corte']:.2%} | {caso['cumple']} |"
        )
    f += ["", "Ruido y MEI (σ en px o en deformación; MEI en px o px²):", ""]
    f += ["| Conjunto | Config. | Tipo | σ | ℓ₁₀% | MEI |", "| --- | --- | --- | --- | --- | --- |"]
    for v in res["mei"].values():
        s = _f(v["sigma"], "{:.4f}") if v["tipo"] == "desplazamiento" else _f(v["sigma"] * 1e6, "{:.0f} µε")
        f.append(
            f"| {v['conjunto']} | {v['config']} | {v['tipo']} | {s} | {_f(v['l10'])} | {_f(v['mei'], '{:.3f}')} |"
        )
    if res["barrido"]:
        f += [
            "",
            "Barrido de subsets (desplazamiento, paso 4): MEI del código = media de los tres menores",
            "",
        ]
        f += [
            "| Conjunto | Orden | Subsets | MEI del código | ℓ₁₀% (L mín → máx) |",
            "| --- | --- | --- | --- | --- |",
        ]
        for k, v in res["barrido"].items():
            p = v["puntos"]
            if not p:
                continue
            f.append(
                f"| {k.split('/')[0]} | {k.split('/o')[1]} | {p[0]['subset']}–{p[-1]['subset']} | "
                f"{_f(v['mei_codigo'], '{:.3f}')} | {_f(p[0]['l10'])} → {_f(p[-1]['l10'])} |"
            )
    if res["verdad"]:
        f += ["", "Verdad (imágenes sin ruido, subset 41, orden 2):", ""]
        for v in res["verdad"]:
            extra = (
                f"máx |y_max − 250| = {v['y_max_max_desv']:.3f} px"
                if v["tipo"] == "desplazamiento"
                else f"máx |pendiente| = {v['pendiente_max']:.1e}"
            )
            f.append(
                f"- {v['conjunto']}: {len(v['columnas'])} columnas, máx |amplitud/teoría − 1| = "
                f"{v['amplitud_rel_max_desv']:.4f}, {extra}; cumple: {v['cumple']}"
            )
    f += ["", f"C-8 (parte de T-23): {res['c8']['cumple']}"]
    if res["c8"]["faltan"]:
        f.append(f"Faltan: {', '.join(res['c8']['faltan'])}")
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e8")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: Star 1, 2 y 3 con la referencia")
    ap.add_argument("--linea-base", action="store_true", help=f"añade E-8 a {LINEA_BASE.name}")
    args = ap.parse_args()
    if not datos.hay_datos():
        sys.exit(f"no hay datos del DIC Challenge en {datos.carpeta_datos()}")
    args.out.mkdir(parents=True, exist_ok=True)
    res = campana(RAPIDA if args.rapido else COMPLETA, procesos=args.procesos, progreso=True, out=args.out)
    (args.out / "resultados.json").write_text(
        json.dumps(limpio(res), indent=1, ensure_ascii=False, allow_nan=False), encoding="utf-8"
    )
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    if args.linea_base:
        if args.rapido:
            print("--linea-base no se aplica con --rapido")
        else:
            guardar_linea_base(LINEA_BASE, res)
            print("línea base:", LINEA_BASE)
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
