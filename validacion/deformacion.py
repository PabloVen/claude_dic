"""Campañas E-3, E-4 y E-5 (T-20, C-5): ruido de deformación y deformaciones conocidas en sintéticas.

Gradiente por ajuste de plano (``dic2d.strain.plane_fit_gradient_ref``, D-051) sobre ``dic2d.correlate``; cámara
por defecto y speckle de 4 px. Regla de decisión de D-035 (k = 2), con la incertidumbre entre realizaciones
independientes (las funciones ``ruido`` y ``sesgo`` de ``ruido_sesgo.py``).

- **E-3 (R-E1, R-E2):** los 20 pares estáticos de E-1 (mismas semillas). Configuraciones estándar (subset 25,
  paso 8, ventana 7 × 7: VSG 73 px) y fina (21, 4, 5 × 5: VSG 37 px). Criterio: ``σ̂ + 2u ≤ 200 µε`` (estándar) y
  ``≤ 500 µε`` (fina) en εxx, εyy y en el cizallamiento **tensorial** εxy = ½(∂u/∂Y + ∂v/∂X) (D-054); el
  ingenieril γ = 2·εxy se informa.
- **E-4:** afines homogéneas ``exx`` = 0,05–5 %, ``eyy = −0,33·exx``, rotación 0–10° alrededor del centro; órdenes 1
  y 2; 10 patrones de 512 px con ruido. Criterio en cada caso: ``|b̂| + 2u ≤ 100 µε`` en las cuatro componentes de
  ``H − H_verdad`` (ajuste de plano estándar) y ``≤ 0,01 px`` en el desplazamiento.
- **E-5:** ``Quadratic`` con primeras derivadas nulas y segundas ``k·(1, −0,5, 0,7, −1, 0,4, −0,6)``; 256 px, con
  ruido y sin él. Criterio: el orden 2 cumple los límites de E-4. El orden 1 se informa, con su sesgo frente a la
  teoría ``½(uxx + uyy)·(N² − 1)/12`` (media del campo en el subset de N × N px).
- **Convergencia** (información): estiramiento isótropo y anisótropo en x de 2,5 a 20 % en una sola correlación;
  % de POI observables (como en E-13) con estado 0 y error ≤ 0,1 px; el mayor estiramiento con ≥ 99 %.

Uso::

    python validacion/deformacion.py                  # campañas completas (≈ 10–15 min con 8 procesos)
    python validacion/deformacion.py --linea-base     # además añade E-3, E-4 y E-5 a linea_base_etapa2.json
    python validacion/deformacion.py --rapido         # prueba corta

Resultados en ``salida/e3e5/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate
from richelieu_dic.dic2d.strain import plane_fit_gradient_ref
from richelieu_dic.synthetic import Affine, Camera, Quadratic
from richelieu_dic.synthetic.render import ground_truth, render_irradiance

try:
    from validacion import movimiento_rigido as mr
    from validacion import ruido_sesgo as rs
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import movimiento_rigido as mr
    import ruido_sesgo as rs

RAIZ = rs.RAIZ
LINEA_BASE = rs.LINEA_BASE
SEMILLA = rs.SEMILLA
DIAMETRO = 4.0
# (subset, paso, ventana) → límite y objetivo de ruido de deformación (µε): R-E1 y R-E2
CONFIGS_E3 = {"estandar": (25, 8, 7), "fina": (21, 4, 5)}
LIMITES_E3 = {"estandar": (200.0, 100.0), "fina": (500.0, 300.0)}
LIMITE_H = 100.0  # µε, sesgo del gradiente (C-5, D-035)
LIMITE_U = 0.01  # px, sesgo del desplazamiento (R-U3)
UMBRAL_CONV = 0.99
ERROR_CONV = 0.1  # px: POI válido en la convergencia (como E-13)
D2 = (1.0, -0.5, 0.7, -1.0, 0.4, -0.6)  # (uxx, uyy, vxx, vyy, uxy, vxy) / k
COMPONENTES = ("exx", "eyy", "exy", "gamma")
COMPLETA = {
    "e3": {"size": 512, "pares": 20},
    "e4": {
        "size": 512,
        "patrones": 10,
        "exx": (0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05),
        "grados": (0.0, 1.0, 2.0, 5.0, 10.0),
        "orders": (1, 2),
    },
    "e5": {"size": 256, "patrones": 10, "k": (1e-5, 1e-4, 3e-4, 1e-3), "orders": (1, 2)},
    "conv": {
        "size": 512,
        "patrones": 3,
        "e": (0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.2),
        "familias": ("iso", "aniso"),
        "orders": (1, 2),
    },
}
RAPIDA = {
    "e3": {"size": 128, "pares": 2},
    "e4": {"size": 128, "patrones": 2, "exx": (0.005, 0.05), "grados": (0.0, 10.0), "orders": (1, 2)},
    "e5": {"size": 128, "patrones": 2, "k": (1e-4, 1e-3), "orders": (1, 2)},
    "conv": {"size": 128, "patrones": 1, "e": (0.05, 0.2), "familias": ("iso",), "orders": (1,)},
}


# --- Piezas ----------------------------------------------------------------------------------------------


def componentes(H) -> dict[str, np.ndarray]:
    """εxx = H₀₀, εyy = H₁₁, εxy = ½(H₀₁ + H₁₀) (tensorial, D-054) y γ = H₀₁ + H₁₀ (ingenieril)."""
    H = np.asarray(H, dtype=np.float64)
    g = H[..., 0, 1] + H[..., 1, 0]
    return {"exx": H[..., 0, 0], "eyy": H[..., 1, 1], "exy": 0.5 * g, "gamma": g}


def formula_etapa0(sigma_u: float, paso: int, ventana: int) -> float:
    """Ruido de la pendiente de un plano en n × n puntos independientes (Etapa 0): σ_u / (s·√(n²(n²−1)/12))."""
    n = ventana
    return sigma_u / (paso * math.sqrt(n * n * (n * n - 1) / 12.0))


def sesgo_teorico_orden1(k: float, subset: int) -> tuple[float, float]:
    """Sesgo del orden 1 ante el campo cuadrático de E-5: la media del campo en el subset, ``½(f_xx + f_yy)·m₂``
    con ``m₂ = (N² − 1)/12`` (segundo momento de los píxeles del subset de N × N)."""
    m2 = (subset * subset - 1) / 12.0
    return 0.5 * k * (D2[0] + D2[1]) * m2, 0.5 * k * (D2[2] + D2[3]) * m2


def mayor_convergente(es, fracciones, umbral: float = UMBRAL_CONV):
    """El mayor estiramiento tal que él y todos los menores convergen en ≥ ``umbral`` (None si ni el primero)."""
    mejor = None
    for e, f in sorted(zip(es, fracciones, strict=True)):
        if f < umbral:
            break
        mejor = e
    return mejor


def _ue(x) -> float:
    return float(x) * 1e6


def _centro(size: int) -> tuple[float, float]:
    return ((size - 1) / 2.0, (size - 1) / 2.0)


def _ref(args: dict):
    size, sem = args["size"], tuple(args["semilla"])
    cam = Camera()
    pat = rs._patron(size, DIAMETRO, sem)
    irr = render_irradiance(pat, None, (size, size), cam)
    return cam, pat, irr


def _errores_H(r, d, ventana: int = 7):
    """Gradiente por ajuste de plano y su error frente a la verdad en los POI válidos."""
    g = plane_fit_gradient_ref(r, ventana)
    gt = ground_truth(d, r.x, r.y)
    dH = (g.H - gt.grad)[g.valid]
    return g, dH


# --- Tareas ----------------------------------------------------------------------------------------------


def tarea_e3(args: dict) -> dict:
    """Un par estático de E-1 (mismas semillas que ``ruido_sesgo.par_estatico``) en las dos configuraciones."""
    cam, _, irr = _ref(args)
    sem = tuple(args["semilla"])
    a = cam.digitize(irr, rng=np.random.default_rng([*sem, 10, 1]))
    b = cam.digitize(irr, rng=np.random.default_rng([*sem, 10, 2]))
    out = {}
    for nombre, (subset, paso, ventana) in CONFIGS_E3.items():
        r = correlate(a, b, subset=subset, step=paso)
        ok = r.status == 0
        g = plane_fit_gradient_ref(r, ventana)
        c = componentes(g.H[g.valid])
        out[nombre] = {
            **{f"sigma_{k}": _ue(np.std(v)) for k, v in c.items()},
            "sigma_u": float(np.std(r.u[ok])),
            "sigma_v": float(np.std(r.v[ok])),
            "validos": float(ok.mean()),
            "puntos": int(g.valid.sum()),
            "vsg": int(g.vsg_px),
        }
    return out


def tarea_e4(args: dict) -> list[dict]:
    """Un patrón y una rotación de E-4: sus estiramientos con los órdenes pedidos."""
    cam, pat, irr = _ref(args)
    size, sem = args["size"], tuple(args["semilla"])
    shape = (size, size)
    ref = cam.digitize(irr, rng=np.random.default_rng([*sem, 0, 0]))
    filas = []
    for j, exx in zip(args["indices"], args["exx"], strict=True):
        d = Affine.from_strain(
            exx=exx, eyy=-0.33 * exx, rotation=math.radians(args["grados"]), center=_centro(size)
        )
        cur = cam.digitize(render_irradiance(pat, d, shape, cam), rng=np.random.default_rng([*sem, 1, j]))
        obs = None
        for order in args["orders"]:
            r = correlate(ref, cur, order=order)
            ok = r.status == 0
            if obs is None:
                obs = mr.observables(d, r, shape)
            gt = ground_truth(d, r.x, r.y)
            g, dH = _errores_H(r, d)
            filas.append(
                {
                    "exx": exx,
                    "grados": args["grados"],
                    "order": order,
                    "b_H": [_ue(v) for v in dH.reshape(-1, 4).mean(axis=0)],
                    "s_H": [_ue(v) for v in dH.reshape(-1, 4).std(axis=0)],
                    "b_u": float(np.mean((r.u - gt.u)[ok])),
                    "b_v": float(np.mean((r.v - gt.v)[ok])),
                    "s_u": float(np.std((r.u - gt.u)[ok])),
                    "validos_obs": float(ok[obs].mean()),
                    "puntos": int(g.valid.sum()),
                    "vsg": int(g.vsg_px),
                }
            )
    return filas


def cuadratica(k: float, size: int) -> Quadratic:
    p = np.zeros(12)
    p[6:12] = [k * c for c in D2]
    return Quadratic(p, _centro(size))


def tarea_e5(args: dict) -> list[dict]:
    """Un patrón de E-5: cada ``k``, con ruido y sin él, con los órdenes pedidos."""
    cam, pat, irr = _ref(args)
    size, sem = args["size"], tuple(args["semilla"])
    shape = (size, size)
    refs = {rr: rs._imagen(irr, cam, rr, [*sem, 0, 0]) for rr in (True, False)}
    filas = []
    for j, k in enumerate(args["k"]):
        d = cuadratica(k, size)
        irr_d = render_irradiance(pat, d, shape, cam)
        for rr in (True, False):
            cur = rs._imagen(irr_d, cam, rr, [*sem, 1, j])
            for order in args["orders"]:
                r = correlate(refs[rr], cur, order=order)
                ok = r.status == 0
                gt = ground_truth(d, r.x, r.y)
                g, dH = _errores_H(r, d)
                eu = np.where(ok, r.u - gt.u, np.nan)
                ev = np.where(ok, r.v - gt.v, np.nan)
                filas.append(
                    {
                        "k": k,
                        "ruido": rr,
                        "order": order,
                        "b_H": [_ue(v) for v in dH.reshape(-1, 4).mean(axis=0)],
                        "s_H": [_ue(v) for v in dH.reshape(-1, 4).std(axis=0)],
                        "b_u": float(np.nanmean(eu)),
                        "b_v": float(np.nanmean(ev)),
                        "poi_u": [None if math.isnan(x) else float(x) for x in eu],
                        "poi_v": [None if math.isnan(x) else float(x) for x in ev],
                        "d2": [float(x) for x in np.mean(r.p[ok, 6:12], axis=0)] if order == 2 else None,
                        "validos": float(ok.mean()),
                        "vsg": int(g.vsg_px),
                        "subset": int(r.parameters["subset"]),
                    }
                )
    return filas


def deformacion_conv(familia: str, e: float, size: int) -> Affine:
    eyy = e if familia == "iso" else 0.0
    return Affine.from_strain(exx=e, eyy=eyy, center=_centro(size))


def tarea_conv(args: dict) -> list[dict]:
    """Un patrón y una familia de la convergencia: cada estiramiento en una sola llamada a ``correlate``."""
    cam, pat, irr = _ref(args)
    size, sem = args["size"], tuple(args["semilla"])
    shape = (size, size)
    ref = cam.digitize(irr, rng=np.random.default_rng([*sem, 0, 0]))
    filas = []
    for j, e in zip(args["indices"], args["e"], strict=True):
        d = deformacion_conv(args["familia"], e, size)
        cur = cam.digitize(render_irradiance(pat, d, shape, cam), rng=np.random.default_rng([*sem, 1, j]))
        for order in args["orders"]:
            r = correlate(ref, cur, order=order)
            obs = mr.observables(d, r, shape)
            u, v = d.displacement(r.x, r.y)
            bien = (r.status == 0) & (np.hypot(r.u - u, r.v - v) <= ERROR_CONV)
            filas.append(
                {
                    "familia": args["familia"],
                    "e": e,
                    "order": order,
                    "observables": int(obs.sum()),
                    "validos": int(bien[obs].sum()),
                }
            )
    return filas


# --- Agregación ------------------------------------------------------------------------------------------


def resumen_e3(por_par: list[dict]) -> dict:
    out = {}
    for nombre, (_subset, paso, ventana) in CONFIGS_E3.items():
        lim, obj = LIMITES_E3[nombre]
        filas = [p[nombre] for p in por_par]
        comps = {c: rs.ruido([f[f"sigma_{c}"] for f in filas]) for c in COMPONENTES}
        su = rs.ruido([f["sigma_u"] for f in filas])
        criterio = ("exx", "eyy", "exy")  # D-054: cizallamiento tensorial; γ se informa
        valor = max(comps[c]["valor"] for c in criterio)
        out[nombre] = {
            "componentes": comps,
            "sigma_u": su,
            "formula_etapa0_ue": _ue(formula_etapa0(su["sigma"], paso, ventana)),
            "valor_ue": valor,
            "limite_ue": lim,
            "objetivo_ue": obj,
            "cumple": valor <= lim,
            "cumple_objetivo": valor <= obj,
            "vsg": filas[0]["vsg"],
            "validos_min": min(f["validos"] for f in filas),
            "puntos": filas[0]["puntos"],
        }
    return out


def _caso(filas: list[dict]) -> dict:
    """Agrega las realizaciones de un caso (D-035): sesgo de las 4 componentes de H y del desplazamiento."""
    bH = [rs.sesgo([f["b_H"][i] for f in filas]) for i in range(4)]
    bu, bv = rs.sesgo([f["b_u"] for f in filas]), rs.sesgo([f["b_v"] for f in filas])
    vH = max(b["valor"] for b in bH)
    vU = max(bu["valor"], bv["valor"])
    return {
        "b_H": bH,
        "b_u": bu,
        "b_v": bv,
        "s_H": [float(np.sqrt(np.mean([f["s_H"][i] ** 2 for f in filas]))) for i in range(4)],
        "valor_H_ue": vH,
        "valor_u_px": vU,
        "cumple": vH <= LIMITE_H and vU <= LIMITE_U,
        "vsg": filas[0]["vsg"],
    }


def resumen_e4(filas: list[dict], cfg: dict) -> dict:
    casos = []
    for order in cfg["orders"]:
        for grados in cfg["grados"]:
            for exx in cfg["exx"]:
                sel = [f for f in filas if f["order"] == order and f["grados"] == grados and f["exx"] == exx]
                c = _caso(sel)
                c.update(
                    order=order,
                    grados=grados,
                    exx=exx,
                    validos_obs_min=min(f["validos_obs"] for f in sel),
                    s_u=float(np.sqrt(np.mean([f["s_u"] ** 2 for f in sel]))),
                )
                casos.append(c)
    return {
        "casos": casos,
        "max_H_ue": max(c["valor_H_ue"] for c in casos),
        "max_u_px": max(c["valor_u_px"] for c in casos),
        "cumple": all(c["cumple"] for c in casos),
        "s_H_por_orden": {
            str(o): float(np.mean([np.mean(c["s_H"]) for c in casos if c["order"] == o]))
            for o in cfg["orders"]
        },
    }


def resumen_e5(filas: list[dict], cfg: dict) -> dict:
    casos = []
    for order in cfg["orders"]:
        for rr in (True, False):
            for k in cfg["k"]:
                sel = [f for f in filas if f["order"] == order and f["ruido"] == rr and f["k"] == k]
                c = _caso(sel)
                tu, tv = sesgo_teorico_orden1(k, sel[0]["subset"])
                pu = np.array([[np.nan if x is None else x for x in f["poi_u"]] for f in sel])
                pv = np.array([[np.nan if x is None else x for x in f["poi_v"]] for f in sel])
                with np.errstate(all="ignore"):
                    mu, mv = np.nanmean(pu, axis=0), np.nanmean(pv, axis=0)
                c.update(
                    order=order,
                    ruido=rr,
                    k=k,
                    teoria_orden1=[tu, tv],
                    max_poi_px=float(np.nanmax(np.abs(np.concatenate([mu, mv])))),
                    validos_min=min(f["validos"] for f in sel),
                )
                if order == 2:
                    d2 = np.mean([f["d2"] for f in sel], axis=0)
                    c["d2_relativo"] = [float(x / (k * t)) for x, t in zip(d2, D2, strict=True)]
                casos.append(c)
    orden2 = [c for c in casos if c["order"] == 2]
    return {
        "casos": casos,
        "cumple_orden2": bool(orden2) and all(c["cumple"] for c in orden2),
        "max_H_ue_orden2": max((c["valor_H_ue"] for c in orden2), default=math.nan),
        "max_u_px_orden2": max((c["valor_u_px"] for c in orden2), default=math.nan),
    }


def resumen_conv(filas: list[dict], cfg: dict) -> dict:
    out = {}
    for fam in cfg["familias"]:
        for order in cfg["orders"]:
            frac = []
            for e in cfg["e"]:
                sel = [f for f in filas if f["familia"] == fam and f["order"] == order and f["e"] == e]
                obs = sum(f["observables"] for f in sel)
                frac.append(sum(f["validos"] for f in sel) / obs if obs else 0.0)
            out[f"{fam}-o{order}"] = {
                "e": list(cfg["e"]),
                "fraccion": frac,
                "mayor_99": mayor_convergente(cfg["e"], frac),
            }
    return out


# --- Campañas --------------------------------------------------------------------------------------------


def campana_e3(cfg: dict, procesos: int) -> dict:
    tareas = [{"size": cfg["size"], "semilla": [SEMILLA, 1, 40, i]} for i in range(cfg["pares"])]
    por_par = rs._mapa(tarea_e3, tareas, procesos)
    return {"por_par": por_par, "resumen": resumen_e3(por_par)}


def campana_e4(cfg: dict, procesos: int) -> dict:
    n = len(cfg["exx"])
    tareas = [
        {
            "size": cfg["size"],
            "semilla": [SEMILLA, 4, 40, i],
            "grados": g,
            "exx": list(cfg["exx"]),
            "indices": [ig * n + j for j in range(n)],
            "orders": list(cfg["orders"]),
        }
        for i in range(cfg["patrones"])
        for ig, g in enumerate(cfg["grados"])
    ]
    filas = [f for fs in rs._mapa(tarea_e4, tareas, procesos) for f in fs]
    return {"filas": filas, "resumen": resumen_e4(filas, cfg)}


def campana_e5(cfg: dict, procesos: int) -> dict:
    tareas = [
        {
            "size": cfg["size"],
            "semilla": [SEMILLA, 5, 40, i],
            "k": list(cfg["k"]),
            "orders": list(cfg["orders"]),
        }
        for i in range(cfg["patrones"])
    ]
    filas = [f for fs in rs._mapa(tarea_e5, tareas, procesos) for f in fs]
    ligeras = [{k: v for k, v in f.items() if k not in ("poi_u", "poi_v")} for f in filas]
    return {"filas": ligeras, "resumen": resumen_e5(filas, cfg)}


def campana_conv(cfg: dict, procesos: int) -> dict:
    n = len(cfg["e"])
    tareas = [
        {
            "size": cfg["size"],
            "semilla": [SEMILLA, 6, 40, i],
            "familia": fam,
            "e": list(cfg["e"]),
            "indices": [jf * n + j for j in range(n)],
            "orders": list(cfg["orders"]),
        }
        for i in range(cfg["patrones"])
        for jf, fam in enumerate(cfg["familias"])
    ]
    filas = [f for fs in rs._mapa(tarea_conv, tareas, procesos) for f in fs]
    return {"filas": filas, "resumen": resumen_conv(filas, cfg)}


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False) -> dict:
    t0 = time.perf_counter()
    commit = rs._git()
    tiempos = {}
    out = {
        "campana": "E-3, E-4 y E-5",
        "parametros": {
            "configuracion": cfg,
            "configs_e3": CONFIGS_E3,
            "limites_e3_ue": LIMITES_E3,
            "limite_H_ue": LIMITE_H,
            "limite_u_px": LIMITE_U,
            "semilla": SEMILLA,
            "diametro": DIAMETRO,
            "segundas_derivadas": D2,
            "procesos": procesos,
        },
    }
    for nombre, f in (("e3", campana_e3), ("e4", campana_e4), ("e5", campana_e5), ("conv", campana_conv)):
        t = time.perf_counter()
        out[nombre] = f(cfg[nombre], procesos)
        tiempos[nombre] = time.perf_counter() - t
        if progreso:
            print(f"{nombre}: {tiempos[nombre]:.0f} s", flush=True)
    e3 = out["e3"]["resumen"]
    out["c5"] = {
        "ruido_estandar": e3["estandar"]["cumple"],
        "ruido_fina": e3["fina"]["cumple"],
        "sesgo_e4": out["e4"]["resumen"]["cumple"],
        "e5_orden2": out["e5"]["resumen"]["cumple_orden2"],
        "vsg": [e3["estandar"]["vsg"], e3["fina"]["vsg"]],
    }
    out["c5"]["cumple"] = all(v for k, v in out["c5"].items() if k != "vsg")
    out["entorno"] = {
        "commit": commit,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "core": core._core.version() if core.HAVE_CORE else None,
        "plataforma": platform.platform(),
        "procesos": procesos,
    }
    out["tiempos_s"] = tiempos
    out["tiempo_s"] = time.perf_counter() - t0
    return out


# --- Línea base de R-T3 ----------------------------------------------------------------------------------


def linea_base(res: dict) -> dict:
    comun = {
        "commit": res["entorno"]["commit"],
        "fecha": datetime.date.today().isoformat(),
        "semilla": SEMILLA,
        "camara": "Camera() por defecto",
        "diametro": DIAMETRO,
    }
    c = res["parametros"]["configuracion"]
    e3, e4, e5 = res["e3"]["resumen"], res["e4"]["resumen"], res["e5"]["resumen"]
    return {
        "E-3": {
            **comun,
            "pares": c["e3"]["pares"],
            "size": c["e3"]["size"],
            **{
                n: {
                    "subset_paso_ventana": list(CONFIGS_E3[n]),
                    "vsg": e3[n]["vsg"],
                    "sigma_ue": {k: v["sigma"] for k, v in e3[n]["componentes"].items()},
                    "valor_ue": e3[n]["valor_ue"],
                    "cumple": e3[n]["cumple"],
                }
                for n in CONFIGS_E3
            },
        },
        "E-4": {
            **comun,
            "patrones": c["e4"]["patrones"],
            "size": c["e4"]["size"],
            "max_H_ue": e4["max_H_ue"],
            "max_u_px": e4["max_u_px"],
            "s_H_ue_por_orden": e4["s_H_por_orden"],
            "cumple": e4["cumple"],
        },
        "E-5": {
            **comun,
            "patrones": c["e5"]["patrones"],
            "size": c["e5"]["size"],
            "k": list(c["e5"]["k"]),
            "max_H_ue_orden2": e5["max_H_ue_orden2"],
            "max_u_px_orden2": e5["max_u_px_orden2"],
            "cumple_orden2": e5["cumple_orden2"],
        },
    }


def guardar_linea_base(path: Path, res: dict) -> dict:
    """Añade E-3, E-4 y E-5 a la línea base sin tocar las demás claves (E-1, E-2)."""
    return rs.escribir_linea_base(path, linea_base(res))


# --- Tablas ----------------------------------------------------------------------------------------------


def tabla(res: dict) -> str:
    f = ["E-3 (ruido de deformación, µε; criterio en εxx, εyy y εxy, D-054):", ""]
    f += [
        "| Config. | VSG | εxx | εyy | εxy | γ | σ̂ + 2u (máx.) | Límite (objetivo) | Etapa 0 | σ_u (px) |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for n, r in res["e3"]["resumen"].items():
        c = r["componentes"]
        f.append(
            f"| {n} {CONFIGS_E3[n]} | {r['vsg']} | "
            + " | ".join(f"{c[k]['sigma']:.0f} ± {c[k]['u']:.0f}" for k in COMPONENTES)
            + f" | {r['valor_ue']:.0f} | {r['limite_ue']:.0f} ({r['objetivo_ue']:.0f}) | "
            f"{r['formula_etapa0_ue']:.0f} | {r['sigma_u']['sigma']:.4f} |"
        )
    e4 = res["e4"]["resumen"]
    f += [
        "",
        "E-4 (afines; |b̂| + 2u, máx. de las 4 componentes de H en µε y de u, v en px; σ de H por POI):",
        "",
        "| Orden | Rot. (°) | exx | H (µε) | u, v (px) | σ H (µε) | Válidos obs. | Cumple |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for c in e4["casos"]:
        f.append(
            f"| {c['order']} | {c['grados']:g} | {100 * c['exx']:g} % | {c['valor_H_ue']:.1f} | "
            f"{c['valor_u_px']:.5f} | {np.mean(c['s_H']):.0f} | {100 * c['validos_obs_min']:.2f} % | "
            f"{'sí' if c['cumple'] else 'no'} |"
        )
    f += ["", f"máx. H {e4['max_H_ue']:.1f} µε · máx. u {e4['max_u_px']:.5f} px · cumple {e4['cumple']}"]
    e5 = res["e5"]["resumen"]
    f += [
        "",
        "E-5 (cuadrático; b̂ de u y v en px, |b̂| + 2u; teoría del orden 1; máx. por POI sin ruido):",
        "",
        (
            "| Orden | Ruido | k | b̂ u | b̂ v | Teoría o1 (u, v) | u, v (px) | H (µε) | máx. POI | 2ª der. / verdad | "
            "Cumple |"
        ),
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for c in e5["casos"]:
        d2 = ", ".join(f"{x:.3f}" for x in c["d2_relativo"]) if "d2_relativo" in c else "—"
        f.append(
            f"| {c['order']} | {'sí' if c['ruido'] else 'no'} | {c['k']:g} | {c['b_u']['b']:+.5f} | "
            f"{c['b_v']['b']:+.5f} | {c['teoria_orden1'][0]:+.5f}, {c['teoria_orden1'][1]:+.5f} | "
            f"{c['valor_u_px']:.5f} | {c['valor_H_ue']:.1f} | {c['max_poi_px']:.4f} | {d2} | "
            f"{'sí' if c['cumple'] else 'no'} |"
        )
    f += ["", "Convergencia (% de POI observables válidos):", ""]
    for k, v in res["conv"]["resumen"].items():
        fr = ", ".join(f"{100 * e:g} %: {100 * x:.2f}" for e, x in zip(v["e"], v["fraccion"], strict=True))
        f.append(f"- {k}: {fr}; mayor con ≥ 99 %: {v['mayor_99']}")
    f += ["", f"C-5: {res['c5']}"]
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e3e5")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 128 px, pocas realizaciones")
    ap.add_argument("--linea-base", action="store_true", help=f"añade E-3, E-4 y E-5 a {LINEA_BASE.name}")
    args = ap.parse_args()
    res = campana(RAPIDA if args.rapido else COMPLETA, procesos=args.procesos, progreso=True)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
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
