"""Campañas E-1 y E-2 (T-19, C-4): ruido estático (R-U1) y sesgo subpíxel (R-U3) en sintéticas.

Configuración de referencia: ``dic2d.correlate`` por defecto (subset 25, paso 8, orden 1, B-spline cúbica), speckle
de 4 px (≈ 50 % oscuro), cámara por defecto (``supersample`` 5, 12 bit, pozo de 10 000 e⁻).

Regla de decisión (D-035, k = 2), con la incertidumbre entre realizaciones independientes (patrón y ruido):

- **Ruido** (E-1): ``σ̂ + 2·u(σ̂) ≤ 0,02 px``. ``σ̂`` = media cuadrática de las σ espaciales de cada par;
  ``u(σ̂)`` = desviación típica de esas σ (``ddof = 1``) / √N.
- **Sesgo** (E-2): ``|b̂| + 2·u(b̂) ≤ 0,01 px`` en cada ``s``. ``b̂`` = media de los sesgos medios de cada
  realización; ``u(b̂)`` = su desviación típica / √N.

E-1: 20 pares estáticos de 512 × 512 px (una irradiancia, dos ``digitize`` con ruido independiente). Información:
ruido ×0,5 y ×2 (pozo de 40 000 y 2500 e⁻, sobre la misma irradiancia), motas de 3 y 5 px (20 pares cada una) y
subsets de 21, 31 y 41 (sobre los pares de referencia); ``sigma_formal``/σ.

E-2: traslaciones ``(s, 0)`` y ``(0, s)``, ``s = 0…1`` px en pasos de 0,05, 10 patrones de 512 px, con ruido y
sin él (``digitize(noise=False)``: cuantizada). Matriz de información con 256 px y solo ``(s, 0)``: cúbica y quíntica
× órdenes 1 y 2 × subsets 15–41 × motas 3–5 px, con ruido; y, sin ruido, cúbica y quíntica × motas 3–5 con orden 1
y subset 25 (para elegir el interpolante por defecto: el más barato que cumple R-U3 con motas de 3 a 5 px).

Uso::

    python validacion/ruido_sesgo.py                  # campañas completas (≈ 20–30 min con 8 procesos)
    python validacion/ruido_sesgo.py --linea-base     # además actualiza validacion/linea_base_etapa2.json
    python validacion/ruido_sesgo.py --rapido         # prueba corta

Resultados en ``salida/e1e2/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate
from richelieu_dic.synthetic import Camera, Translation, dark_fraction, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

RAIZ = Path(__file__).resolve().parents[1]
LINEA_BASE = RAIZ / "validacion" / "linea_base_etapa2.json"
SEMILLA = 2019
LIMITE_RUIDO, OBJETIVO_RUIDO = 0.02, 0.01  # R-U1, px
LIMITE_SESGO, OBJETIVO_SESGO = 0.01, 0.005  # R-U3, px
A7 = 0.011  # px: por encima, C-5 en riesgo (A-7)
REFERENCIA = {"degree": 3, "order": 1, "subset": 25, "diametro": 4.0}
POZOS = {0.5: 40000.0, 1.0: 10000.0, 2.0: 2500.0}  # factor de ruido → full_well (con 12 bit), como E-9
COMPLETA = {
    "e1": {"size": 512, "pares": 20, "diametros_info": (3.0, 5.0), "subsets_info": (21, 31, 41)},
    "e2": {"size": 512, "patrones": 10, "paso": 0.05},
    "matriz": {
        "size": 256,
        "patrones": 10,
        "paso": 0.05,
        "degrees": (3, 5),
        "orders": (1, 2),
        "subsets": (15, 21, 25, 31, 41),
        "diametros": (3.0, 4.0, 5.0),
    },
}
RAPIDA = {
    "e1": {"size": 128, "pares": 3, "diametros_info": (3.0,), "subsets_info": (21,)},
    "e2": {"size": 128, "patrones": 2, "paso": 0.25},
    "matriz": {
        "size": 128,
        "patrones": 2,
        "paso": 0.5,
        "degrees": (3, 5),
        "orders": (1,),
        "subsets": (21, 25),
        "diametros": (4.0,),
    },
}


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


# --- Estadística de D-035 -------------------------------------------------------------------------------


def ruido(sigmas) -> dict:
    """``σ̂`` (media cuadrática de las σ por par) y ``u(σ̂)`` = std(ddof=1)/√N; ``valor`` = ``σ̂ + 2u``."""
    s = np.asarray(sigmas, dtype=np.float64)
    n = s.size
    sig = float(np.sqrt(np.mean(s**2)))
    u = float(np.std(s, ddof=1) / math.sqrt(n)) if n > 1 else math.nan
    return {"sigma": sig, "u": u, "valor": sig + 2.0 * u, "n": n}


def sesgo(bs) -> dict:
    """``b̂`` (media de los sesgos por realización) y ``u(b̂)`` = std(ddof=1)/√N; ``valor`` = ``|b̂| + 2u``."""
    b = np.asarray(bs, dtype=np.float64)
    n = b.size
    m = float(np.mean(b))
    u = float(np.std(b, ddof=1) / math.sqrt(n)) if n > 1 else math.nan
    return {"b": m, "u": u, "valor": abs(m) + 2.0 * u, "n": n}


def cumple_ruido(r: dict, limite: float = LIMITE_RUIDO) -> bool:
    return bool(r["valor"] <= limite)


def cumple_sesgo(r: dict, limite: float = LIMITE_SESGO) -> bool:
    return bool(r["valor"] <= limite)


# --- Realizaciones ---------------------------------------------------------------------------------------


def _patron(size: float, diametro: float, semilla) -> object:
    return generate_speckle((size, size), diametro, rng=np.random.default_rng(semilla))


def par_estatico(irr: np.ndarray, camera: Camera, semilla, subset: int = 25, **kw) -> dict:
    """Un par estático: la misma irradiancia, dos ``digitize`` con ruido independiente; ``correlate``."""
    a = camera.digitize(irr, rng=np.random.default_rng([*semilla, 1]))
    b = camera.digitize(irr, rng=np.random.default_rng([*semilla, 2]))
    r = correlate(a, b, subset=subset, **kw)
    ok = r.status == 0
    su, sv = float(np.std(r.u[ok])), float(np.std(r.v[ok]))
    return {
        "sigma_u": su,
        "sigma_v": sv,
        "media_u": float(np.mean(r.u[ok])),
        "media_v": float(np.mean(r.v[ok])),
        "formal_u": float(np.mean(r.sigma_formal[ok, 0])) / su,
        "formal_v": float(np.mean(r.sigma_formal[ok, 1])) / sv,
        "validos": float(ok.mean()),
        "poi": int(ok.size),
    }


def tarea_e1(args: dict) -> list[dict]:
    """Un patrón de E-1: el par de referencia y sus variantes de información (ruido y subsets)."""
    size, diam, sem = args["size"], args["diametro"], tuple(args["semilla"])
    cam = Camera()
    irr = render_irradiance(_patron(size, diam, sem), None, (size, size), cam)
    filas = []
    for factor in args["pozos"]:
        for subset in args["subsets"] if factor == 1.0 else (REFERENCIA["subset"],):
            f = par_estatico(irr, Camera(full_well=POZOS[factor]), (*sem, int(factor * 10)), subset=subset)
            f.update(diametro=diam, ruido=factor, subset=subset, oscura=float(dark_fraction(irr)))
            filas.append(f)
    return filas


def _imagen(irr, camera, ruidosa, semilla):
    if ruidosa:
        return camera.digitize(irr, rng=np.random.default_rng(semilla))
    return camera.digitize(irr, noise=False)


def tarea_traslacion(args: dict) -> dict:
    """Un patrón de E-2: referencia y deformadas ``(s, 0)`` (y ``(0, s)``), en varias configuraciones.

    ``configs``: lista de ``[degree, order, subset, ruidosa]``. Devuelve, por configuración y eje, listas por ``s``
    del sesgo medio de la componente que se mueve (``b_mov``), de la cruzada (``b_cruz``), de la σ espacial de la que
    se mueve y de la fracción válida.
    """
    size, diam, sem = args["size"], args["diametro"], tuple(args["semilla"])
    cam = Camera()
    pat = _patron(size, diam, sem)
    shape = (size, size)
    irr_ref = render_irradiance(pat, None, shape, cam)
    ruidosas = sorted({bool(c[3]) for c in args["configs"]})
    refs = {rr: _imagen(irr_ref, cam, rr, [*sem, 0, 0]) for rr in ruidosas}
    out = {
        _clave(c): {e: {"b_mov": [], "b_cruz": [], "sigma": [], "validos": []} for e in args["ejes"]}
        for c in args["configs"]
    }
    for ie, eje in enumerate(args["ejes"]):
        for j, s in enumerate(args["s"]):
            d = Translation(s, 0.0) if eje == "x" else Translation(0.0, s)
            irr = render_irradiance(pat, d, shape, cam)
            curs = {rr: _imagen(irr, cam, rr, [*sem, ie + 1, j + 1]) for rr in ruidosas}
            for c in args["configs"]:
                deg, order, subset, rr = c
                r = correlate(refs[bool(rr)], curs[bool(rr)], subset=subset, order=order, degree=deg)
                ok = r.status == 0
                mov, cruz = (r.u, r.v) if eje == "x" else (r.v, r.u)
                o = out[_clave(c)][eje]
                o["b_mov"].append(float(np.mean(mov[ok]) - s))
                o["b_cruz"].append(float(np.mean(cruz[ok])))
                o["sigma"].append(float(np.std(mov[ok])))
                o["validos"].append(float(ok.mean()))
    return out


def _clave(c) -> str:
    deg, order, subset, rr = c
    return f"g{deg}-o{order}-s{subset}-{'ruido' if rr else 'sin'}"


def _mapa(funcion, tareas, procesos):
    if procesos <= 1:
        return [funcion(t) for t in tareas]
    with ProcessPoolExecutor(max_workers=procesos) as ex:
        return list(ex.map(funcion, tareas))


# --- Agregación ------------------------------------------------------------------------------------------


def curva_sesgo(por_patron: list[dict], clave: str, eje: str) -> dict:
    """Agrega las realizaciones: por ``s``, ``sesgo`` (D-035) de la componente móvil y de la cruzada y σ (RMS)."""
    datos = [p[clave][eje] for p in por_patron]
    n_s = len(datos[0]["b_mov"])
    mov = [sesgo([d["b_mov"][j] for d in datos]) for j in range(n_s)]
    cruz = [sesgo([d["b_cruz"][j] for d in datos]) for j in range(n_s)]
    sig = [float(np.sqrt(np.mean([d["sigma"][j] ** 2 for d in datos]))) for j in range(n_s)]
    val = [min(d["validos"][j] for d in datos) for j in range(n_s)]
    peor = max(max(m["valor"] for m in mov), max(c["valor"] for c in cruz))
    return {
        "mov": mov,
        "cruz": cruz,
        "sigma": sig,
        "validos_min": min(val),
        "max_valor": peor,
        "max_b": max(abs(m["b"]) for m in mov),
        "max_sigma": max(sig),
    }


def resumen_e1(filas: list[dict], subsets_info, diametros_info) -> dict:
    def grupo(cond):
        g = [f for f in filas if cond(f)]
        return {
            "u": ruido([f["sigma_u"] for f in g]),
            "v": ruido([f["sigma_v"] for f in g]),
            "media_u": sesgo([f["media_u"] for f in g]),
            "media_v": sesgo([f["media_v"] for f in g]),
            "formal": float(np.mean([0.5 * (f["formal_u"] + f["formal_v"]) for f in g])),
            "validos_min": min(f["validos"] for f in g),
            "oscura": float(np.mean([f["oscura"] for f in g])),
            "poi": g[0]["poi"],
        }

    ref = REFERENCIA
    variantes = {
        "referencia": grupo(
            lambda f: f["diametro"] == ref["diametro"] and f["ruido"] == 1.0 and f["subset"] == ref["subset"]
        )
    }
    for fac in (0.5, 2.0):
        variantes[f"ruido x{fac:g}"] = grupo(
            lambda f, fac=fac: f["diametro"] == ref["diametro"] and f["ruido"] == fac
        )
    for d in diametros_info:
        variantes[f"mota {d:g} px"] = grupo(
            lambda f, d=d: f["diametro"] == d and f["subset"] == ref["subset"]
        )
    for s in subsets_info:
        variantes[f"subset {s}"] = grupo(lambda f, s=s: f["diametro"] == ref["diametro"] and f["subset"] == s)
    r = variantes["referencia"]
    peor = max(r["u"]["valor"], r["v"]["valor"])
    return {
        "variantes": variantes,
        "valor": peor,
        "cumple": cumple_ruido(r["u"]) and cumple_ruido(r["v"]),
        "cumple_objetivo": cumple_ruido(r["u"], OBJETIVO_RUIDO) and cumple_ruido(r["v"], OBJETIVO_RUIDO),
        "aviso_a7": bool(max(r["u"]["sigma"], r["v"]["sigma"]) > A7),
        "validos_100": r["validos_min"] == 1.0,
    }


# --- Campañas --------------------------------------------------------------------------------------------


def campana_e1(cfg: dict, procesos: int) -> dict:
    tareas = []
    for i in range(cfg["pares"]):
        tareas.append(
            {
                "size": cfg["size"],
                "diametro": REFERENCIA["diametro"],
                "semilla": [SEMILLA, 1, 40, i],
                "pozos": (1.0, 0.5, 2.0),
                "subsets": (REFERENCIA["subset"], *cfg["subsets_info"]),
            }
        )
        for d in cfg["diametros_info"]:
            tareas.append(
                {
                    "size": cfg["size"],
                    "diametro": d,
                    "semilla": [SEMILLA, 1, int(d * 10), i],
                    "pozos": (1.0,),
                    "subsets": (REFERENCIA["subset"],),
                }
            )
    filas = [f for fs in _mapa(tarea_e1, tareas, procesos) for f in fs]
    return {"filas": filas, "resumen": resumen_e1(filas, cfg["subsets_info"], cfg["diametros_info"])}


def _s(paso: float) -> list[float]:
    return [float(v) for v in np.round(np.arange(0.0, 1.0 + paso / 2, paso), 10)]


def campana_e2(cfg: dict, procesos: int) -> dict:
    s = _s(cfg["paso"])
    ref = REFERENCIA
    configs = [
        [ref["degree"], ref["order"], ref["subset"], True],
        [ref["degree"], ref["order"], ref["subset"], False],
    ]
    tareas = [
        {
            "size": cfg["size"],
            "diametro": ref["diametro"],
            "semilla": [SEMILLA, 2, 40, i],
            "s": s,
            "ejes": ("x", "y"),
            "configs": configs,
        }
        for i in range(cfg["patrones"])
    ]
    por_patron = _mapa(tarea_traslacion, tareas, procesos)
    curvas = {}
    for c in configs:
        k = _clave(c)
        curvas[k] = {e: curva_sesgo(por_patron, k, e) for e in ("x", "y")}
    peor = max(curvas[k][e]["max_valor"] for k in curvas for e in ("x", "y"))
    validos = min(curvas[k][e]["validos_min"] for k in curvas for e in ("x", "y"))
    return {
        "s": s,
        "curvas": curvas,
        "valor": peor,
        "cumple": peor <= LIMITE_SESGO,
        "cumple_objetivo": peor <= OBJETIVO_SESGO,
        "validos_100": validos == 1.0,
        "max_sigma": max(curvas[k][e]["max_sigma"] for k in curvas for e in ("x", "y")),
    }


def campana_matriz(cfg: dict, procesos: int) -> dict:
    s = _s(cfg["paso"])
    con_ruido = [[g, o, sb, True] for g in cfg["degrees"] for o in cfg["orders"] for sb in cfg["subsets"]]
    sin_ruido = [[g, 1, REFERENCIA["subset"], False] for g in cfg["degrees"]]
    configs = con_ruido + sin_ruido
    tareas = [
        {
            "size": cfg["size"],
            "diametro": d,
            "semilla": [SEMILLA, 3, int(d * 10), i],
            "s": s,
            "ejes": ("x",),
            "configs": configs,
        }
        for d in cfg["diametros"]
        for i in range(cfg["patrones"])
    ]
    res = _mapa(tarea_traslacion, tareas, procesos)
    filas = []
    for d in cfg["diametros"]:
        por_patron = [r for t, r in zip(tareas, res, strict=True) if t["diametro"] == d]
        for c in configs:
            cv = curva_sesgo(por_patron, _clave(c), "x")
            filas.append(
                {
                    "diametro": d,
                    "degree": c[0],
                    "order": c[1],
                    "subset": c[2],
                    "ruido": bool(c[3]),
                    "max_valor": cv["max_valor"],
                    "max_b": cv["max_b"],
                    "max_sigma": cv["max_sigma"],
                    "validos_min": cv["validos_min"],
                    "cumple": cv["max_valor"] <= LIMITE_SESGO,
                }
            )
    return {"s": s, "filas": filas, "eleccion": eleccion(filas, cfg["diametros"])}


def eleccion(filas: list[dict], diametros) -> dict:
    """Interpolante por defecto: el de menor grado que cumple R-U3 con todas las motas, orden 1 y subset 25,
    con ruido y sin él. Subset: 25 si cumple con el interpolante elegido; si no, los que cumplen."""
    ref = REFERENCIA

    def ok(g, subset, ruidos=(True, False)):
        sel = [
            f
            for f in filas
            if f["degree"] == g
            and f["order"] == 1
            and f["subset"] == subset
            and f["ruido"] in ruidos
            and f["diametro"] in diametros
        ]
        return bool(sel) and all(f["cumple"] for f in sel)

    grados = sorted({f["degree"] for f in filas})
    elegido = next((g for g in grados if ok(g, ref["subset"])), None)
    subsets = sorted({f["subset"] for f in filas})
    validos = [sb for sb in subsets if elegido is not None and ok(elegido, sb, (True,))]
    return {"degree": elegido, "subset_25_cumple": ref["subset"] in validos, "subsets_que_cumplen": validos}


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False) -> dict:
    t0 = time.perf_counter()
    commit = _git()
    tiempos = {}
    out = {
        "campana": "E-1 y E-2",
        "parametros": {
            "configuracion": cfg,
            "referencia": REFERENCIA,
            "semilla": SEMILLA,
            "pozos": POZOS,
            "limites": {"ruido": LIMITE_RUIDO, "sesgo": LIMITE_SESGO},
            "objetivos": {"ruido": OBJETIVO_RUIDO, "sesgo": OBJETIVO_SESGO},
            "procesos": procesos,
        },
    }
    for nombre, f in (("e1", campana_e1), ("e2", campana_e2), ("matriz", campana_matriz)):
        t = time.perf_counter()
        out[nombre] = f(cfg[nombre], procesos)
        tiempos[nombre] = time.perf_counter() - t
        if progreso:
            print(f"{nombre}: {tiempos[nombre]:.0f} s", flush=True)
    e1, e2 = out["e1"]["resumen"], out["e2"]
    out["c4"] = {
        "ruido": e1["cumple"],
        "sesgo": e2["cumple"],
        "validos_100": e1["validos_100"] and e2["validos_100"],
        "cumple": e1["cumple"] and e2["cumple"] and e1["validos_100"] and e2["validos_100"],
        "objetivo": e1["cumple_objetivo"] and e2["cumple_objetivo"],
        "aviso_a7": e1["aviso_a7"],
    }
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
    """Métricas de la configuración de referencia, con semillas, parámetros y commit."""
    r1 = res["e1"]["resumen"]["variantes"]["referencia"]
    e2 = res["e2"]
    comun = {
        "commit": res["entorno"]["commit"],
        "fecha": datetime.date.today().isoformat(),
        "semilla": SEMILLA,
        "referencia": REFERENCIA,
        "camara": "Camera() por defecto",
    }
    c = res["parametros"]["configuracion"]
    return {
        "E-1": {
            **comun,
            "pares": c["e1"]["pares"],
            "size": c["e1"]["size"],
            "sigma_u": r1["u"],
            "sigma_v": r1["v"],
            "media_u": r1["media_u"],
            "media_v": r1["media_v"],
            "formal_sobre_sigma": r1["formal"],
            "cumple": res["e1"]["resumen"]["cumple"],
        },
        "E-2": {
            **comun,
            "patrones": c["e2"]["patrones"],
            "size": c["e2"]["size"],
            "paso": c["e2"]["paso"],
            "max_valor_px": e2["valor"],
            "por_caso": {
                k: {
                    e: {
                        "max_valor": v[e]["max_valor"],
                        "max_b": v[e]["max_b"],
                        "max_sigma": v[e]["max_sigma"],
                    }
                    for e in v
                }
                for k, v in e2["curvas"].items()
            },
            "cumple": e2["cumple"],
        },
    }


def escribir_linea_base(path: Path, nuevas: dict) -> dict:
    """Actualiza solo las claves de ``nuevas`` en el JSON de ``path`` (lo crea si no existe); escritura atómica."""
    datos = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    datos.update(nuevas)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(datos, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)
    return datos


# --- Tablas ----------------------------------------------------------------------------------------------


def tabla(res: dict) -> str:
    f = []
    v = res["e1"]["resumen"]["variantes"]
    f += [
        "E-1 (ruido estático):",
        "",
        "| Variante | σ̂_u ± u | σ̂_v ± u | σ̂ + 2u (máx.) | Media u, v | formal/σ | Oscura |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for k, g in v.items():
        f.append(
            f"| {k} | {g['u']['sigma']:.4f} ± {g['u']['u']:.4f} | {g['v']['sigma']:.4f} ± {g['v']['u']:.4f} | "
            f"{max(g['u']['valor'], g['v']['valor']):.4f} | {g['media_u']['b']:+.5f}, {g['media_v']['b']:+.5f} | "
            f"{g['formal']:.2f} | {g['oscura']:.2f} |"
        )
    e2 = res["e2"]
    f += [
        "",
        "E-2 (sesgo subpíxel, referencia; |b̂| + 2u de la componente móvil):",
        "",
        "| s (px) | x con ruido | y con ruido | x sin ruido | y sin ruido | σ x con ruido |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    kr = _clave([REFERENCIA["degree"], REFERENCIA["order"], REFERENCIA["subset"], True])
    ks = _clave([REFERENCIA["degree"], REFERENCIA["order"], REFERENCIA["subset"], False])
    for j, s in enumerate(e2["s"]):
        c = e2["curvas"]
        f.append(
            f"| {s:.2f} | {c[kr]['x']['mov'][j]['b']:+.5f} ± {c[kr]['x']['mov'][j]['u']:.5f} | "
            f"{c[kr]['y']['mov'][j]['b']:+.5f} ± {c[kr]['y']['mov'][j]['u']:.5f} | "
            f"{c[ks]['x']['mov'][j]['b']:+.5f} ± {c[ks]['x']['mov'][j]['u']:.5f} | "
            f"{c[ks]['y']['mov'][j]['b']:+.5f} ± {c[ks]['y']['mov'][j]['u']:.5f} | {c[kr]['x']['sigma'][j]:.4f} |"
        )
    f += [
        "",
        f"máx. |b̂| + 2u (las dos componentes): {e2['valor']:.5f} px",
        "",
        "Matriz (256 px, (s, 0)): máx. |b̂| + 2u por configuración",
        "",
        "| Mota | Grado | Orden | Subset | Ruido | máx. |b̂| + 2u | máx. |b̂| | máx. σ | Cumple |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in res["matriz"]["filas"]:
        f.append(
            f"| {r['diametro']:g} | {r['degree']} | {r['order']} | {r['subset']} | {'sí' if r['ruido'] else 'no'} | "
            f"{r['max_valor']:.5f} | {r['max_b']:.5f} | {r['max_sigma']:.4f} | {'sí' if r['cumple'] else 'no'} |"
        )
    f += ["", f"Elección: {res['matriz']['eleccion']}", f"C-4: {res['c4']}"]
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e1e2")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 128 px, pocas realizaciones")
    ap.add_argument("--linea-base", action="store_true", help=f"actualiza E-1 y E-2 en {LINEA_BASE.name}")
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
            escribir_linea_base(LINEA_BASE, linea_base(res))
            print("línea base:", LINEA_BASE)
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
