"""Campaña E-7 (T-22, C-7): DIC Challenge 2D 1.0.

Todos los conjuntos del catálogo de ``datos.py`` se procesan con la **misma configuración**, sin ajustes por
conjunto: ``correlate`` con sus valores por defecto (subset 25, paso 8, orden 1, cúbica, ``zncc_min`` 0,8,
``tol`` 1e-4, ``max_iter`` 35), semillas automáticas, imágenes en ``float64`` sin reescalar (D-031) y, solo en la
muestra 16, su ROI fija (``Conjunto.roi_columnas``, D-056). Las muestras 14 y 15 se procesan además con la
configuración de las pautas del artículo de 2018 (resultados cada 5 px: paso 5, rejilla en los múltiplos de 5 px) y
sus cortes se calculan como en los scripts de MATLAB de los autores. Las muestras 2 y 4 (MIG/σ muy por debajo del
umbral de R-S5) se repiten, como información, con subsets de 41 y 61 px. La 13 se procesa en serie (``initial`` =
resultado anterior); de la 12 y la 13 se guardan mapas y cortes.

Criterio de C-7 en la lista cerrada (muestras 3, 6 y 16; D-031 y D-056), en u y en v:

- R-U1: ``σ̂ + 2u(σ̂) ≤ 0,02`` px. Muestras 3 y 6: ``σ̂`` = media cuadrática de la σ espacial del error de cada
  imagen y ``u`` = std(ddof=1)/√N (D-035). Muestra 16 (método del artículo, A.8): solo el primer paso (0,1 px),
  antes de que domine la distorsión del objetivo, con ``u = σ/√(2(N_ind − 1))``.
- R-U3: en cada imagen, ``|b_k| + 2u(b_k) ≤ 0,01`` px, con ``b_k`` el error medio,
  ``u(b_k) = √(σ_ruido²/N_ind + u_verdad²)``, ``σ_ruido`` la σ de ruido del conjunto (la de R-U1: no la σ espacial
  de cada imagen, que en la muestra 16 incluye la distorsión del objetivo, sistemática y ya presente en ``b_k``),
  ``N_ind = n_válidos·(paso/subset)²`` (subsets que no se solapan) y ``u_verdad`` = 0,00084 px en la muestra 16
  (encoder) y 0 en las demás. La ``u`` con la σ espacial de cada imagen se guarda como información.
- ≥ 99 % de POI válidos (estado 0) sobre los observables (``movimiento_rigido.observables``, holgura 0,1 px) en
  cada imagen; en la 16, dentro de la ROI.

Uso::

    python validacion/challenge_1.py                  # campaña completa (necesita datasets/)
    python validacion/challenge_1.py --linea-base     # además añade E-7 a linea_base_etapa2.json
    python validacion/challenge_1.py --rapido         # prueba corta (muestras 3, 6, 16 y 14)

Resultados en ``salida/e7/`` (fuera de git): ``resultados.json``, mapas PNG y cortes CSV.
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
from types import SimpleNamespace

import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate, mig

try:
    from validacion import datos
    from validacion import movimiento_rigido as mr
    from validacion import ruido_sesgo as rs
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import datos
    import movimiento_rigido as mr
    import ruido_sesgo as rs

RAIZ = rs.RAIZ
LINEA_BASE = rs.LINEA_BASE
LIMITE_RUIDO = 0.02  # px, R-U1
LIMITE_SESGO = 0.01  # px, R-U3
OBJETIVO_RUIDO = 0.01  # px, objetivo de R-U1
OBJETIVO_SESGO = 0.005  # px, objetivo de R-U3
VALIDOS_MIN = 0.99
HOLGURA = 0.1  # px (D-055)
UMBRAL_MIG = 3.9  # MIG/σ_ruido mínimo de R-S5 (D-052, provisional)
U_VERDAD = {"Sample16": 0.00084}  # px: exactitud del encoder de la mesa
LISTA = ("Sample3", "Sample6", "Sample16")  # lista cerrada de C-7 (D-031)
RUIDO_PRIMER_PASO = ("Sample16",)  # R-U1 con el método del artículo (D-056)
GRADO = 3

CONFIGS = {
    "referencia": {},
    "pautas": {"step": 5},  # resultados cada 5 px (artículo de 2018); la rejilla cae en los múltiplos de 5
    "L41": {"subset": 41},
    "L61": {"subset": 61},
}
COMPLETA = {
    "conjuntos": None,  # todos
    "pautas": ("Sample14", "Sample15"),
    "subsets_info": ("Sample2", "Sample4"),
    "serie": ("Sample13",),
    "mapas": ("Sample12", "Sample13"),
    "imagenes": None,  # todas
}
RAPIDA = {
    "conjuntos": ("Sample3", "Sample6", "Sample16", "Sample14"),
    "pautas": (),
    "subsets_info": (),
    "serie": (),
    "mapas": (),
    "imagenes": {"Sample3": (0, 3), "Sample6": (0, 3), "Sample16": (0, 1), "Sample14": (2,)},
}


# --- Piezas ----------------------------------------------------------------------------------------------


class Verdad2Def:
    """Adapta una verdad de ``datos.py`` (``desplazamiento``) a la interfaz del generador (``displacement``)."""

    def __init__(self, verdad):
        self.verdad = verdad

    def displacement(self, X, Y):
        return self.verdad.desplazamiento(X, Y)


def n_independientes(n_validos: int, subset: int, paso: int) -> float:
    """Número de subsets que no se solapan entre ``n_validos`` POI con ``paso`` px: ``n·min(1, (paso/L)²)``."""
    return n_validos * min(1.0, (paso / subset) ** 2)


def sesgo_imagen(e, subset: int, paso: int, u_verdad: float = 0.0) -> dict:
    """Error medio de una imagen y su incertidumbre ``√(σ²/N_ind + u_verdad²)``; ``valor = |b| + 2u``."""
    e = np.asarray(e, dtype=np.float64)
    b, s = float(np.mean(e)), float(np.std(e))
    u = math.sqrt(s**2 / n_independientes(e.size, subset, paso) + u_verdad**2)
    return {"b": b, "u": u, "valor": abs(b) + 2.0 * u}


def sesgo_criterio(b: float, sigma_ruido: float, n_ind: float, u_verdad: float = 0.0) -> dict:
    """R-U3 de C-7 (D-056): ``u(b) = √(σ_ruido²/N_ind + u_verdad²)``, con ``σ_ruido`` la σ de ruido del conjunto."""
    u = math.sqrt(sigma_ruido**2 / n_ind + u_verdad**2)
    return {"b": b, "u": u, "valor": abs(b) + 2.0 * u}


def ruido_una(sigma: float, n_ind: float) -> dict:
    """σ de una sola imagen con ``u = σ/√(2(N_ind − 1))`` (distribución de la desviación típica)."""
    u = sigma / math.sqrt(2.0 * (n_ind - 1.0))
    return {"sigma": sigma, "u": u, "valor": sigma + 2.0 * u, "n": 1}


def _elegibles(r, roi) -> np.ndarray:
    if roi is None:
        return np.ones(r.x.size, dtype=bool)
    return roi[np.rint(r.y).astype(int), np.rint(r.x).astype(int)]


def medir(r, verdad, forma, roi=None, u_verdad: float = 0.0) -> dict:
    """Métricas de un resultado de ``correlate`` frente a la verdad (o solo la fracción válida, sin verdad)."""
    subset, paso = int(r.parameters["subset"]), int(r.parameters["step"])
    eleg = _elegibles(r, roi)
    ok = (r.status == 0) & eleg
    st = np.bincount(r.status[eleg].astype(int), minlength=8)
    out = {
        "n_poi": int(eleg.sum()),
        "estados": st.tolist(),
        "validos_todos": float(ok.sum() / max(eleg.sum(), 1)),
    }
    if isinstance(verdad, datos.SinVerdad):
        out["validos"] = out["validos_todos"]
        return out
    obs = (
        mr.observables(
            Verdad2Def(verdad),
            SimpleNamespace(x=r.x, y=r.y),
            forma,
            subset=subset,
            degree=GRADO,
            holgura=HOLGURA,
        )
        & eleg
    )
    okv = ok & obs
    out["n_obs"] = int(obs.sum())
    out["validos"] = float(okv.sum() / max(obs.sum(), 1))
    if not okv.any():
        return out
    ut, vt = verdad.desplazamiento(r.x[okv], r.y[okv])
    eu, ev = r.u[okv] - ut, r.v[okv] - vt
    n_ind = n_independientes(int(okv.sum()), subset, paso)
    out.update(
        {
            "n_ind": n_ind,
            "sesgo_u": sesgo_imagen(eu, subset, paso, u_verdad),
            "sesgo_v": sesgo_imagen(ev, subset, paso, u_verdad),
            "sigma_u": float(np.std(eu)),
            "sigma_v": float(np.std(ev)),
            "rmse": float(np.sqrt(np.mean(eu**2 + ev**2))),
            "max_error": float(np.max(np.hypot(eu, ev))),
        }
    )
    return out


# --- Cortes de las muestras 14 y 15 (scripts de MATLAB de los autores) ------------------------------------

# Muestra 14: u(x); se promedian las filas y = 50…540 (cada 10 px con paso 5, «11:2:110»), std con N − 1, RMSE en
# x ∈ [50, 1995], y ∈ [50, 545]. Muestra 15: v(y); se promedian las columnas x = 50…1930 («11:2:387»), std con N
# (``nanstd(…, 1, 2)``), RMSE en y ∈ [50, 940], x ∈ [50, 1925]. El RMSE divide entre todos los puntos de la
# región, también los que faltan, como ``Sample14_rsme.m`` y ``Sample15_rmse.m``. El índice 11 es 50 px porque
# ``*_ReadData.m`` completa la matriz desde 0 (corregido en T-24, D-059: en T-22 se tomó 55).
CORTES = {
    "Sample14": {
        "eje": "x",
        "promedio": (50, 540),
        "ddof": 1,
        "rmse_var": (50, 1995),
        "rmse_prom": (50, 545),
    },
    "Sample15": {
        "eje": "y",
        "promedio": (50, 1930),
        "ddof": 0,
        "rmse_var": (50, 940),
        "rmse_prom": (50, 1925),
    },
}


def corte(campo, xs, ys, verdad_1d, muestra: str, paso: int) -> dict:
    """Corte de la muestra 14 o 15 sobre ``campo`` ``(ny, nx)`` (NaN donde no hay dato) en la rejilla ``xs``, ``ys``.

    ``verdad_1d(t)`` da el desplazamiento verdadero a lo largo del eje en que varía (x en la 14, y en la 15).
    Devuelve el ruido (media de la std por posición), el máximo |sesgo| de la media en el interior y el RMSE.
    """
    c = CORTES[muestra]
    campo = np.asarray(campo, dtype=np.float64)
    xs, ys = np.asarray(xs, dtype=np.float64), np.asarray(ys, dtype=np.float64)
    if c["eje"] == "y":  # se trabaja siempre con la variación a lo largo de las columnas
        campo, xs, ys = campo.T, ys, xs
    a0, a1 = c["promedio"]
    sel = (ys >= a0) & (ys <= a1)
    if paso == 5:
        sel &= np.isclose(np.mod(ys - a0, 10.0), 0.0)
    sub = campo[sel, :]
    cnt = np.sum(np.isfinite(sub), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        media = np.where(cnt >= 1, np.nansum(sub, axis=0) / np.maximum(cnt, 1), np.nan)
        dev = sub - media
        var = np.nansum(dev**2, axis=0) / np.maximum(cnt - c["ddof"], 1)
    std = np.where(cnt > c["ddof"], np.sqrt(var), np.nan)
    verdad = np.asarray(verdad_1d(xs), dtype=np.float64)
    sesgo = media - verdad
    v0, v1 = c["rmse_var"]
    p0, p1 = c["rmse_prom"]
    cols = (xs >= v0) & (xs <= v1)
    filas = (ys >= p0) & (ys <= p1)
    dif = campo[np.ix_(filas, cols)] - verdad[cols]
    return {
        "ruido": float(np.nanmean(std)),
        "sesgo_max": float(np.nanmax(np.abs(sesgo[cols]))),
        "rmse": float(np.sqrt(np.nansum(dif**2) / dif.size)),
        "n_promedio": int(sel.sum()),
        "faltan": float(np.mean(~np.isfinite(dif))),
    }


def corte_resultado(r, verdad, muestra: str) -> dict:
    ny, nx = r.grid_shape
    comp = r.u if CORTES[muestra]["eje"] == "x" else r.v
    campo = np.where(r.status == 0, comp, np.nan).reshape(ny, nx)
    xs, ys = r.x.reshape(ny, nx)[0, :], r.y.reshape(ny, nx)[:, 0]
    if CORTES[muestra]["eje"] == "x":

        def f(t):
            return verdad.desplazamiento(t, np.zeros_like(t))[0]
    else:

        def f(t):
            return verdad.desplazamiento(np.zeros_like(t), t)[1]

    return corte(campo, xs, ys, f, muestra, int(r.parameters["step"]))


# --- Mapas y cortes de las muestras sin verdad --------------------------------------------------------------


def mapas(r, base: Path, titulo: str) -> None:
    """Mapas PNG de u y v y cortes central horizontal y vertical en CSV (``base`` sin extensión)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ny, nx = r.grid_shape
    x, y = r.x.reshape(ny, nx), r.y.reshape(ny, nx)
    u = np.where(r.status == 0, r.u, np.nan).reshape(ny, nx)
    v = np.where(r.status == 0, r.v, np.nan).reshape(ny, nx)
    base.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    ext = (x[0, 0], x[0, -1], y[-1, 0], y[0, 0])
    for a, campo, nombre in ((ax[0], u, "u"), (ax[1], v, "v")):
        im = a.imshow(campo, extent=ext, cmap="viridis", aspect="equal")
        a.set_title(f"{titulo}: {nombre} (px)")
        a.set_xlabel("x (px)")
        a.set_ylabel("y (px)")
        fig.colorbar(im, ax=a, shrink=0.8)
    fig.savefig(base.with_suffix(".png"), dpi=110)
    plt.close(fig)
    i, j = ny // 2, nx // 2
    with open(base.with_name(base.name + "_fila.csv"), "w", encoding="utf-8") as f:
        f.write(f"# fila central y = {y[i, 0]:g}\nx,u,v\n")
        f.writelines(f"{x[i, k]:g},{u[i, k]:.6f},{v[i, k]:.6f}\n" for k in range(nx))
    with open(base.with_name(base.name + "_columna.csv"), "w", encoding="utf-8") as f:
        f.write(f"# columna central x = {x[0, j]:g}\ny,u,v\n")
        f.writelines(f"{y[k, j]:g},{u[k, j]:.6f},{v[k, j]:.6f}\n" for k in range(ny))


# --- Tareas ----------------------------------------------------------------------------------------------


@functools.lru_cache(maxsize=1)
def _catalogo() -> dict:
    return {c.id: c for c in datos.catalogo_challenge_1()}


def _corto(nombre: str) -> str:
    return nombre.rsplit("/", 1)[-1]


def _tipo(verdad) -> str:
    return type(verdad).__name__


def _fila(c, k: int, im, config: str, r, forma, roi, dt: float) -> dict:
    fila = {
        "conjunto": c.id,
        "k": k,
        "imagen": _corto(im.nombre),
        "config": config,
        "verdad": _tipo(im.verdad),
        "tiempo_s": dt,
        **medir(r, im.verdad, forma, roi, U_VERDAD.get(c.id, 0.0)),
    }
    if c.id in CORTES and not isinstance(im.verdad, datos.SinVerdad):
        fila["corte"] = corte_resultado(r, im.verdad, c.id)
    return fila


def tarea(args: dict) -> list[dict]:
    """Una imagen (o, con ``serie``, todas las de un conjunto en serie con ``initial``) con una configuración."""
    c = _catalogo()[args["conjunto"]]
    ref = c.cargar_referencia().astype(np.float64)
    roi = c.roi(ref.shape)
    cfg = CONFIGS[args["config"]]
    filas, previo, con_datos = [], None, None
    for k in args["indices"]:
        im = c.imagenes[k]
        t = time.perf_counter()
        r = correlate(ref, c.cargar(im.nombre).astype(np.float64), roi, initial=previo, **cfg)
        dt = time.perf_counter() - t
        filas.append(_fila(c, k, im, args["config"], r, ref.shape, roi, dt))
        if args.get("serie"):
            previo = r
        if (r.status == 0).any():
            con_datos = (r, im)  # en una serie, los mapas son de la última imagen con algún POI válido
    if args.get("mapas") and con_datos is not None:
        r, im = con_datos
        mapas(r, Path(args["mapas"]) / f"{c.id}_{args['config']}", f"{c.id} {_corto(im.nombre)}")
    return filas


def info_conjunto(c) -> dict:
    ref = c.cargar_referencia()
    roi = c.roi(ref.shape)
    m = float(mig(ref, roi))
    return {
        "mig": m,
        "ruido_gl": c.ruido_gl,
        "mig_ruido": m / c.ruido_gl if c.ruido_gl else None,
        "cumple_rs5": (m / c.ruido_gl >= UMBRAL_MIG) if c.ruido_gl else None,
        "n_imagenes": len(c.imagenes),
        "en_lista": c.id in LISTA,
        "roi_columnas": list(c.roi_columnas) if c.roi_columnas else None,
    }


# --- Agregación ------------------------------------------------------------------------------------------


def _max(filas, f):
    vals = [f(x) for x in filas]
    vals = [v for v in vals if v is not None and math.isfinite(v)]
    return max(vals) if vals else None


def resumen(filas: list[dict]) -> dict:
    """Por (conjunto, configuración): válidos mínimos, sesgo máximo, σ (media cuadrática), RMSE y cortes."""
    grupos: dict[str, list[dict]] = {}
    for f in filas:
        grupos.setdefault(f"{f['conjunto']}|{f['config']}", []).append(f)
    out = {}
    for clave_, fs in grupos.items():
        con = [f for f in fs if "sesgo_u" in f]
        s = {
            "conjunto": fs[0]["conjunto"],
            "config": fs[0]["config"],
            "n": len(fs),
            "n_con_verdad": len(con),
            "validos_min": min(f["validos"] for f in fs),
            "tiempo_s": sum(f["tiempo_s"] for f in fs),
        }
        if con:
            s.update(
                {
                    "sesgo_max": max(max(abs(f["sesgo_u"]["b"]), abs(f["sesgo_v"]["b"])) for f in con),
                    "sesgo_valor_max": max(max(f["sesgo_u"]["valor"], f["sesgo_v"]["valor"]) for f in con),
                    "sigma_u": float(np.sqrt(np.mean([f["sigma_u"] ** 2 for f in con]))),
                    "sigma_v": float(np.sqrt(np.mean([f["sigma_v"] ** 2 for f in con]))),
                    "rmse_max": max(f["rmse"] for f in con),
                }
            )
        cortes = [f["corte"] for f in fs if "corte" in f]
        if cortes:
            s["cortes"] = {f["imagen"]: f["corte"] for f in fs if "corte" in f}
        out[clave_] = s
    return out


def c7(filas: list[dict]) -> dict:
    """Criterio de C-7 (parte de T-22) en la lista cerrada, con la configuración de referencia."""
    out, todos = {}, []
    for sid in LISTA:
        fs = sorted(
            (f for f in filas if f["conjunto"] == sid and f["config"] == "referencia"), key=lambda f: f["k"]
        )
        if not fs:
            continue
        con = [f for f in fs if "sesgo_u" in f]
        if sid in RUIDO_PRIMER_PASO:
            f0 = con[0]
            ruido = {e: ruido_una(f0[f"sigma_{e}"], f0["n_ind"]) for e in ("u", "v")}
            metodo = f"primer paso ({f0['imagen']})"
        else:
            ruido = {e: rs.ruido([f[f"sigma_{e}"] for f in con]) for e in ("u", "v")}
            metodo = f"todas las imágenes ({len(con)})"
        ruido_valor = max(ruido["u"]["valor"], ruido["v"]["valor"])
        # R-U3: la incertidumbre del error medio usa la σ de ruido del conjunto (la de R-U1), no la σ espacial
        # de cada imagen, que en la muestra 16 incluye la distorsión del objetivo (sistemática, ya está en b; D-056).
        uv = U_VERDAD.get(sid, 0.0)
        sesgos = [
            {e: sesgo_criterio(f[f"sesgo_{e}"]["b"], ruido[e]["sigma"], f["n_ind"], uv) for e in ("u", "v")}
            | {"k": f["k"]}
            for f in con
        ]
        sesgo_valor = max(max(x["u"]["valor"], x["v"]["valor"]) for x in sesgos)
        validos = min(f["validos"] for f in fs)
        cumple = bool(
            len(con) == len(fs)
            and ruido_valor <= LIMITE_RUIDO
            and sesgo_valor <= LIMITE_SESGO
            and validos >= VALIDOS_MIN
        )
        todos.append(cumple)
        out[sid] = {
            "ruido": ruido,
            "ruido_metodo": metodo,
            "ruido_valor": ruido_valor,
            "sesgos": sesgos,
            "sesgo_valor": sesgo_valor,
            "validos_min": validos,
            "objetivo_ruido": ruido_valor <= OBJETIVO_RUIDO,
            "objetivo_sesgo": sesgo_valor <= OBJETIVO_SESGO,
            "cumple": cumple,
        }
    out["cumple"] = bool(todos) and all(todos) and len(todos) == len(LISTA)
    return out


# --- Campaña ---------------------------------------------------------------------------------------------


def tareas_campana(cfg: dict, out: Path | None) -> list[dict]:
    cat = _catalogo()
    ids = cfg["conjuntos"] or list(cat)
    tareas = []
    for sid in ids:
        c = cat[sid]
        indices = (
            list(cfg["imagenes"][sid])
            if cfg["imagenes"] and sid in cfg["imagenes"]
            else list(range(len(c.imagenes)))
        )
        configs = ["referencia"]
        if sid in cfg["pautas"]:
            configs.append("pautas")
        if sid in cfg["subsets_info"]:
            configs += ["L41", "L61"]
        for config in configs:
            if sid in cfg["serie"]:
                t = {"conjunto": sid, "config": config, "indices": indices, "serie": True}
                if sid in cfg["mapas"] and out is not None:
                    t["mapas"] = str(out)
                tareas.append(t)
                continue
            for k in indices:
                t = {"conjunto": sid, "config": config, "indices": [k]}
                if sid in cfg["mapas"] and out is not None and k == indices[-1]:
                    t["mapas"] = str(out)
                tareas.append(t)
    # Primero las más largas (series e imágenes grandes), para repartir mejor los procesos.
    peso = {"Sample13": 0, "Sample17": 1, "Sample15": 2, "Sample14": 3}
    return sorted(tareas, key=lambda t: (peso.get(t["conjunto"], 9), not t.get("serie", False)))


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False, out: Path | None = None) -> dict:
    t0 = time.perf_counter()
    commit = rs._git()
    filas = [f for fs in rs._mapa(tarea, tareas_campana(cfg, out), procesos) for f in fs]
    filas.sort(key=lambda f: (f["conjunto"], f["config"], f["k"]))
    cat = _catalogo()
    ids = sorted({f["conjunto"] for f in filas})
    res = {
        "campana": "E-7",
        "parametros": {
            "configuracion": {k: (list(v) if isinstance(v, tuple) else v) for k, v in cfg.items()},
            "configs": CONFIGS,
            "limite_ruido": LIMITE_RUIDO,
            "limite_sesgo": LIMITE_SESGO,
            "validos_min": VALIDOS_MIN,
            "holgura_px": HOLGURA,
            "umbral_mig": UMBRAL_MIG,
            "u_verdad": U_VERDAD,
            "lista": list(LISTA),
            "procesos": procesos,
        },
        "conjuntos": {sid: info_conjunto(cat[sid]) for sid in ids},
        "filas": filas,
        "resumen": resumen(filas),
        "c7": c7(filas),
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
        print(f"E-7: {res['tiempo_s']:.0f} s", flush=True)
    return res


def limpio(x):
    """Copia apta para JSON estricto: los flotantes no finitos pasan a ``None``."""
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
    ref = {v["conjunto"]: v for v in res["resumen"].values() if v["config"] == "referencia"}
    return {
        "E-7": limpio(
            {
                "commit": res["entorno"]["commit"],
                "fecha": datetime.date.today().isoformat(),
                "configuracion": "correlate por defecto (subset 25, paso 8, orden 1, cúbica); ROI fija en Sample16",
                "c7": {
                    sid: {
                        k: res["c7"][sid][k] for k in ("ruido_valor", "sesgo_valor", "validos_min", "cumple")
                    }
                    for sid in LISTA
                    if sid in res["c7"]
                },
                "cumple": res["c7"]["cumple"],
                "validos_min": {sid: v["validos_min"] for sid, v in sorted(ref.items())},
                "rmse_max": {sid: v["rmse_max"] for sid, v in sorted(ref.items()) if "rmse_max" in v},
            }
        )
    }


def guardar_linea_base(path: Path, res: dict) -> dict:
    """Añade E-7 a la línea base sin tocar las demás claves (E-1 a E-6)."""
    return rs.escribir_linea_base(path, linea_base(res))


# --- Tablas ----------------------------------------------------------------------------------------------


def _f(x, fmt="{:.4f}"):
    return "—" if x is None else fmt.format(x)


def tabla(res: dict) -> str:
    conj = res["conjuntos"]
    f = [
        "E-7, por conjunto y configuración (sesgo y σ del error en px; válidos sobre los observables):",
        "",
        (
            "| Conjunto | Config. | Imágenes | Válidos (mín.) | máx. \\|b\\| | máx. \\|b\\| + 2u | σ_u | σ_v | "
            "RMSE (máx.) | MIG | MIG/σ | Tiempo (s) |"
        ),
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for v in sorted(res["resumen"].values(), key=lambda v: (v["conjunto"], v["config"])):
        ci = conj[v["conjunto"]]
        f.append(
            f"| {v['conjunto']} | {v['config']} | {v['n']} | {100 * v['validos_min']:.2f} % | "
            f"{_f(v.get('sesgo_max'))} | {_f(v.get('sesgo_valor_max'))} | {_f(v.get('sigma_u'))} | "
            f"{_f(v.get('sigma_v'))} | {_f(v.get('rmse_max'))} | {ci['mig']:.2f} | "
            f"{_f(ci['mig_ruido'], '{:.2f}')} | {v['tiempo_s']:.0f} |"
        )
    f += [
        "",
        "Cortes de las muestras 14 y 15 (como los scripts de MATLAB de los autores; px):",
        "",
        "| Conjunto | Config. | Imagen | Ruido | máx. \\|sesgo\\| | RMSE | Faltan |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for v in sorted(res["resumen"].values(), key=lambda v: (v["conjunto"], v["config"])):
        for im, c in v.get("cortes", {}).items():
            f.append(
                f"| {v['conjunto']} | {v['config']} | {im} | {c['ruido']:.4f} | {c['sesgo_max']:.4f} | "
                f"{c['rmse']:.4f} | {100 * c['faltan']:.1f} % |"
            )
    f += [
        "",
        "C-7 (lista cerrada, configuración de referencia):",
        "",
        "| Conjunto | R-U1: σ̂ + 2u (u; v) | Método | R-U3: máx. \\|b\\| + 2u | Válidos (mín.) | Cumple |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for sid in LISTA:
        c = res["c7"].get(sid)
        if c is None:
            continue
        f.append(
            f"| {sid} | {c['ruido']['u']['valor']:.4f}; {c['ruido']['v']['valor']:.4f} | {c['ruido_metodo']} | "
            f"{c['sesgo_valor']:.4f} | {100 * c['validos_min']:.2f} % | {c['cumple']} |"
        )
    f += ["", f"C-7 (parte de T-22): {res['c7']['cumple']}"]
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e7")
    ap.add_argument(
        "--rapido", action="store_true", help="prueba corta: muestras 3, 6, 16 y 14, pocas imágenes"
    )
    ap.add_argument("--linea-base", action="store_true", help=f"añade E-7 a {LINEA_BASE.name}")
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
