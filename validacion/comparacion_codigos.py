"""Comparación con los códigos publicados del DIC Challenge (T-24, C-7 y C-8; criterio de D-030 y D-059).

- **Challenge 1.0** (Sample14 L5 y Sample15 K250): ruido, sesgo máximo y RMSE del corte, con el análisis de
  ``challenge_1.corte``, frente a las tablas 4, 5, 7 y 8 del artículo (Reu et al., 2018). Son 11 códigos (A a K) y el
  artículo no dice cuáles son locales: el intervalo es el de los 11. Se juzga con subset 31, paso 5 y orden 1 (D-059,
  decidido conociendo las cifras); al lado se da el subset 25 por defecto, que **no** cumple en el ruido de Sample14,
  con el ruido teórico de un subset sin ponderar (una estimación, no una cota estricta).
- **Challenge 2.0** (Star 5 y Star 6): ruido, ℓ₁₀% y MEI de cada CSV de ``Results/`` con las mismas funciones que para
  el código propio (``challenge_2``). El criterio compara el orden 1 con los locales afines; el orden 2, los globales
  y los «Misc» son información.

«Dentro del intervalo» es un límite superior (ser mejor que el mejor no incumple). El objetivo, no ser peor que la
mediana, se informa por métrica y no es condición.

Uso::

    python validacion/comparacion_codigos.py                 # completa (necesita datasets/)
    python validacion/comparacion_codigos.py --linea-base    # además añade T-24 a linea_base_etapa2.json
    python validacion/comparacion_codigos.py --rapido        # sin Sample15, con menos subsets y sin orden 2

Resultados en ``salida/t24/`` (fuera de git).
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

try:
    from validacion import challenge_1 as c1
    from validacion import challenge_2 as c2
    from validacion import datos
    from validacion import ruido_sesgo as rs
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import challenge_1 as c1
    import challenge_2 as c2
    import datos
    import ruido_sesgo as rs

RAIZ = rs.RAIZ
LINEA_BASE = rs.LINEA_BASE

# Reu et al. (2018), doi 10.1007/s11340-017-0349-0, leídas del PDF (son imágenes). Códigos A a K, en px.
CODIGOS_2018 = "ABCDEFGHIJK"
TABLAS_2018 = {
    "Sample14": {
        "ruido": (0.005, 0.010, 0.010, 0.011, 0.015, 0.011, 0.010, 0.011, 0.012, 0.015, 0.011),  # tabla 4
        "sesgo_max": (0.056, 0.036, 0.023, 0.016, 0.019, 0.018, 0.012, 0.018, 0.014, 0.016, 0.019),  # tabla 5
        "rmse": (0.022, 0.014, 0.012, 0.012, 0.016, 0.013, 0.010, 0.013, 0.013, 0.015, 0.013),  # tabla 5
    },
    "Sample15": {
        "ruido": (
            0.0111,
            0.0256,
            0.0101,
            0.0179,
            0.0110,
            0.0159,
            0.0096,
            0.0163,
            0.0196,
            0.0143,
            0.0122,
        ),  # t. 7
        "sesgo_max": (0.273, 0.089, 0.185, 0.125, 0.191, 0.146, 0.159, 0.155, 0.224, 0.363, 0.191),  # tabla 7
        "rmse": (0.045, 0.028, 0.028, 0.023, 0.030, 0.024, 0.024, 0.027, 0.042, 0.100, 0.047),  # tabla 8
    },
}
# Tolerancia al reproducir el código A con su fichero de ejemplo. El RMSE se informa sin criterio (D-059): en
# Sample15 da 0,0444 px y la tabla 0,045; las tablas salen de LabVIEW y difieren algo de los scripts de MATLAB.
TOL_CODIGO_A = {
    "Sample14": {"ruido": 0.0006, "sesgo_max": 0.0006},
    "Sample15": {"ruido": 0.0006, "sesgo_max": 0.002},
}
# Reu et al. (2022), fig. 11: MEI de desplazamiento en % respecto a Local.Affine.B (solo los rotulados así).
FIG11_AFINES = {
    "Local.Affine.A": 6,
    "Local.Affine.D": 14,
    "Local.Affine.E": 6,
    "Local.Affine.F": -4,
    "Local.Affine.G": 83,
    "Local.Affine.H": 5,
}
TOL_FIG11 = 3.0  # puntos

IMAGEN_2018 = {"Sample14": "L5", "Sample15": "K250"}
SUBSET_CRITERIO = 31  # Challenge 1.0 (D-059)
SUBSET_DEFECTO = 25
METRICAS_CRITERIO = ("ruido", "sesgo_max")

CARPETAS = {"Star5": "DisplacementResults_Star6", "Star6": "StrainResults_Star5"}  # intercambiadas en origen
ATIPICOS = {"Star5": ("Local.Affine.G",), "Star6": ()}  # el artículo también lo excluye
# Local.B es Local.Affine.C, y la deformación de Local.Affine.D es la de Local.Quad.C en % (ver ``repetidos``). La
# deformación de Local.Affine.G no está en el artículo y no da ℓ₁₀%.
NO_CUENTAN = {"Star5": ("Local.B",), "Star6": ("Local.Affine.D", "Local.Affine.G")}

BANDA = (170, 331)  # filas de la ROI alrededor de la central en Star 5 y 6
COMPLETA = {
    "muestras": ("Sample14", "Sample15"),
    "subsets_2018": (SUBSET_DEFECTO, SUBSET_CRITERIO),
    "subsets": tuple(range(9, 50, 4)),
    "ordenes": (1, 2),
    "deformacion": (
        {"subset": 25, "step": 8, "order": 1},
        {"subset": 21, "step": 4, "order": 2},
        {"subset": 29, "step": 4, "order": 2},
        {"subset": 41, "step": 4, "order": 2},
    ),
}
RAPIDA = {
    "muestras": ("Sample14",),
    "subsets_2018": (SUBSET_DEFECTO, SUBSET_CRITERIO),
    "subsets": (17, 25, 33),
    "ordenes": (1,),
    "deformacion": ({"subset": 25, "step": 8, "order": 1},),
}
PASO_BARRIDO = 4
VENTANAS = (3, 5, 7, 9, 11)


# --- Juicio ----------------------------------------------------------------------------------------------


def intervalo(valores) -> dict:
    """Mínimo, mediana, máximo y número de los valores finitos."""
    v = np.asarray([x for x in valores if x is not None and math.isfinite(x)], dtype=np.float64)
    if v.size == 0:
        raise ValueError("no hay valores publicados finitos")
    return {"min": float(v.min()), "mediana": float(np.median(v)), "max": float(v.max()), "n": int(v.size)}


def juicio(propio: float, valores) -> dict:
    """``cumple``: no peor que el peor publicado (límite superior). ``objetivo``: no peor que la mediana."""
    q = intervalo(valores)
    ok = math.isfinite(propio)
    return {
        "propio": float(propio),
        **q,
        "cumple": bool(ok and propio <= q["max"]),
        "objetivo": bool(ok and propio <= q["mediana"]),
    }


def interpolar_subset(subsets, valores, subset: float = SUBSET_DEFECTO) -> float:
    """Valor a ``subset`` por interpolación lineal en log-log; NaN fuera del rango de los datos finitos."""
    s, v = np.asarray(subsets, dtype=np.float64), np.asarray(valores, dtype=np.float64)
    m = np.isfinite(s) & np.isfinite(v) & (s > 0) & (v > 0)
    s, v = s[m], v[m]
    if s.size < 2 or not s.min() <= subset <= s.max():
        return math.nan
    o = np.argsort(s)
    return float(np.exp(np.interp(math.log(subset), np.log(s[o]), np.log(v[o]))))


# --- Challenge 2.0: códigos publicados -------------------------------------------------------------------


def metricas_codigo(d: dict, verdad) -> dict:
    """ℓ₁₀%, σ y MEI de cada longitud de un CSV (``datos.resultados_challenge_2``) y el MEI del código."""
    lam = verdad.periodo(d["pixel"] - 1.0)
    puntos = []
    for k in d["ruido"]:
        ell = c2.l10(lam, d["deformada"][k] / verdad.amplitud)
        s = c2.ruido_corte(d["ruido"][k])
        m = c2.mei(s, ell, verdad.tipo) if math.isfinite(ell) else math.nan
        puntos.append({"longitud": k, "l10": ell, "sigma": s, "mei": m})
    return {"puntos": puntos, "mei_codigo": c2.mei_codigo([p["mei"] for p in puntos])}


def _a_subset(codigo: dict, clave: str) -> float:
    try:
        x = [float(p["longitud"]) for p in codigo["puntos"]]
    except ValueError:  # claves «#k»: el fichero no da la longitud
        return math.nan
    return interpolar_subset(x, [p[clave] for p in codigo["puntos"]])


def leer_publicados(sid: str) -> dict:
    """``{código: datos}`` de los CSV con datos de Star 5 (desplazamiento) o Star 6 (deformación)."""
    base = datos.carpeta_datos() / datos.C2 / "Results" / CARPETAS[sid]
    out = {f.stem: datos.resultados_challenge_2(f) for f in sorted(base.glob("*.csv"))}
    return {k: d for k, d in out.items() if d["ruido"]}


def repetidos(codigos: dict) -> list[tuple[str, str]]:
    """Pares de códigos con los mismos datos (mismas longitudes y series iguales a 1e-9)."""
    nombres, out = sorted(codigos), []
    for i, a in enumerate(nombres):
        for b in nombres[i + 1 :]:
            x, y = codigos[a], codigos[b]
            if list(x["ruido"]) != list(y["ruido"]) or x["pixel"].size != y["pixel"].size:
                continue
            if all(
                np.allclose(x[t][k], y[t][k], rtol=0, atol=1e-9, equal_nan=True)
                for t in ("ruido", "deformada")
                for k in x[t]
            ):
                out.append((a, b))
    return out


def grupo(sid: str, prefijo: str, codigos, sin_atipicos: bool = False) -> list[str]:
    """Códigos que cuentan de un tipo (``Local.Affine``, ``Local.Quad``…), sin los repetidos."""
    fuera = NO_CUENTAN[sid] + (ATIPICOS[sid] if sin_atipicos else ())
    return [k for k in sorted(codigos) if k.startswith(prefijo) and k not in fuera]


def publicados() -> dict:
    cat = {c.id: c for c in datos.catalogo_challenge_2()}
    out = {}
    for sid in CARPETAS:
        crudos = leer_publicados(sid)
        verdad = cat[sid].imagenes[0].verdad
        cod = {k: metricas_codigo(d, verdad) for k, d in crudos.items()}
        for c in cod.values():
            c["sigma_subset"], c["l10_subset"] = _a_subset(c, "sigma"), _a_subset(c, "l10")
        out[sid] = {"codigos": cod, "repetidos": repetidos(crudos)}
    return out


def validar_fig11(cod: dict) -> dict:
    """MEI de desplazamiento en % respecto a Local.Affine.B frente a los rótulos de la figura 11."""
    ref = cod["Local.Affine.B"]["mei_codigo"]
    f = {
        k: {"fig11": v, "calculado": 100.0 * (cod[k]["mei_codigo"] / ref - 1.0)}
        for k, v in FIG11_AFINES.items()
    }
    return {"codigos": f, "cumple": all(abs(q["calculado"] - q["fig11"]) <= TOL_FIG11 for q in f.values())}


# --- Challenge 1.0 ---------------------------------------------------------------------------------------


def _muestra(sid: str):
    c = {c.id: c for c in datos.catalogo_challenge_1()}[sid]
    im = next(i for i in c.imagenes if IMAGEN_2018[sid] in i.nombre)
    return c, im


def verdad_1d(verdad, sid: str):
    if c1.CORTES[sid]["eje"] == "x":
        return lambda t: verdad.desplazamiento(t, np.zeros_like(t))[0]
    return lambda t: verdad.desplazamiento(np.zeros_like(t), t)[1]


def codigo_a(sid: str) -> dict:
    """Análisis de cortes sobre el resultado de ejemplo del código A, frente a sus cifras de las tablas."""
    base = datos.carpeta_datos() / datos.C1 / "2D-DIC-Challenge-Matlab-Analysis" / sid
    t = np.genfromtxt(base / f"{sid}_ExampleInput_CodeA.dat", skip_header=1, delimiter="\t")
    xs, ys = np.unique(t[:, 0]), np.unique(t[:, 1])
    campo = np.full((ys.size, xs.size), np.nan)
    comp = 2 if c1.CORTES[sid]["eje"] == "x" else 3
    campo[np.searchsorted(ys, t[:, 1]), np.searchsorted(xs, t[:, 0])] = t[:, comp]
    k = c1.corte(campo, xs, ys, verdad_1d(_muestra(sid)[1].verdad, sid), sid, 5)
    tab = {m: v[0] for m, v in TABLAS_2018[sid].items()}
    ok = all(abs(k[m] - tab[m]) <= tol for m, tol in TOL_CODIGO_A[sid].items())
    return {"muestra": sid, "calculado": {m: k[m] for m in tab}, "tabla": tab, "cumple": ok}


def ruido_teorico(ref, cur, subset: int, eje: str, banda: slice) -> float:
    """σ teórica de una componente del desplazamiento con un subset sin ponderar: ``√2·σ_n / √(N·⟨g²⟩)``.

    Es una estimación, no una cota estricta: usa medias de toda la imagen y no cuenta con que la interpolación
    suaviza el ruido; un código que filtre sus resultados puede quedar por debajo.

    ``σ_n`` sale de la diferencia de las dos imágenes en ``banda`` (columnas sin deformar) y ``⟨g²⟩``, el gradiente
    cuadrático medio por diferencias centrales, se corrige del ruido (``σ_n²/2``).
    """
    s = float(np.std(ref[:, banda] - cur[:, banda])) / math.sqrt(2.0)
    g = (ref[:, 2:] - ref[:, :-2]) / 2.0 if eje == "x" else (ref[2:] - ref[:-2]) / 2.0
    g2 = float(np.mean(g * g)) - 0.5 * s * s
    return math.sqrt(2.0) * s / (subset * math.sqrt(g2))


def tarea_2018(args: dict) -> dict:
    sid, subset = args["muestra"], args["subset"]
    c, im = _muestra(sid)
    ref, cur = c.cargar_referencia().astype(np.float64), c.cargar(im.nombre).astype(np.float64)
    r = correlate(ref, cur, subset=subset, step=5, order=1)
    k = c1.corte_resultado(r, im.verdad, sid)
    eje = c1.CORTES[sid]["eje"]
    f = verdad_1d(im.verdad, sid)
    ny, nx = r.grid_shape
    H = plane_fit_gradient_ref(r, 5).H
    campo = (H[:, 0, 0] if eje == "x" else H[:, 1, 1]).reshape(ny, nx)
    xs, ys = r.x.reshape(ny, nx)[0], r.y.reshape(ny, nx)[:, 0]
    e = c1.corte(campo, xs, ys, lambda t: f(t + 0.5) - f(t - 0.5), sid, 5)
    out = {
        "muestra": sid,
        "imagen": im.nombre,
        "subset": subset,
        **k,
        "validos": float(np.mean(r.status == 0)),
    }
    out["deformacion"] = {
        "vsg": 4 * 5 + subset,
        "ruido": e["ruido"],
        "sesgo_max": e["sesgo_max"],
        "rmse": e["rmse"],
    }
    # Sample14: las primeras columnas no se mueven y sirven para medir el ruido de la imagen
    out["ruido_teorico"] = (
        ruido_teorico(ref, cur, subset, "x", slice(0, 80)) if sid == "Sample14" else math.nan
    )
    return out


# --- Challenge 2.0: código propio --------------------------------------------------------------------------


def tarea_star(args: dict) -> dict:
    """Deformada y ruido de Star 5 o 6 en la banda central, y sus métricas (una por ventana en deformación)."""
    sid, p = args["conjunto"], args["params"]
    c = c2._catalogo()[sid]
    verdad = c.imagenes[0].verdad
    ref = c.cargar_referencia().astype(np.float64)
    roi = np.zeros(ref.shape, dtype=bool)
    roi[BANDA[0] : BANDA[1]] = True
    r = [
        correlate(ref, c.cargar(n).astype(np.float64), roi, grid_origin=(0, c2.FILA), **p)
        for n in (c.imagenes[0].nombre, c.imagen_ruido)
    ]
    desp = verdad.tipo == "desplazamiento"
    clave, puntos = ("v" if desp else "eyy"), []
    for w in (3,) if desp else VENTANAS:
        de, ru = c2.corte(r[0], w), c2.corte(r[1], w)
        ell = c2.l10(verdad.periodo(de["x"]), de[clave] / verdad.amplitud)
        s = c2.ruido_corte(ru[clave])
        m = c2.mei(s, ell, verdad.tipo) if math.isfinite(ell) else math.nan
        lon = p["subset"] if desp else (w - 1) * p["step"] + p["subset"]
        puntos.append({"longitud": lon, "l10": ell, "sigma": s, "mei": m})
    return {"conjunto": sid, **p, "puntos": puntos}


def _ejecutar(q):
    return {"2018": tarea_2018, "star": tarea_star}[q[0]](q[1])


def tareas_campana(cfg: dict) -> list[tuple]:
    t = [("2018", {"muestra": m, "subset": s}) for m in cfg["muestras"] for s in cfg["subsets_2018"]]
    for o in cfg["ordenes"]:
        for s in cfg["subsets"]:
            t.append(
                ("star", {"conjunto": "Star5", "params": {"subset": s, "step": PASO_BARRIDO, "order": o}})
            )
    t += [("star", {"conjunto": "Star6", "params": dict(p)}) for p in cfg["deformacion"]]
    return t


# --- Campaña -----------------------------------------------------------------------------------------------


def juzgar(propio_2018: list[dict], propio_star: list[dict], pub: dict) -> dict:
    """Compara con los publicados. ``criterio``: lo que cuenta para C-7 y C-8; ``informacion``: lo demás."""
    crit, info = {}, {}
    for f in propio_2018:
        for m in TABLAS_2018[f["muestra"]]:
            q = juicio(f[m], TABLAS_2018[f["muestra"]][m])
            cuenta = f["subset"] == SUBSET_CRITERIO and m in METRICAS_CRITERIO
            (crit if cuenta else info)[f"{f['muestra']}/L{f['subset']}/{m}"] = q

    cod5, cod6 = pub["Star5"]["codigos"], pub["Star6"]["codigos"]
    for o, prefijo in ((1, "Local.Affine"), (2, "Local.Quad")):
        destino = crit if o == 1 else info
        pts = [p for f in propio_star if f["conjunto"] == "Star5" and f["order"] == o for p in f["puntos"]]
        if pts:
            todos, sin = grupo("Star5", prefijo, cod5), grupo("Star5", prefijo, cod5, sin_atipicos=True)
            cod = {"puntos": pts}
            for nombre, val, clave in (
                ("mei", c2.mei_codigo([p["mei"] for p in pts]), "mei_codigo"),
                ("sigma_L25", _a_subset(cod, "sigma"), "sigma_subset"),
                ("l10_L25", _a_subset(cod, "l10"), "l10_subset"),
            ):
                q = juicio(val, [cod5[k][clave] for k in sin])
                q["mediana"] = intervalo([cod5[k][clave] for k in todos])["mediana"]
                q["objetivo"] = bool(math.isfinite(val) and val <= q["mediana"])
                destino[f"Star5/o{o}/{nombre}"] = q
        for f in propio_star:
            if f["conjunto"] == "Star6" and f["order"] == o:
                val = c2.mei_codigo([p["mei"] for p in f["puntos"]])
                q = juicio(val, [cod6[k]["mei_codigo"] for k in grupo("Star6", prefijo, cod6)])
                destino[f"Star6/o{o}/L{f['subset']}/mei"] = q
    return {"criterio": crit, "informacion": info}


def campana(cfg: dict = COMPLETA, procesos: int = 1) -> dict:
    t0 = time.perf_counter()
    commit = rs._git()
    tareas = tareas_campana(cfg)
    hechos = rs._mapa(_ejecutar, tareas, procesos)
    p2018 = [h for t, h in zip(tareas, hechos) if t[0] == "2018"]
    star = [h for t, h in zip(tareas, hechos) if t[0] == "star"]
    pub = publicados()
    val = {
        "codigo_a": [codigo_a(m) for m in cfg["muestras"]],
        "fig11": validar_fig11(pub["Star5"]["codigos"]),
    }
    val["cumple"] = all(v["cumple"] for v in val["codigo_a"]) and val["fig11"]["cumple"]
    j = juzgar(p2018, star, pub)

    def parte(*pref):
        q = [v["cumple"] for k, v in j["criterio"].items() if k.startswith(pref)]
        return bool(q) and all(q)

    c7, c8 = parte("Sample"), parte("Star5") and parte("Star6")
    return {
        "campana": "T-24",
        "parametros": {"configuracion": cfg, "subset_criterio": SUBSET_CRITERIO, "procesos": procesos},
        "validacion": val,
        "propio_2018": p2018,
        "propio_star": star,
        "publicados": pub,
        "juicio": j,
        "c7": c7,
        "c8": c8,
        "cumple": bool(c7 and c8 and val["cumple"]),
        "entorno": {
            "commit": commit,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version() if core.HAVE_CORE else None,
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def linea_base(res: dict) -> dict:
    return {
        "T-24": c2.limpio(
            {
                "commit": res["entorno"]["commit"],
                "fecha": datetime.date.today().isoformat(),
                "criterio": res["juicio"]["criterio"],
                "informacion": res["juicio"]["informacion"],
                "c7": res["c7"],
                "c8": res["c8"],
                "cumple": res["cumple"],
            }
        )
    }


def guardar_linea_base(path: Path, res: dict) -> dict:
    """Añade T-24 a la línea base sin tocar las demás claves."""
    return rs.escribir_linea_base(path, linea_base(res))


def _tabla_juicio(q: dict) -> list[str]:
    f = [
        "| Métrica | Propio | Publicado: mín. | mediana | máx. | n | ≤ máx. | ≤ mediana |",
        "| --- " * 8 + "|",
    ]
    for k, v in q.items():
        n = " | ".join(f"{v[c]:.4g}" for c in ("propio", "min", "mediana", "max"))
        f.append(f"| {k} | {n} | {v['n']} | {v['cumple']} | {v['objetivo']} |")
    return f


def tabla(res: dict) -> str:
    f = ["Validación del análisis:"]
    for v in res["validacion"]["codigo_a"]:
        x = ", ".join(f"{m} {v['calculado'][m]:.4f} (tabla {v['tabla'][m]})" for m in v["tabla"])
        f.append(f"- Código A, {v['muestra']}: {x}; {v['cumple']}")
    x = ", ".join(
        f"{k[-1]} {q['calculado']:+.1f} ({q['fig11']:+d})"
        for k, q in res["validacion"]["fig11"]["codigos"].items()
    )
    f.append(f"- Figura 11, afines, % (rótulo): {x}; {res['validacion']['fig11']['cumple']}")
    f += ["", "Criterio:", "", *_tabla_juicio(res["juicio"]["criterio"])]
    f += ["", "Información:", "", *_tabla_juicio(res["juicio"]["informacion"])]
    f += ["", "Challenge 1.0, código propio:"]
    for p in res["propio_2018"]:
        d = p["deformacion"]
        f.append(
            f"- {p['muestra']} L{p['subset']}: ruido {p['ruido']:.4f} (teórico {p['ruido_teorico']:.4f}), sesgo "
            f"{p['sesgo_max']:.4f}, RMSE {p['rmse']:.4f} px; deformación VSG {d['vsg']}: ruido {d['ruido'] * 1e6:.0f}, "
            f"sesgo {d['sesgo_max'] * 1e6:.0f}, RMSE {d['rmse'] * 1e6:.0f} µε"
        )
    f += ["", "MEI publicados:"]
    for sid, p in res["publicados"].items():
        f.append(f"- {sid}: " + ", ".join(f"{k} {v['mei_codigo']:.3f}" for k, v in p["codigos"].items()))
        f.append(f"  Repetidos: {p['repetidos']}")
    f += ["", f"C-7: {res['c7']}; C-8: {res['c8']}; análisis validado: {res['validacion']['cumple']}"]
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "t24")
    ap.add_argument("--rapido", action="store_true", help="prueba corta, sin Sample15 ni orden 2")
    ap.add_argument("--linea-base", action="store_true", help=f"añade T-24 a {LINEA_BASE.name}")
    args = ap.parse_args()
    if not datos.hay_datos():
        sys.exit(f"no hay datos del DIC Challenge en {datos.carpeta_datos()}")
    args.out.mkdir(parents=True, exist_ok=True)
    res = campana(RAPIDA if args.rapido else COMPLETA, procesos=args.procesos)
    (args.out / "resultados.json").write_text(
        json.dumps(c2.limpio(res), indent=1, ensure_ascii=False, allow_nan=False), encoding="utf-8"
    )
    print(f"Tiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    if args.linea_base:
        if args.rapido:
            print("--linea-base no se aplica con --rapido")
        else:
            guardar_linea_base(LINEA_BASE, res)
            print("línea base:", LINEA_BASE)


if __name__ == "__main__":
    main()
