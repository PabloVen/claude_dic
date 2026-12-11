"""Campaña E-6 (T-21, C-8 primera parte): resolución espacial con sinusoides sintéticas.

Teoría (Anexo A.10): con imagen sin ruido, el IC-GN con ZNSSD devuelve aproximadamente la proyección por mínimos
cuadrados, con pesos uniformes, del desplazamiento verdadero sobre la función de forma en el subset. Para una
sinusoide de longitud de onda λ, la razón entre la amplitud medida y la verdadera es el coeficiente constante de la
proyección de ``cos(2π ξ/λ)`` sobre la base de la forma (1, ξ, η y, con orden 2, ξ², ξη, η²) en los N × N píxeles
del subset; con orden 1 es la media de la ventana, ``sin(πN/λ) / (N·sin(π/λ))``.

Campaña (D-055): imágenes **sin ruido** (``digitize(noise=False)``), cámara por defecto, speckle de 4 px,
512 × 160 px (ancho × alto); ``Sinusoidal(amplitude=0.1, component="y", along="x")`` (desplazamiento transversal que
varía en x, como la estrella del DIC Challenge 2.0) con fase aleatoria por patrón; 10 patrones; ``correlate`` con
paso 4 y los demás valores por defecto. Barrido: subsets 15, 21, 25, 31 y 41; órdenes 1 y 2; λ = 10–150 px.

Medida por patrón: ajuste de ``v`` en los POI con estado 0 a ``a·sin(ωx+φ) + b·cos(ωx+φ) + c``; razón = ``a/A``,
desfase = ``b/A``. Criterio (D-035 sobre la razón): para λ ≥ 1,5·L, ``|r̂ − r_teo| + 2·u(r̂) ≤ 0,03`` y ≥ 99 % de
los POI observables válidos (``movimiento_rigido.observables``, como E-4 y E-13: el subset deformado queda dentro del
margen de D-041 con 0,1 px de holgura; D-055). Información: con ruido de cámara y con desplazamiento longitudinal
(``component="x"``) en la configuración de referencia (subset 25, órdenes 1 y 2); ℓ₁₀% teórico (λ con razón 0,9) de
cada configuración.

Uso::

    python validacion/resolucion.py                  # campaña completa (≈ 5 min con 8 procesos)
    python validacion/resolucion.py --linea-base     # además añade E-6 a linea_base_etapa2.json
    python validacion/resolucion.py --rapido         # prueba corta

Resultados en ``salida/e6/resultados.json`` (fuera de git) y tablas en la consola.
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
from richelieu_dic.synthetic import Camera, Sinusoidal, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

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
AMPLITUD = 0.1  # px
LIMITE = 0.03  # |r̂ − r_teo| + 2u (C-8, provisional)
FACTOR = 1.5  # el criterio se aplica con λ ≥ FACTOR·L
VALIDOS_MIN = 0.99
HOLGURA = 0.1  # px sobre el margen de D-041 para contar un POI como observable (D-055)
REFERENCIA = 25  # subset de la información (ruido y longitudinal)
COMPLETA = {
    "shape": (160, 512),
    "patrones": 10,
    "paso": 4,
    "subsets": (15, 21, 25, 31, 41),
    "orders": (1, 2),
    "lambdas": (10, 12, 15, 20, 25, 30, 40, 50, 60, 75, 100, 150),
    "info": True,
}
RAPIDA = {
    "shape": (96, 256),
    "patrones": 2,
    "paso": 4,
    "subsets": (15, 25),
    "orders": (1, 2),
    "lambdas": (20, 75),
    "info": True,
}


# --- Teoría ----------------------------------------------------------------------------------------------


def _base(subset: int, order: int) -> tuple[np.ndarray, np.ndarray]:
    """Coordenadas ξ de los N × N píxeles del subset (centradas) y la matriz de la base de la forma."""
    k = np.arange(subset, dtype=np.float64) - (subset - 1) / 2.0
    xi, eta = (a.ravel() for a in np.meshgrid(k, k))
    cols = [np.ones_like(xi), xi, eta]
    if order == 2:
        cols += [xi * xi, xi * eta, eta * eta]
    elif order != 1:
        raise ValueError("order debe ser 1 o 2")
    return xi, np.column_stack(cols)


def razon_teorica(subset: int, order: int, lam: float) -> float:
    """Valor en el centro de la proyección (pesos uniformes) de ``cos(2π ξ/λ)`` sobre la base de la forma."""
    xi, B = _base(subset, order)
    c, *_ = np.linalg.lstsq(B, np.cos(2.0 * np.pi * xi / lam), rcond=None)
    return float(c[0])


def lambda_10(subset: int, order: int, razon: float = 0.9) -> float:
    """λ con razón teórica ``razon`` (ℓ₁₀% con 0,9), por bisección en [N, 1000·N]."""
    lo, hi = float(subset), 1000.0 * subset
    if not razon_teorica(subset, order, lo) < razon < razon_teorica(subset, order, hi):
        raise ValueError("la razón buscada no está en el intervalo")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if razon_teorica(subset, order, mid) < razon:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --- Medida ----------------------------------------------------------------------------------------------


def ajuste_sinusoide(s, val, lam: float, fase: float) -> tuple[float, float, float]:
    """Mínimos cuadrados de ``val ≈ a·sin(ωs+φ) + b·cos(ωs+φ) + c``; devuelve ``(a, b, c)``."""
    s = np.asarray(s, dtype=np.float64)
    w = 2.0 * np.pi / lam
    A = np.column_stack([np.sin(w * s + fase), np.cos(w * s + fase), np.ones_like(s)])
    c, *_ = np.linalg.lstsq(A, np.asarray(val, dtype=np.float64), rcond=None)
    return float(c[0]), float(c[1]), float(c[2])


def medir(r, lam: float, fase: float, componente: str = "y", obs=None) -> dict:
    """Razón y desfase de un resultado de ``correlate`` (sinusoide a lo largo de x); ``obs``: POI observables."""
    ok = r.status == 0
    val = (r.v if componente == "y" else r.u)[ok]
    a, b, _ = ajuste_sinusoide(r.x[ok], val, lam, fase)
    obs = np.ones_like(ok) if obs is None else np.asarray(obs, dtype=bool)
    return {
        "razon": a / AMPLITUD,
        "desfase": b / AMPLITUD,
        "validos": float(ok.mean()),
        "validos_obs": float(ok[obs].mean()),
        "poi": int(ok.size),
        "observables": int(obs.sum()),
    }


def _fase(semilla) -> float:
    return float(np.random.default_rng([*semilla, 99]).uniform(0.0, 2.0 * np.pi))


def tarea(args: dict) -> list[dict]:
    """Un patrón: cada λ se renderiza una vez y se correla con todas las configuraciones (y la información)."""
    shape, sem, paso = tuple(args["shape"]), tuple(args["semilla"]), args["paso"]
    cam = Camera()
    pat = generate_speckle(shape, DIAMETRO, rng=np.random.default_rng(sem))
    fase = _fase(sem)
    irr_ref = render_irradiance(pat, None, shape, cam)
    ref = rs._imagen(irr_ref, cam, False, None)
    ref_r = rs._imagen(irr_ref, cam, True, [*sem, 0, 0]) if args["info"] else None
    filas = []

    def fila(r, d, lam, modo, ruido, subset, order, comp):
        f = medir(r, lam, fase, comp, mr.observables(d, r, shape, subset=subset, holgura=HOLGURA))
        f.update(modo=modo, ruido=ruido, subset=subset, order=order, lam=lam)
        filas.append(f)

    for j, lam in enumerate(args["lambdas"]):
        d = Sinusoidal(amplitude=AMPLITUD, wavelength=lam, component="y", along="x", phase=fase)
        irr = render_irradiance(pat, d, shape, cam)
        cur = rs._imagen(irr, cam, False, None)
        for subset in args["subsets"]:
            for order in args["orders"]:
                fila(
                    correlate(ref, cur, subset=subset, step=paso, order=order),
                    d,
                    lam,
                    "t",
                    False,
                    subset,
                    order,
                    "y",
                )
        if not args["info"]:
            continue
        cur_r = rs._imagen(irr, cam, True, [*sem, 1, j])
        dl = Sinusoidal(amplitude=AMPLITUD, wavelength=lam, component="x", along="x", phase=fase)
        cur_l = rs._imagen(render_irradiance(pat, dl, shape, cam), cam, False, None)
        for order in args["orders"]:
            r = correlate(ref_r, cur_r, subset=REFERENCIA, step=paso, order=order)
            fila(r, d, lam, "t", True, REFERENCIA, order, "y")
            r = correlate(ref, cur_l, subset=REFERENCIA, step=paso, order=order)
            fila(r, dl, lam, "l", False, REFERENCIA, order, "x")
    return filas


# --- Agregación ------------------------------------------------------------------------------------------


def clave(modo: str, ruido: bool, subset: int, order: int) -> str:
    return f"{'trans' if modo == 't' else 'long'}-{'ruido' if ruido else 'sin'}-s{subset}-o{order}"


def caso(razones, validos_obs, subset: int, order: int, lam: float, desfases=None, validos=None) -> dict:
    """Agrega las realizaciones de un (configuración, λ): regla de D-035 sobre ``r − r_teo`` y ≥ 99 % de los POI
    observables válidos; ``validos`` (sobre todos los POI) se informa."""
    teo = razon_teorica(subset, order, lam)
    d = rs.sesgo([r - teo for r in razones])
    criterio = lam >= FACTOR * subset
    vmin = float(min(validos_obs))
    return {
        "lam": lam,
        "razon": teo + d["b"],
        "u": d["u"],
        "teoria": teo,
        "desviacion": d["b"],
        "valor": d["valor"],
        "desfase": float(np.mean(desfases)) if desfases is not None else None,
        "validos_obs_min": vmin,
        "validos_min": float(min(validos)) if validos is not None else None,
        "criterio": criterio,
        "cumple": bool(d["valor"] <= LIMITE and vmin >= VALIDOS_MIN) if criterio else None,
    }


def resumen(filas: list[dict]) -> dict:
    grupos: dict[str, dict] = {}
    for f in filas:
        k = clave(f["modo"], f["ruido"], f["subset"], f["order"])
        g = grupos.setdefault(
            k,
            {"modo": f["modo"], "ruido": f["ruido"], "subset": f["subset"], "order": f["order"], "lams": {}},
        )
        g["lams"].setdefault(f["lam"], []).append(f)
    out = {}
    for k, g in grupos.items():
        casos = [
            caso(
                [f["razon"] for f in fs],
                [f["validos_obs"] for f in fs],
                g["subset"],
                g["order"],
                lam,
                [f["desfase"] for f in fs],
                [f["validos"] for f in fs],
            )
            for lam, fs in sorted(g["lams"].items())
        ]
        con = [c for c in casos if c["criterio"]]
        out[k] = {
            "modo": g["modo"],
            "ruido": g["ruido"],
            "subset": g["subset"],
            "order": g["order"],
            "casos": casos,
            "lambda_10_teo": lambda_10(g["subset"], g["order"]),
            "max_valor": max((c["valor"] for c in con), default=math.nan),
            "max_desfase": max(abs(c["desfase"]) for c in con) if con else math.nan,
            "validos_obs_min": min(c["validos_obs_min"] for c in casos),
            "validos_min": min(c["validos_min"] for c in casos),
            "cumple": all(c["cumple"] for c in con) if con else None,
        }
    return out


def c8(res_resumen: dict) -> dict:
    """C-8, primera parte: todas las configuraciones principales (transversal, sin ruido) con su criterio."""
    principales = {k: v for k, v in res_resumen.items() if v["modo"] == "t" and not v["ruido"]}
    con = [v for v in principales.values() if v["cumple"] is not None]
    return {
        "cumple": bool(con) and all(v["cumple"] for v in con),
        "configuraciones": len(principales),
        "casos_con_criterio": sum(sum(c["criterio"] for c in v["casos"]) for v in principales.values()),
        "max_valor": max((v["max_valor"] for v in con), default=math.nan),
        "limite": LIMITE,
    }


# --- Campaña ---------------------------------------------------------------------------------------------


def campana(cfg: dict = COMPLETA, procesos: int = 1, progreso: bool = False) -> dict:
    t0 = time.perf_counter()
    commit = rs._git()
    tareas = [
        {
            "shape": list(cfg["shape"]),
            "semilla": [SEMILLA, 6, 60, i],
            "paso": cfg["paso"],
            "subsets": list(cfg["subsets"]),
            "orders": list(cfg["orders"]),
            "lambdas": list(cfg["lambdas"]),
            "info": cfg["info"],
        }
        for i in range(cfg["patrones"])
    ]
    filas = [f for fs in rs._mapa(tarea, tareas, procesos) for f in fs]
    res_resumen = resumen(filas)
    out = {
        "campana": "E-6",
        "parametros": {
            "configuracion": cfg,
            "amplitud_px": AMPLITUD,
            "limite": LIMITE,
            "factor": FACTOR,
            "validos_min": VALIDOS_MIN,
            "holgura_px": HOLGURA,
            "referencia_info": REFERENCIA,
            "semilla": SEMILLA,
            "diametro": DIAMETRO,
            "procesos": procesos,
        },
        "filas": filas,
        "resumen": res_resumen,
        "c8": c8(res_resumen),
        "entorno": {
            "commit": commit,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version() if core.HAVE_CORE else None,
            "plataforma": platform.platform(),
            "procesos": procesos,
        },
    }
    out["tiempo_s"] = time.perf_counter() - t0
    if progreso:
        print(f"E-6: {out['tiempo_s']:.0f} s", flush=True)
    return out


# --- Línea base de R-T3 ----------------------------------------------------------------------------------


def linea_base(res: dict) -> dict:
    c = res["parametros"]["configuracion"]
    principales = {k: v for k, v in res["resumen"].items() if v["modo"] == "t" and not v["ruido"]}
    return {
        "E-6": {
            "commit": res["entorno"]["commit"],
            "fecha": datetime.date.today().isoformat(),
            "semilla": SEMILLA,
            "camara": "Camera() por defecto, sin ruido",
            "diametro": DIAMETRO,
            "patrones": c["patrones"],
            "shape": list(c["shape"]),
            "paso": c["paso"],
            "amplitud_px": AMPLITUD,
            "lambdas": list(c["lambdas"]),
            "razon": {k: [x["razon"] for x in v["casos"]] for k, v in principales.items()},
            "max_valor": res["c8"]["max_valor"],
            "cumple": res["c8"]["cumple"],
        }
    }


def guardar_linea_base(path: Path, res: dict) -> dict:
    """Añade E-6 a la línea base sin tocar las demás claves (E-1 a E-5)."""
    return rs.escribir_linea_base(path, linea_base(res))


# --- Tablas ----------------------------------------------------------------------------------------------


def tabla(res: dict) -> str:
    r = res["resumen"]
    lams = res["parametros"]["configuracion"]["lambdas"]
    f = []
    for order in res["parametros"]["configuracion"]["orders"]:
        cfgs = [v for v in r.values() if v["modo"] == "t" and not v["ruido"] and v["order"] == order]
        cfgs.sort(key=lambda v: v["subset"])
        f += [
            f"E-6, orden {order}: razón medida (teórica); † = fuera del criterio, sin marca = λ < 1,5·L (informativo)",
            "",
            "| λ (px) | " + " | ".join(f"L = {v['subset']}" for v in cfgs) + " |",
            "| --- |" + " --- |" * len(cfgs),
        ]
        for i, lam in enumerate(lams):
            celdas = []
            for v in cfgs:
                c = v["casos"][i]
                marca = "" if not c["criterio"] else (" ✓" if c["cumple"] else " †")
                celdas.append(f"{c['razon']:+.3f} ({c['teoria']:+.3f}){marca}")
            f.append(f"| {lam:g} | " + " | ".join(celdas) + " |")
        f.append("")
    f += [
        "Resumen por configuración (casos con λ ≥ 1,5·L):",
        "",
        (
            "| Configuración | máx. |Δ| + 2u | máx. desfase | ℓ₁₀% teórico (px) | ℓ₁₀% / L | "
            "Válidos obs. (mín.) | Válidos, todos (mín.) | Cumple |"
        ),
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for k, v in sorted(
        r.items(), key=lambda kv: (kv[1]["modo"], kv[1]["ruido"], kv[1]["order"], kv[1]["subset"])
    ):
        f.append(
            f"| {k} | {v['max_valor']:.4f} | {v['max_desfase']:.4f} | {v['lambda_10_teo']:.1f} | "
            f"{v['lambda_10_teo'] / v['subset']:.2f} | {100 * v['validos_obs_min']:.2f} % | "
            f"{100 * v['validos_min']:.2f} % | {v['cumple']} |"
        )
    f += ["", f"C-8 (primera parte): {res['c8']}"]
    return "\n".join(f)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--procesos", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e6")
    ap.add_argument("--rapido", action="store_true", help="prueba corta: 256 × 96 px, 2 patrones")
    ap.add_argument("--linea-base", action="store_true", help=f"añade E-6 a {LINEA_BASE.name}")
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
