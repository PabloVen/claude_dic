"""Campaña E-20: corrección del giro de las cámaras con el speckle (etapa 3, T-15; C-8, D-070, D-080).

Las cámaras giran después de calibrar y ``stereo.correct_extrinsics`` lo corrige con puntos emparejados. El montaje es
el de D-072 y la calibración lleva un error al azar, coherente con la covarianza de un ajuste lineal de referencia
(``AjusteLineal``, T-08): todavía no hay una de richelieu_calibration.

1. ``puntos``: muchas repeticiones con puntos simulados, a campo lleno (340 × 340 mm) y en una franja de 40 × 240 mm.
   Juzga la escala, la incertidumbre declarada y las falsas alarmas; además, puntos mal emparejados, sesgo local,
   varios pares y dos cambios que el modelo no contempla (longitud de la base y punto principal).
2. ``imagenes``: ventanas sintéticas repartidas por la superficie y correladas con ``correlate`` de orden 1 (T-14).
3. ``ejes``: residuo que deja un giro de 0,1 mrad de la cámara 2 en cada eje y cuánto cambia la escala.

El error de escala se mide en longitudes entre puntos de la superficie de más de media extensión: cuenta la peor.

Uso::

    python validacion/correccion_extrinsecos.py                 # todo, ≈ 7 min
    python validacion/correccion_extrinsecos.py puntos          # una parte: puntos, imagenes o ejes

Resultados en ``salida/e20/`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from richelieu_dic.dic2d import correlate
from richelieu_dic.stereo import (
    correct_extrinsics,
    epipolar_residual_ref,
    rotation_matrix_ref,
    rotation_vector_ref,
    triangulate_ref,
    triangulation_jac_ref,
)
from richelieu_dic.synthetic import SurfaceView, render_irradiance

RAIZ = Path(__file__).resolve().parents[1]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from validacion import aceptacion_calibracion as ac
from validacion import correspondencias_estereo as ce
from validacion.error_generador import _git
from validacion.error_generador_placa import DMK, par

RESIDUO_MAX, ESCALA_MAX = 0.01, 20.0  # C-8 (p): px y ppm
HONESTA = (0.8, 1.2)  # media de error²/u²: la incertidumbre declarada acierta dentro de un 10 % (D-080)
SEMILLA = 3520
REPETICIONES = 100
ZONA = {"campo": (340.0, 340.0), "franja": (40.0, 240.0)}  # mm
SIGMA = 0.005  # px, orden 1 (T-14)
PASO = 2.0  # mm ≈ un subset: puntos independientes
RADIOS = (np.inf, 400.0, -400.0)  # mm, superficie plana, convexa o cóncava
EXTREMOS = 40  # puntos entre los que se miden longitudes
CASOS = {  # nombre: (zona, giro de cada cámara en mrad, variante, repeticiones relativas)
    "campo, sin movimiento": ("campo", 0.0, "", 4),
    "campo, 0,1 mrad": ("campo", 0.1, "", 3),
    "campo, 0,25 mrad": ("campo", 0.25, "", 3),
    "campo, 0,5 mrad": ("campo", 0.5, "", 3),
    "campo, 0,5 mrad y 3 % de atípicos": ("campo", 0.5, "atipicos", 1),
    "campo, 0,5 mrad y sesgo local": ("campo", 0.5, "sesgo", 1),
    "franja, sin movimiento": ("franja", 0.0, "", 1),
    "franja, 0,5 mrad": ("franja", 0.5, "", 1),
    "franja, 0,5 mrad, 4 pares": ("franja", 0.5, "4 pares", 1),
    "campo, base +10 µm": ("campo", 0.0, "base", 1),
    "campo, punto principal +0,5 px": ("campo", 0.0, "punto principal", 1),
}
EXIGIDOS = tuple(CASOS)[:4]  # C-8 a campo lleno, con el modelo de error completo
ROBUSTEZ = tuple(CASOS)[4:6]
PASO_POI = 8  # px
IMAGENES = {  # nombre: (zona, giro en mrad, pares)
    "campo, sin movimiento": ("campo", 0.0, 1),
    "campo, 0,5 mrad": ("campo", 0.5, 1),
    "franja, 0,5 mrad": ("franja", 0.5, 1),
    "franja, 0,5 mrad, 4 pares": ("franja", 0.5, 4),
}
VENTANAS = {  # zona: (lado en px, X y Y de los centros en mm)
    "campo": (300, np.linspace(-140.0, 140.0, 5), np.linspace(-140.0, 140.0, 5)),
    "franja": (256, np.array([-10.0, 10.0]), np.linspace(-110.0, 110.0, 12)),
}


# --------------------------------------------------------------------------- escena
@lru_cache(maxsize=1)
def calibracion() -> tuple[np.ndarray, np.ndarray]:
    """Los 24 parámetros del montaje y la covarianza de un ajuste con 25 vistas de la placa."""
    p = par()
    return p, ac.AjusteLineal(ac.placa("nominal"), p, ac.vistas(p)).cov


def girar(params, w1, w2) -> np.ndarray:
    """Los 24 parámetros después de girar cada cámara alrededor de su centro: ``X_k' = R(w_k)·X_k``."""
    q = np.array(params, dtype=np.float64)
    R1, R2 = rotation_matrix_ref(w1), rotation_matrix_ref(w2)
    q[18:21] = rotation_vector_ref(R2 @ rotation_matrix_ref(q[18:21]) @ R1.T)
    q[21:] = R2 @ q[21:]
    return q


def calibracion_con_error(rng) -> np.ndarray:
    p, cov = calibracion()
    sd = np.sqrt(np.diag(cov))
    return p + sd * (np.linalg.cholesky(cov / sd / sd[:, None]) @ rng.normal(size=24))


def giros(mrad: float, rng) -> np.ndarray:
    """Un giro de ``mrad`` en cada cámara, en direcciones al azar: ``(2, 3)``, rad."""
    w = rng.normal(size=(2, 3))
    return 1e-3 * mrad * w / np.linalg.norm(w, axis=1, keepdims=True)


def superficie(zona: str, paso: float, inclinacion: float, radio: float) -> np.ndarray:
    """Puntos ``(n, 3)`` de la superficie en el marco de la cámara 1, a 1 m."""
    a, b = ZONA[zona]
    x, y = np.meshgrid(np.arange(-a / 2, a / 2, paso), np.arange(-b / 2, b / 2, paso))
    X = np.stack([x, y, 0.5 * x**2 / radio], axis=-1).reshape(-1, 3)
    R = ac._bisectriz(calibracion()[0]) @ rotation_matrix_ref([0.0, np.deg2rad(inclinacion), 0.0])
    return X @ R.T + [0.0, 0.0, ce.DISTANCIA]


# --------------------------------------------------------------------------- medida
class Longitudes:
    """Longitudes entre puntos de la superficie de más de media extensión, y su error con otros parámetros."""

    def __init__(self, x1, x2, ciertos, rng):
        i = rng.choice(len(x1), min(EXTREMOS, len(x1)), replace=False)
        self.x1, self.x2 = x1[i], x2[i]
        X = triangulate_ref(self.x1, self.x2, ciertos).X
        a, b = np.triu_indices(len(i), 1)
        largo = np.linalg.norm(X[a] - X[b], axis=1)
        ok = largo > 0.5 * largo.max()
        self.a, self.b, self.largo = a[ok], b[ok], largo[ok]

    def error_ppm(self, params) -> np.ndarray:
        X = triangulate_ref(self.x1, self.x2, params).X
        return 1e6 * (np.linalg.norm(X[self.a] - X[self.b], axis=1) / self.largo - 1.0)

    def u_ppm(self, params, cov) -> np.ndarray:
        X = triangulate_ref(self.x1, self.x2, params).X
        D = triangulation_jac_ref(X, params)[1]
        g = np.einsum("ni,nij->nj", X[self.a] - X[self.b], D[self.a] - D[self.b]) / self.largo[:, None] ** 2
        return 1e6 * np.sqrt(np.einsum("ni,ij,nj->n", g, cov, g))


def juzgar(y1, y2, x1, x2, cal, ciertos, rng) -> dict:
    """Corrige ``cal`` con los puntos medidos ``y`` y compara con los exactos ``x`` y los parámetros ``ciertos``.

    Todo se mide con el movimiento estimado, también si la función se niega a aplicarlo.
    """
    cov = calibracion()[1]
    r = correct_extrinsics(y1, y2, cal, cov)
    libre = r if r.applied else correct_extrinsics(y1, y2, cal, cov, max_scale_u=1.0)
    m = Longitudes(x1, x2, ciertos, rng)
    e = m.error_ppm(libre.params)
    return {
        "aplicada": r.applied,
        "motivos": list(r.reasons),
        "significativa": r.significant,
        "puntos": r.points,
        "descartados": r.rejected,
        "sigma": r.sigma,
        "correlacion": r.correlation,
        "residuo_antes": r.residual_before["mean_abs"],
        "residuo_despues": r.residual_after["mean_abs"],
        "residuo_exacto": float(np.abs(epipolar_residual_ref(x1, x2, libre.params)).mean()),
        "u_anadida_ppm": 1e6 * r.scale_u_added,
        "escala_antes_ppm": float(np.abs(m.error_ppm(cal)).max()),
        "escala_despues_ppm": float(np.abs(e).max()),
        "z2": float(((e / m.u_ppm(libre.params, libre.cov)) ** 2).mean()),
    }


# --------------------------------------------------------------------------- 1. puntos simulados
def repeticion(nombre: str, indice: int) -> dict:
    zona, mrad, variante, _ = CASOS[nombre]
    rng = np.random.default_rng([SEMILLA, list(CASOS).index(nombre), indice])
    ciertos = girar(calibracion()[0], *giros(mrad, rng))
    if variante == "base":
        ciertos[21:] *= 1.0 + 0.010 / np.linalg.norm(ciertos[21:])
    elif variante == "punto principal":
        ciertos[11] += 0.5
    cal = calibracion_con_error(rng)
    X = superficie(zona, PASO if zona == "franja" else 2 * PASO, rng.uniform(-20, 20), rng.choice(RADIOS))
    x1, x2 = ac._proyecta(X, ciertos)
    lado = np.array(ac.SHAPE[::-1]) - 13.0
    ok = np.all([np.all((x > 12.0) & (x < lado), axis=1) for x in (x1, x2)], axis=0)
    x1, x2 = x1[ok], x2[ok]
    pares = 4 if variante == "4 pares" else 1
    # a campo lleno se simula un punto de cada cuatro, con la mitad de ruido: la misma información
    s = SIGMA if zona == "franja" else SIGMA / 2
    y1, y2 = (np.concatenate([x + rng.normal(0, s, x.shape) for _ in range(pares)]) for x in (x1, x2))
    if variante == "atipicos":
        malos = rng.random(len(y2)) < 0.03
        y2[malos] += rng.normal(0, 10.0, (malos.sum(), 2))
    elif variante == "sesgo":
        a, b = rng.uniform(0, 2 * np.pi, 2)
        y2[:, 1] += 0.001 * np.sin(x1[:, 0] / 80.0 + a) * np.sin(x1[:, 1] / 80.0 + b)
    return juzgar(y1, y2, x1, x2, cal, ciertos, rng)


def _tanda(args) -> list[dict]:
    nombre, indices = args
    return [repeticion(nombre, i) for i in indices]


def resumen(filas: list[dict]) -> dict:
    def col(k):
        return np.array([f[k] for f in filas], dtype=np.float64)

    n, z2 = len(filas), col("z2")
    return {
        "repeticiones": n,
        "aplicadas": float(col("aplicada").mean()),
        "significativas": float(col("significativa").mean()),
        "descartados": float((col("descartados") / col("puntos")).mean()),
        "correlacion": float(np.median(col("correlacion"))),
        "residuo_antes": float(np.median(col("residuo_antes"))),
        "residuo_despues": float(col("residuo_despues").max()),
        "residuo_exacto": float(col("residuo_exacto").max()),
        "u_anadida_ppm": [float(np.median(col("u_anadida_ppm"))), float(col("u_anadida_ppm").max())],
        "escala_antes_ppm": [float(np.median(col("escala_antes_ppm"))), float(col("escala_antes_ppm").max())],
        "escala_rms_ppm": float(np.sqrt((col("escala_despues_ppm") ** 2).mean())),
        "escala_max_ppm": float(col("escala_despues_ppm").max()),
        "z2": [float(z2.mean()), float(z2.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")],
    }


def _mapa(f, lista, procesos: int) -> list:
    if procesos <= 1:
        return [f(a) for a in lista]
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # lo heredan los procesos
    with ProcessPoolExecutor(procesos) as ex:
        return list(ex.map(f, lista))


def campana_puntos(casos=tuple(CASOS), repeticiones: int = REPETICIONES, procesos: int = 6) -> dict:
    lista = []
    for c in casos:
        total = repeticiones * CASOS[c][3]
        lista += [(c, range(i, min(i + 20, total))) for i in range(0, total, 20)]
    filas: dict[str, list] = {c: [] for c in casos}
    for (c, _), r in zip(lista, _mapa(_tanda, lista, procesos), strict=True):
        filas[c] += r
    res = {c: resumen(f) for c, f in filas.items()}
    todos = [f["z2"] for c in casos if c in EXIGIDOS for f in filas[c]]
    honesta = None
    if len(todos) > 1:
        honesta = [float(np.mean(todos)), float(np.std(todos, ddof=1) / np.sqrt(len(todos)))]
    return {"casos": res, "z2_campo": honesta}


def motivos_puntos(res: dict) -> list[str]:
    """Lo que no cumple C-8. Los casos de la base y del punto principal solo informan."""
    out = []
    for c, r in res["casos"].items():
        if c in EXIGIDOS + ROBUSTEZ:
            if r["aplicadas"] < 1.0:
                out.append(f"{c}: no se aplica en el {100 * (1 - r['aplicadas']):.0f} %")
            if max(r["residuo_despues"], r["residuo_exacto"]) > RESIDUO_MAX:
                out.append(f"{c}: residuo de {r['residuo_despues']:.4f} px")
            if r["u_anadida_ppm"][1] > ESCALA_MAX or r["escala_rms_ppm"] > ESCALA_MAX:
                out.append(
                    f"{c}: escala, {r['u_anadida_ppm'][1]:.1f} ppm (u) y {r['escala_rms_ppm']:.1f} (error)"
                )
        elif CASOS[c][0] == "franja" and r["aplicadas"] > 0 and r["u_anadida_ppm"][0] > ESCALA_MAX:
            out.append(f"{c}: se aplica sin datos suficientes")
        if CASOS[c][1:3] == (0.0, "") and r["significativas"] > 0.05 + 3 * np.sqrt(
            0.05 * 0.95 / r["repeticiones"]
        ):
            out.append(f"{c}: {100 * r['significativas']:.0f} % de falsas alarmas")
    if res["z2_campo"]:
        z, u = res["z2_campo"]
        if not HONESTA[0] <= z <= HONESTA[1]:
            out.append(f"incertidumbre declarada: error²/u² = {z:.2f} ± {2 * u:.2f}")
    return out


# --------------------------------------------------------------------------- 2. imágenes
def _vistas(ciertos, centro, lado: int) -> tuple[SurfaceView, SurfaceView]:
    """Una ventana de la superficie común (cilindro de 500 mm de radio, inclinado 10°) en las dos cámaras."""
    R1 = ac._bisectriz(calibracion()[0]) @ rotation_matrix_ref([0.0, np.deg2rad(10.0), 0.0])
    T1 = np.array([0.0, 0.0, ce.DISTANCIA])
    R12 = rotation_matrix_ref(ciertos[18:21])
    out = []
    for q, R, T in ((ciertos[:9], R1, T1), (ciertos[9:18], R12 @ R1, R12 @ T1 + ciertos[21:])):
        args = (q, rotation_vector_ref(R), T, ce.MM_POR_PX, (1 / 500.0, 0.0))
        x = np.ravel(SurfaceView(*args).forward(*(np.array(centro) / ce.MM_POR_PX)))
        out.append(SurfaceView(*args, np.round(x) - lado // 2))
    return out[0], out[1]


def ventana(args) -> tuple[np.ndarray, ...]:
    """Puntos medidos y exactos de una ventana, en coordenadas del sensor, con uno o varios pares estáticos."""
    ciertos, centro, lado, indice, pares = args
    v = _vistas(ciertos, centro, lado)
    semillas = np.random.SeedSequence(SEMILLA, spawn_key=(1000 + indice,)).spawn(1 + 2 * pares)
    p = ce.patron(v, lado, np.random.default_rng(semillas[0]))
    ideales = [render_irradiance(p, f, (lado, lado), DMK) for f in v]
    y1, y2, x2 = [], [], []
    for k in range(pares):
        ruido = [np.random.default_rng(s) for s in semillas[1 + 2 * k : 3 + 2 * k]]
        a, b = (DMK.digitize(i, rng=r) for i, r in zip(ideales, ruido, strict=True))
        r = correlate(a, b, subset=ce.SUBSET, step=PASO_POI, order=1)
        ok = r.status == 0
        x = np.stack([r.x, r.y], axis=-1)[ok]
        y1.append(x + v[0].origin)
        y2.append(x + np.stack([r.u, r.v], axis=-1)[ok] + v[1].origin)
        x2.append(np.stack(ce.correspondencia(v, *x.T), axis=-1) + v[1].origin)
    return tuple(np.concatenate(a) for a in (y1, y2, x2))


def campana_imagenes(casos=IMAGENES, ventanas=VENTANAS, procesos: int = 6) -> dict:
    lista, dueno, cal, ciertos = [], [], {}, {}
    for k, (c, (zona, mrad, pares)) in enumerate(casos.items()):
        rng = np.random.default_rng([SEMILLA, 100 + k])
        cal[c], ciertos[c] = calibracion_con_error(rng), girar(calibracion()[0], *giros(mrad, rng))
        lado, xs, ys = ventanas[zona]
        for i, centro in enumerate((x, y) for x in xs for y in ys):
            lista.append((ciertos[c], centro, lado, 100 * k + i, pares))
            dueno.append(c)
    salida = _mapa(ventana, lista, procesos)
    res = {}
    for k, c in enumerate(casos):
        y1, y2, x2 = (
            np.concatenate(z) for z in zip(*(s for s, d in zip(salida, dueno, strict=True) if d == c))
        )
        res[c] = juzgar(y1, y2, y1, x2, cal[c], ciertos[c], np.random.default_rng([SEMILLA, 200 + k]))
    return {"casos": res}


def motivos_imagenes(res: dict) -> list[str]:
    out = []
    for c, r in res["casos"].items():
        if c.startswith("campo") and not r["aplicada"]:
            out.append(f"imágenes, {c}: no se aplica ({'; '.join(r['motivos'])})")
        if max(r["residuo_despues"], r["residuo_exacto"]) > RESIDUO_MAX:
            out.append(f"imágenes, {c}: residuo de {r['residuo_despues']:.4f} px")
        if r["aplicada"] and r["u_anadida_ppm"] > ESCALA_MAX:
            out.append(f"imágenes, {c}: {r['u_anadida_ppm']:.1f} ppm añadidos")
    return out


# --------------------------------------------------------------------------- 3. eje por eje
def campana_ejes(mrad: float = 0.1) -> dict:
    """Residuo y cambio de escala con la cámara 2 girada ``mrad`` alrededor de cada uno de sus ejes, sin ruido."""
    p = calibracion()[0]
    X = np.concatenate([superficie("campo", 20.0, 0.0, np.inf) + [0, 0, dz] for dz in (-30.0, 0.0, 30.0)])
    out = {}
    for k, eje in enumerate("XYZ"):
        x1, x2 = ac._proyecta(X, girar(p, np.zeros(3), 1e-3 * mrad * np.eye(3)[k]))
        e = epipolar_residual_ref(x1, x2, p)
        Y = triangulate_ref(x1, x2, p).X
        escala = 1e6 * (ac.semejanza(X, Y)[0] - 1.0)
        out[eje] = {
            "residuo_medio": float(e.mean()),
            "residuo_max": float(np.abs(e).max()),
            "escala_ppm": escala,
        }
    return {"mrad": mrad, "ejes": out}


# --------------------------------------------------------------------------- salida
def tabla(res: dict) -> str:
    out = []
    if "puntos" in res:
        out += [
            (
                "| Puntos simulados | Rep. | Aplicada (%) | Signif. (%) | Residuo antes / después (px) | u añadida, mediana / máx. (ppm) "
                "| Error antes, mediana (ppm) | Error después, RMS / máx. (ppm) | error²/u² |"
            ),
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        for c, r in res["puntos"]["casos"].items():
            u, z = r["u_anadida_ppm"], r["z2"]
            out.append(
                f"| {c} | {r['repeticiones']} | {100 * r['aplicadas']:.0f} | {100 * r['significativas']:.1f} "
                f"| {r['residuo_antes']:.4f} / {r['residuo_despues']:.4f} | {u[0]:.1f} / {u[1]:.1f} "
                f"| {r['escala_antes_ppm'][0]:.1f} | {r['escala_rms_ppm']:.1f} / {r['escala_max_ppm']:.1f} "
                f"| {z[0]:.2f} ± {2 * z[1]:.2f} |"
            )
        if res["puntos"]["z2_campo"]:
            z = res["puntos"]["z2_campo"]
            out.append(f"\nerror²/u² a campo lleno, los cuatro casos juntos: {z[0]:.2f} ± {2 * z[1]:.2f}\n")
    if "imagenes" in res:
        out += [
            (
                "| Con imágenes | Puntos | σ (px) | Correlación | Aplicada | Residuo antes / después (px) | u añadida (ppm) "
                "| Error antes / después (ppm) |"
            ),
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
        for c, r in res["imagenes"]["casos"].items():
            out.append(
                f"| {c} | {r['puntos']} | {r['sigma']:.4f} | {r['correlacion']:.1f} | {'sí' if r['aplicada'] else 'no'} "
                f"| {r['residuo_antes']:.4f} / {r['residuo_despues']:.4f} | {r['u_anadida_ppm']:.1f} "
                f"| {r['escala_antes_ppm']:.1f} / {r['escala_despues_ppm']:.1f} |"
            )
        out.append("")
    if "ejes" in res:
        out += [
            f"| Giro de {res['ejes']['mrad']} mrad | Residuo medio (px) | Máximo (px) | Escala (ppm) |",
            "| --- | --- | --- | --- |",
        ]
        for eje, r in res["ejes"]["ejes"].items():
            out.append(
                f"| {eje} | {r['residuo_medio']:+.4f} | {r['residuo_max']:.3f} | {r['escala_ppm']:+.0f} |"
            )
        out.append("")
    return "\n".join(out)


def main(argv=None) -> int:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    partes = ("puntos", "imagenes", "ejes")
    ap.add_argument("parte", nargs="?", choices=("todo", *partes), default="todo")
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e20")
    ap.add_argument("--procesos", type=int, default=6)
    ap.add_argument("--repeticiones", type=int, default=REPETICIONES)
    args = ap.parse_args(argv)
    t0, res, motivos = time.perf_counter(), {}, []
    if args.parte in ("todo", "puntos"):
        res["puntos"] = campana_puntos(repeticiones=args.repeticiones, procesos=args.procesos)
        motivos += motivos_puntos(res["puntos"])
    if args.parte in ("todo", "imagenes"):
        res["imagenes"] = campana_imagenes(procesos=args.procesos)
        motivos += motivos_imagenes(res["imagenes"])
    if args.parte in ("todo", "ejes"):
        res["ejes"] = campana_ejes()
    res |= {
        "campana": "E-20",
        "parametros": {"semilla": SEMILLA, "sigma_px": SIGMA, "limites": [RESIDUO_MAX, ESCALA_MAX]},
        "motivos": motivos,
        "cumple": not motivos if args.parte != "ejes" else None,
        "entorno": {"commit": _git(), "python": platform.python_version(), "numpy": np.__version__},
        "tiempo_s": time.perf_counter() - t0,
    }
    args.out.mkdir(parents=True, exist_ok=True)
    texto = json.dumps(res, indent=1, ensure_ascii=False)
    (args.out / f"{args.parte}.json").write_text(texto, encoding="utf-8")
    print(f"Tiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    print("\n".join(["No cumple:", *motivos]) if motivos else f"Cumple: {res['cumple']}")
    return int(bool(motivos))


if __name__ == "__main__":
    raise SystemExit(main())
