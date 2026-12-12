"""Campaña E-12 (T-27): tiempos y memoria de la correlación 2D con imágenes de 4504 × 4504 px.

Informativa (etapa 7): no hay límite de tiempo que cumplir. R-T1 (≤ 60 s por estado) se juzga en el PC de
producción (D-011), con este mismo script.

Escena: speckle de 4 px, cámara por defecto con ruido; par de tracción (εxx = 0,5 %, εyy = −0,15 %, más una
traslación) y par con giro de 15°, en el que la semilla sale por características (D-062). Las imágenes se generan
por teselas (:func:`par`): la imagen entera necesitaría ≈ 7,7 GiB (E-14). La tesela con origen ``(x₀, y₀)`` es la
misma deformación más una traslación ``(−x₀, −y₀)``, así que la verdad es exacta.

Medidas, en el proceso que corresponda y sin nada más a la vez:

- **prefiltro** de la B-spline (C++, grados 3 y 5);
- **IC-GN por POI** (``_core.icgn_batch``, un hilo): subset 25, órdenes 1 y 2, grados 3 y 5; inicio en la verdad
  más ruido de 0,1 px en ``u`` y ``v``;
- **hilos**: el mismo lote repartido entre varios hilos (el binding libera el GIL);
- **correlate** con ROI central del 50 % del área y paso 8 (≈ 158 400 POI, «configuración estándar» de la Etapa 0):
  total, semillas y propagación, órdenes 1 y 2. Cada orden en un proceso nuevo que solo carga las imágenes, para que
  el pico de memoria sea el de la correlación;
- **giro**: una semilla por características, también en su proceso.

Cada cifra es la mediana de las repeticiones, con mínimo y máximo; ``dispersion = (máx − mín)/mediana``. Se comprueba
que lo cronometrado es correcto: POI válidos sobre los elegibles y RMS de ``(u, v)`` frente a la verdad.

Uso::

    python validacion/tiempos.py [--procesos 8]   # los procesos solo se usan para generar las imágenes
    python validacion/tiempos.py --rapido         # 600 × 600 px, prueba corta

Resultados en ``salida/e12/resultados.json`` (fuera de git) y resumen en la consola. No van a la línea base: dependen
del equipo.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import platform
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import cv2
import numpy as np
import scipy

RAIZ = Path(__file__).resolve().parents[1]
if str(RAIZ) not in sys.path:
    sys.path.insert(0, str(RAIZ))

from richelieu_dic import core
from richelieu_dic.dic2d import correlate, estimate_seed
from richelieu_dic.dic2d import propagation as pr
from richelieu_dic.dic2d.shape import params_from_deformation
from richelieu_dic.synthetic import (
    Affine,
    Camera,
    Translation,
    generate_speckle,
    render_irradiance,
)
from validacion.ruido_sesgo import _git, _mapa

SEMILLA = 2027
DIAMETRO = 4.0
SUBSET = 25
PASO = 8
DISPERSION_AVISO = 0.10

COMPLETA = {"lado": 4504, "tesela": 563, "pois": 20_000, "rep": 5, "rep_total": 3, "hilos": (1, 2, 4, 8, 16)}
RAPIDA = {"lado": 600, "tesela": 250, "pois": 400, "rep": 2, "rep_total": 2, "hilos": (1, 2)}


# --- Escena por teselas -----------------------------------------------------------------------------


def traccion(n: int):
    c = ((n - 1) / 2, (n - 1) / 2)
    return Translation(3.3, -2.1) + Affine.from_strain(exx=0.005, eyy=-0.0015, center=c)


def giro(n: int):
    return Affine.from_strain(rotation=math.radians(15.0), center=((n - 1) / 2, (n - 1) / 2))


ESCENAS = {"referencia": None, "traccion": traccion, "giro": giro}


@lru_cache(maxsize=1)
def _patron(n: int):
    return generate_speckle((n, n), DIAMETRO, margin=n / 3 + 20, rng=np.random.default_rng([SEMILLA, n]))


def tarea_tesela(args: dict) -> np.ndarray:
    """Irradiancia de la tesela con origen ``(x0, y0)`` y forma ``forma`` de la imagen de ``n`` px."""
    origen = Translation(-float(args["x0"]), -float(args["y0"]))
    f = ESCENAS[args["escena"]]
    d = origen if f is None else f(args["n"]) + origen
    return render_irradiance(_patron(args["n"]), d, args["forma"], Camera())


def imagen(n: int, escena: str, tesela: int, procesos: int = 1) -> np.ndarray:
    """Imagen ``uint16`` con ruido de ``n × n`` px, generada por teselas."""
    tareas = [
        {"n": n, "escena": escena, "x0": x, "y0": y, "forma": (min(tesela, n - y), min(tesela, n - x))}
        for y in range(0, n, tesela)
        for x in range(0, n, tesela)
    ]
    irr = np.empty((n, n))
    for t, a in zip(tareas, _mapa(tarea_tesela, tareas, procesos), strict=True):
        irr[t["y0"] : t["y0"] + a.shape[0], t["x0"] : t["x0"] + a.shape[1]] = a
    return Camera().digitize(irr, rng=np.random.default_rng([SEMILLA, n, list(ESCENAS).index(escena)]))


# --- Equipo y memoria -------------------------------------------------------------------------------


def pico_memoria() -> float:
    """Pico de memoria residente de este proceso (GiB) desde que arrancó."""
    if sys.platform == "win32":
        from ctypes import wintypes

        class Contadores(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                (k, ctypes.c_size_t)
                for k in (
                    "PeakWorkingSetSize",
                    "WorkingSetSize",
                    "QuotaPeakPagedPoolUsage",
                    "QuotaPagedPoolUsage",
                    "QuotaPeakNonPagedPoolUsage",
                    "QuotaNonPagedPoolUsage",
                    "PagefileUsage",
                    "PeakPagefileUsage",
                )
            ]

        c = Contadores()
        c.cb = ctypes.sizeof(c)
        proceso = ctypes.windll.kernel32.GetCurrentProcess
        proceso.restype = wintypes.HANDLE
        f = ctypes.windll.psapi.GetProcessMemoryInfo
        f.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
        if not f(proceso(), ctypes.byref(c), c.cb):
            raise OSError("GetProcessMemoryInfo ha fallado")
        return c.PeakWorkingSetSize / 2**30
    estado = Path("/proc/self/status")
    if estado.exists():  # Linux: ``ru_maxrss`` hereda el pico del proceso que lanza este; ``VmHWM`` no
        kib = next(x.split()[1] for x in estado.read_text().splitlines() if x.startswith("VmHWM:"))
        return int(kib) / 2**20
    import resource

    pico = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return pico / (2**30 if sys.platform == "darwin" else 2**20)


def _procesador() -> str:
    try:
        if sys.platform == "win32":
            import winreg

            clave = r"HARDWARE\DESCRIPTION\System\CentralProcessor\0"
            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, clave) as k:
                return str(winreg.QueryValueEx(k, "ProcessorNameString")[0]).strip()
        for linea in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
            if linea.startswith("model name"):
                return linea.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def _energia() -> str:
    if sys.platform != "win32":
        return "no consultada"
    b = subprocess.run(["powercfg", "/getactivescheme"], check=False, capture_output=True).stdout
    texto = b.decode("oem", errors="replace")
    return texto[texto.find("(") + 1 : texto.rfind(")")] if "(" in texto else texto.strip() or "desconocida"


def equipo() -> dict:
    return {
        "procesador": _procesador(),
        "hilos_logicos": os.cpu_count(),
        "sistema": platform.platform(),
        "plan_energia": _energia(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "opencv": cv2.__version__,
        "core": core._core.version() if core.HAVE_CORE else None,
    }


# --- Medidas ------------------------------------------------------------------------------------------


def cronometra(f, rep: int) -> tuple[object, dict]:
    """Último resultado de ``f`` y mediana, mínimo, máximo y dispersión de ``rep`` ejecuciones (s)."""
    ts = []
    for _ in range(rep):
        t = time.perf_counter()
        out = f()
        ts.append(time.perf_counter() - t)
    return out, resumen(ts)


def resumen(ts) -> dict:
    m = float(np.median(ts))
    return {"s": m, "min": min(ts), "max": max(ts), "dispersion": (max(ts) - min(ts)) / m, "rep": len(ts)}


def roi_central(n: int) -> np.ndarray:
    """Cuadrado central con el 50 % del área."""
    lado = round(n / math.sqrt(2))
    a = (n - lado) // 2
    roi = np.zeros((n, n), dtype=bool)
    roi[a : a + lado, a : a + lado] = True
    return roi


def _lote(n: int, pois: int, order: int):
    """POI al azar y su inicio: la verdad más ruido de 0,1 px en ``u`` y ``v``."""
    rng = np.random.default_rng([SEMILLA, pois])
    x, y = (rng.integers(60, n - 60, pois).astype(np.float64) for _ in range(2))
    p0 = params_from_deformation(traccion(n), x, y, order)
    p0[:, :2] += rng.normal(0.0, 0.1, (pois, 2))
    return x, y, p0


def medir_nucleo(ref, cur, cfg: dict) -> dict:
    """Prefiltro, IC-GN por POI y reparto en hilos."""
    n, pois = ref.shape[0], cfg["pois"]
    f, g = ref.astype(np.float64), cur.astype(np.float64)
    B = core._core.BSplineImage
    out = {"prefiltro": [], "icgn": [], "hilos": []}
    for grado in (3, 5):
        fb, t = cronometra(lambda grado=grado: B(f, grado), cfg["rep"])
        out["prefiltro"].append({"grado": grado, **t})
        gb = B(g, grado)
        for order in (1, 2):
            x, y, p0 = _lote(n, pois, order)
            r, t = cronometra(
                lambda a=(fb, gb, x, y, p0, SUBSET, order): core._core.icgn_batch(*a), cfg["rep"]
            )
            out["icgn"].append(
                {
                    "grado": grado,
                    "orden": order,
                    "us_por_poi": 1e6 * t["s"] / pois,
                    "iteraciones": float(np.mean(r[2])),
                    "validos": float(np.mean(r[3] == 0)),
                    **t,
                }
            )
            if grado == 3 and order == 1:
                for h in cfg["hilos"]:
                    out["hilos"].append({"hilos": h, **_en_hilos(fb, gb, x, y, p0, h, cfg["rep"])})
    base = out["hilos"][0]["s"]
    for h in out["hilos"]:
        h["aceleracion"] = base / h["s"]
    return out


def _en_hilos(fb, gb, x, y, p0, hilos: int, rep: int) -> dict:
    trozos = np.array_split(np.arange(x.size), 4 * hilos)
    with ThreadPoolExecutor(hilos) as ex:

        def f():
            return list(ex.map(lambda i: core._core.icgn_batch(fb, gb, x[i], y[i], p0[i], SUBSET, 1), trozos))

        return cronometra(f, rep)[1]


def medir_correlate(ref, cur, order: int, cfg: dict) -> dict:
    """``correlate`` completo y sus partes. El pico se lee tras la primera correlación, antes de lo demás."""
    n = ref.shape[0]
    roi = roi_central(n)
    antes = pico_memoria()
    r, t1 = cronometra(lambda: correlate(ref, cur, roi, subset=SUBSET, step=PASO, order=order), 1)
    pico = pico_memoria()
    ts = [t1["s"]]
    for _ in range(cfg["rep_total"] - 1):
        ts.append(
            cronometra(lambda: correlate(ref, cur, roi, subset=SUBSET, step=PASO, order=order), 1)[1]["s"]
        )
    f, g = ref.astype(np.float64), cur.astype(np.float64)
    grid = pr.make_grid(ref.shape, subset=SUBSET, step=PASO, roi=roi)
    (s, p0, res), t_sem = cronometra(lambda: pr.auto_seeds(f, g, grid, order=order), cfg["rep_total"])
    _, t_prop = cronometra(lambda: pr.propagate(f, g, grid, s, p0, order=order), cfg["rep_total"])
    ok = (r.status == 0) & grid.eligible
    u, v = traccion(n).displacement(r.x[ok], r.y[ok])
    elegibles = int(grid.eligible.sum())
    return {
        "orden": order,
        "elegibles": elegibles,
        "validos": float(ok.sum() / elegibles),
        "rms": float(np.sqrt(np.mean((r.u[ok] - u) ** 2 + (r.v[ok] - v) ** 2))),
        "metodo_semilla": [q.method for q in res],
        "correlate": resumen(ts),
        "us_por_poi": 1e6 * float(np.median(ts)) / elegibles,
        "semillas": t_sem,
        "propagacion": t_prop,
        "pico_antes_gib": antes,
        "pico_gib": pico,
    }


def medir_giro(ref, cur, cfg: dict) -> dict:
    """Semilla por características en el centro (D-062)."""
    n = ref.shape[0]
    x = y = n // 2
    antes = pico_memoria()
    r, t = cronometra(lambda: estimate_seed(ref, cur, x, y), cfg["rep_total"])
    u, v = giro(n).displacement(np.array([float(x)]), np.array([float(y)]))
    return {
        "metodo": r.method,
        "inliers": r.quality,
        "error": float(math.hypot(r.p[0] - u[0], r.p[1] - v[0])),
        "estimate_seed": t,
        "pico_antes_gib": antes,
        "pico_gib": pico_memoria(),
    }


def medir(parte: str, out: Path, cfg: dict) -> dict:
    """Una parte de la campaña con las imágenes ya guardadas en ``out``."""
    ref = np.load(out / "referencia.npy")
    if parte == "giro":
        return medir_giro(ref, np.load(out / "giro.npy"), cfg)
    cur = np.load(out / "traccion.npy")
    if parte == "nucleo":
        return medir_nucleo(ref, cur, cfg)
    return medir_correlate(ref, cur, int(parte.removeprefix("orden")), cfg)


PARTES = ("nucleo", "orden1", "orden2", "giro")


def campana(cfg: dict = COMPLETA, procesos: int = 1, out: Path = RAIZ / "salida" / "e12") -> dict:
    """Genera las imágenes y mide cada parte en un proceso nuevo, una detrás de otra."""
    if not core.HAVE_CORE:
        raise RuntimeError("los tiempos se miden con el núcleo C++ compilado")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    for escena in ESCENAS:
        np.save(out / f"{escena}.npy", imagen(cfg["lado"], escena, cfg["tesela"], procesos))
    res = {
        "commit": _git(),
        "fecha": time.strftime("%Y-%m-%d"),
        "equipo": equipo(),
        "configuracion": cfg,
        "generar_s": time.perf_counter() - t0,
    }
    for parte in PARTES:
        p = subprocess.run(
            [sys.executable, str(Path(__file__).resolve()), "--medir", parte, "--out", str(out)]
            + ["--cfg", json.dumps(cfg)],
            check=False,
            capture_output=True,
            text=True,
        )
        if p.returncode != 0:
            raise RuntimeError(f"la parte {parte} ha fallado:\n{p.stderr}")
        res[parte] = json.loads(p.stdout.strip().splitlines()[-1])
    res["total_s"] = time.perf_counter() - t0
    return res


def dispersas(res, ruta: str = "") -> list[str]:
    """Medidas cuya dispersión pasa de ``DISPERSION_AVISO``."""
    fuera = []
    if isinstance(res, dict):
        if res.get("dispersion", 0.0) > DISPERSION_AVISO:
            fuera.append(f"{ruta} ({100 * res['dispersion']:.0f} %)")
        for k, v in res.items():
            fuera += dispersas(v, f"{ruta}/{k}" if ruta else k)
    elif isinstance(res, list):
        for k, v in enumerate(res):
            fuera += dispersas(v, f"{ruta}[{k}]")
    return fuera


def tabla(res: dict) -> str:
    e, c, nuc = res["equipo"], res["configuracion"], res["nucleo"]
    li = [
        f"{e['procesador']}, {e['hilos_logicos']} hilos, {e['sistema']}, plan «{e['plan_energia']}»",
        f"Imagen de {c['lado']} px · commit {res['commit']} · generar {res['generar_s']:.0f} s",
        "",
        "| Medida | Mediana | Mín.–máx. | Nota |",
        "| --- | --- | --- | --- |",
    ]
    for p in nuc["prefiltro"]:
        li.append(f"| Prefiltro, grado {p['grado']} | {p['s']:.3f} s | {p['min']:.3f}–{p['max']:.3f} | |")
    for p in nuc["icgn"]:
        k = 1e6 / c["pois"]
        li.append(
            f"| IC-GN, grado {p['grado']}, orden {p['orden']} | {p['us_por_poi']:.0f} µs/POI | "
            f"{k * p['min']:.0f}–{k * p['max']:.0f} | {p['iteraciones']:.2f} it.; {100 * p['validos']:.2f} % |"
        )
    for p in nuc["hilos"]:
        li.append(
            f"| IC-GN en {p['hilos']} hilos | {p['s']:.2f} s | {p['min']:.2f}–{p['max']:.2f} | "
            f"×{p['aceleracion']:.2f} |"
        )
    for o in ("orden1", "orden2"):
        r = res[o]
        for nombre, k in (
            ("correlate", "correlate"),
            ("semillas", "semillas"),
            ("propagación", "propagacion"),
        ):
            q = r[k]
            li.append(f"| {nombre}, {o} | {q['s']:.2f} s | {q['min']:.2f}–{q['max']:.2f} | |")
        li.append(
            f"| {o}: {r['elegibles']} POI | {r['us_por_poi']:.0f} µs/POI | | válidos {100 * r['validos']:.3f} %, "
            f"RMS {r['rms']:.4f} px, pico {r['pico_gib']:.2f} GiB (antes {r['pico_antes_gib']:.2f}) |"
        )
    g = res["giro"]
    q = g["estimate_seed"]
    li.append(
        f"| Semilla con giro de 15° ({g['metodo']}) | {q['s']:.2f} s | {q['min']:.2f}–{q['max']:.2f} | "
        f"{g['inliers']:.0f} parejas, error {g['error']:.3f} px, pico {g['pico_gib']:.2f} GiB |"
    )
    d = dispersas(res)
    li += ["", "Dispersión > 10 %: " + (", ".join(d) if d else "ninguna")]
    return "\n".join(li)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rapido", action="store_true")
    ap.add_argument("--procesos", type=int, default=1, help="procesos para generar las imágenes")
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e12")
    ap.add_argument("--medir", choices=PARTES, help=argparse.SUPPRESS)  # uso interno: un proceso por parte
    ap.add_argument("--cfg", type=json.loads, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.medir:
        print(json.dumps(medir(a.medir, a.out, a.cfg), allow_nan=False))
        return
    res = campana(RAPIDA if a.rapido else COMPLETA, a.procesos, a.out)
    (a.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(tabla(res))


if __name__ == "__main__":
    main()
