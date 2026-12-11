"""Campaña E-9 (T-17): MIG frente al ruido estático y umbral provisional de R-S5 (D-052).

Relación de Pan, Lu y Xie (2010, ec. 4 y 6): ``σ_u ≈ k·σ_ruido/MIG`` con ``k₀ = √2/N`` (0,0566 con subset 25).
Aquí se mide ``k`` en pares estáticos (misma escena, ruido independiente) correlacionados con ``dic2d.correlate``
en su configuración por defecto (subset 25, paso 8, orden 1, B-spline cúbica):

- ``MIG``: ``dic2d.mig`` de la imagen de referencia (con su ruido, como se mediría en un ensayo).
- ``σ_ruido = std(I₂ − I₁)/√2``: ruido equivalente por imagen del par. Vale también si una de las dos no tiene
  ruido, porque ``σ_u`` depende de ``√(σ₁² + σ₂²) = std(I₂ − I₁)``.
- ``σ_u = √((var u + var v)/2)`` sobre los POI con estado 0 (desplazamiento verdadero nulo y uniforme).

Sintéticas de 256 × 256 px: diámetro de mota 3, 4, 5 y 7 px; cobertura 0,20, 0,34 y 0,45; contraste
(``i_white − i_black``) 0,75, 0,50 y 0,25; ruido ×0,5, ×1 y ×2 (``full_well`` 40 000, 10 000 y 2 500 e⁻ con 12 bit);
3 patrones por configuración. **Conformes** (R-S1 a R-S3): diámetro 3–5 px, fracción oscura de la irradiancia
40–60 % y contraste ≥ 0,5. Sobre ellos, ``k`` (mediana y banda P5–P95) y el umbral provisional
``MIG/σ_ruido ≥ k_P95/σ_objetivo`` con σ_objetivo = 0,02 px (R-U1) y, como información, 0,01 px (A-7).

DIC Challenge (si hay datos): pares estáticos de la 1.0 (Sample3, Sample6, Sample7: referencia frente a la imagen
sin desplazamiento) y de la 2.0 (Star2, Star4, Star5, Star6: referencia frente a la imagen de ruido, recorte central
de 512 px de ancho) y, como información, la Sample16 experimental (traslaciones; ruido nominal 0,26 GL, σ_u
espacial de ``u − ū`` y ``v − v̄``). Se comprueba si su ``k`` cae en la banda de las sintéticas.

Uso::

    python validacion/mig_umbral.py              # campaña completa (≈ 2 min)
    python validacion/mig_umbral.py --rapido     # prueba corta, sin el Challenge

Resultados en ``salida/e9/resultados.json`` (fuera de git) y tablas en la consola.
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from richelieu_dic import core
from richelieu_dic.dic2d import correlate, mig, mig_12bit
from richelieu_dic.synthetic import Camera, dark_fraction, generate_speckle
from richelieu_dic.synthetic.render import render_irradiance

try:
    from validacion import datos
except ImportError:  # ejecutado como script: validacion/ está en sys.path
    import datos

RAIZ = Path(__file__).resolve().parents[1]
SUBSET = 25
K0 = math.sqrt(2.0) / SUBSET
DIAMETROS = (3.0, 4.0, 5.0, 7.0)
COBERTURAS = (0.20, 0.34, 0.45)
NIVEL_MEDIO = 0.475  # (i_white + i_black)/2 del patrón por defecto (0,85 y 0,10)
CONTRASTES = (0.75, 0.50, 0.25)
POZOS = {0.5: 40000.0, 1.0: 10000.0, 2.0: 2500.0}  # factor de ruido → full_well (con 12 bit)
REFERENCIA = {"diametro": 4.0, "cobertura": 0.34, "contraste": 0.75, "ruido": 1.0}
OBJETIVOS = (0.02, 0.01)  # px: R-U1 y, como información, A-7
OSCURA = (0.40, 0.60)  # R-S2
CONTRASTE_MIN = 0.5  # R-S3
DIAMETRO_MAX = 5.0  # R-S1
ANCHO_STAR = 512


def sigma_ruido(a, b) -> float:
    """Ruido equivalente por imagen de un par estático: ``std(b − a)/√2``."""
    d = np.asarray(b, dtype=np.float64) - np.asarray(a, dtype=np.float64)
    return float(d.std() / math.sqrt(2.0))


def sigma_u(res, u_ref=None, v_ref=None) -> tuple[float, float]:
    """``(√((var u + var v)/2), fracción de POI con estado 0)``; sin verdad, respecto a la media espacial."""
    ok = res.status == 0
    u = res.u[ok] - (np.mean(res.u[ok]) if u_ref is None else u_ref)
    v = res.v[ok] - (np.mean(res.v[ok]) if v_ref is None else v_ref)
    if u_ref is None:
        s2 = 0.5 * (u.var() + v.var())
    else:
        s2 = 0.5 * (np.mean(u**2) + np.mean(v**2))
    return float(math.sqrt(s2)), float(ok.mean())


def conforme(diametro: float, oscura: float, contraste: float) -> bool:
    return (
        diametro <= DIAMETRO_MAX and OSCURA[0] <= oscura <= OSCURA[1] and contraste >= CONTRASTE_MIN - 1e-12
    )


def par(a, b) -> dict:
    """Mide un par estático: MIG de ``a``, ``σ_ruido``, ``σ_u`` y ``k``."""
    m = mig(a)
    sn = sigma_ruido(a, b)
    su, frac = sigma_u(correlate(a, b))
    return {"mig": m, "sigma_ruido": sn, "sigma_u": su, "k": su * m / sn, "validos": frac}


def campana_sintetica(size=256, patrones=3, semilla=2026, diametros=DIAMETROS, coberturas=COBERTURAS,
                      contrastes=CONTRASTES, ruidos=tuple(POZOS), progreso=False) -> list[dict]:  # fmt: skip
    configs = [(d, c, k) for d in diametros for c in coberturas for k in contrastes]
    seqs = np.random.SeedSequence(semilla).spawn(len(configs) * patrones)
    filas = []
    t0 = time.perf_counter()
    for i, (d, cov, con) in enumerate(configs):
        for j in range(patrones):
            seq = seqs[i * patrones + j]
            s_pat, s_ruido = seq.spawn(2)
            pattern = generate_speckle(
                (size, size), d, coverage=cov, i_white=NIVEL_MEDIO + con / 2, i_black=NIVEL_MEDIO - con / 2,
                rng=np.random.default_rng(s_pat),
            )  # fmt: skip
            ideal = render_irradiance(pattern, None, (size, size), Camera())
            oscura = dark_fraction(ideal, pattern)
            rngs = s_ruido.spawn(len(ruidos))
            for f, sr in zip(ruidos, rngs, strict=True):
                cam = Camera(full_well=POZOS[f])
                ra, rb = (np.random.default_rng(x) for x in sr.spawn(2))
                a, b = cam.digitize(ideal, rng=ra), cam.digitize(ideal, rng=rb)
                fila = {"diametro": d, "cobertura": cov, "contraste": con, "ruido": f, "patron": j,
                        "oscura": oscura, "conforme": conforme(d, oscura, con), **par(a, b)}  # fmt: skip
                filas.append(fila)
                if progreso:
                    print(
                        f"[{time.perf_counter() - t0:5.0f} s] d={d:.0f} cob={cov:.2f} con={con:.2f} ruido×{f} "
                        f"p{j}: MIG {fila['mig']:6.1f} σn {fila['sigma_ruido']:5.1f} σu {fila['sigma_u']:.4f} "
                        f"k {fila['k']:.3f} {'C' if fila['conforme'] else '-'}",
                        flush=True,
                    )
    return filas


def resumen(filas: list[dict]) -> dict:
    """``k`` (mediana y P5–P95) de los conformes y umbral provisional de MIG/σ_ruido (y en DN/px, cámara por defecto)."""
    conf = [f for f in filas if f["conforme"]]
    if not conf:
        raise ValueError("ninguna configuración conforme (R-S1 a R-S3)")
    k = np.array([f["k"] for f in conf])
    k50, k5, k95 = (float(np.percentile(k, q)) for q in (50, 5, 95))
    ref = [f for f in filas if all(f[c] == v for c, v in REFERENCIA.items())]
    sn_ref = float(np.median([f["sigma_ruido"] for f in ref])) if ref else None
    umbral = {}
    for obj in OBJETIVOS:
        r = k95 / obj
        umbral[f"{obj:g}"] = {
            "mig_sobre_sigma": r,
            "mig_dn_px_camara_defecto": None if sn_ref is None else r * sn_ref,
        }
    no_conf = [f["k"] for f in filas if not f["conforme"]]
    return {
        "n_conformes": len(conf),
        "n_total": len(filas),
        "k_mediana": k50,
        "k_p5": k5,
        "k_p95": k95,
        "k_min": float(k.min()),
        "k_max": float(k.max()),
        "k0_teorico": K0,
        "k_no_conformes_max": float(max(no_conf)) if no_conf else None,
        "sigma_ruido_referencia": sn_ref,
        "umbral": umbral,
    }


def _star_recorte(img):
    w = img.shape[1]
    c0 = (w - ANCHO_STAR) // 2
    return img[:, c0 : c0 + ANCHO_STAR]


def campana_challenge(banda: tuple[float, float] | None = None, progreso=False, solo=None) -> list[dict]:
    """Pares estáticos del Challenge y la Sample16 (informativa). ``solo``: lista de identificadores."""
    if not datos.hay_datos():
        return []
    filas = []

    def anota(fila):
        fila["mig_12bit"] = mig_12bit(fila["mig"], 8)
        comparable = fila.pop("comparable", True)
        fila["en_banda"] = (
            None if banda is None or not comparable else bool(banda[0] <= fila["k"] <= banda[1])
        )
        filas.append(fila)
        if progreso:
            print(f"  {fila['id']:9s} MIG {fila['mig']:6.2f} DN/px (12 bit: {fila['mig_12bit']:6.1f}) "
                  f"σn {fila['sigma_ruido']:.3f} σu {fila['sigma_u']:.4f} k {fila['k']:.3f}", flush=True)  # fmt: skip

    for c in datos.catalogo_challenge_1(con_verdad_tabular=False):
        if solo is not None and c.id not in solo:
            continue
        if c.id in ("Sample3", "Sample6", "Sample7"):
            img0 = c.imagenes[0]
            t = img0.verdad
            assert (t.u, t.v) == (0.0, 0.0), (c.id, img0.nombre)
            anota({"id": c.id, "tipo": "par estático", "ruido_nominal_gl": c.ruido_gl,
                   **par(c.cargar_referencia(), c.cargar(img0.nombre))})  # fmt: skip
        elif c.id == "Sample16":
            # Sin par estático: σ_u espacial de cinco traslaciones (0,1 a 0,5 px) con el ruido nominal. No es
            # comparable: σ_u crece con el desplazamiento (error sistemático, no ruido); se registra como aviso.
            ref = c.cargar_referencia()
            sus = [sigma_u(correlate(ref, c.cargar(im.nombre)))[0] for im in c.imagenes[:5]]
            m = mig(ref)
            sn = float(c.ruido_gl)
            su = float(np.sqrt(np.mean(np.square(sus))))
            anota({"id": c.id, "tipo": "experimental, ruido nominal (no comparable)", "ruido_nominal_gl": sn,
                   "mig": m, "sigma_ruido": sn, "sigma_u": su, "k": su * m / sn, "validos": None,
                   "sigma_u_por_imagen": sus, "comparable": False})  # fmt: skip
    for c in datos.catalogo_challenge_2():
        if c.imagen_ruido is None or (solo is not None and c.id not in solo):
            continue
        a = _star_recorte(c.cargar_referencia())
        b = _star_recorte(c.cargar(c.imagen_ruido))
        anota({"id": c.id, "tipo": "par estático (recorte central)", "ruido_nominal_gl": None, **par(a, b)})
    return filas


def _git() -> str:
    try:
        run = {"cwd": RAIZ, "capture_output": True, "text": True}
        sha = subprocess.run(["git", "rev-parse", "HEAD"], check=False, **run).stdout.strip()
        sucio = subprocess.run(["git", "status", "--porcelain"], check=False, **run).stdout
        return sha + ("+cambios" if sucio.strip() else "")
    except OSError:
        return "desconocido"


def campana(size=256, patrones=3, semilla=2026, challenge=True, rapido=False, progreso=False) -> dict:
    t0 = time.perf_counter()
    kw = {}
    if rapido:
        kw = {"diametros": (4.0,), "coberturas": (0.34,), "contrastes": (0.75,)}
    filas = campana_sintetica(size, patrones, semilla, progreso=progreso, **kw)
    res = resumen(filas)
    ch = campana_challenge((res["k_p5"], res["k_p95"]), progreso=progreso) if challenge else []
    return {
        "campana": "E-9",
        "parametros": {
            "size": size,
            "patrones": patrones,
            "semilla": semilla,
            "subset": SUBSET,
            "paso": 8,
            "orden": 1,
            "grado": 3,
            "diametros": kw.get("diametros", DIAMETROS),
            "coberturas": kw.get("coberturas", COBERTURAS),
            "contrastes": kw.get("contrastes", CONTRASTES),
            "pozos": POZOS,
            "referencia": REFERENCIA,
            "conforme": {"diametro_max": DIAMETRO_MAX, "oscura": OSCURA, "contraste_min": CONTRASTE_MIN},
            "operador": "diferencias centrales",
            "sigma_ruido": "std(I2 - I1)/sqrt(2)",
        },
        "resumen": res,
        "sinteticas": filas,
        "challenge": ch,
        "entorno": {
            "commit": _git(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "core": core._core.version() if core.HAVE_CORE else None,
            "plataforma": platform.platform(),
        },
        "tiempo_s": time.perf_counter() - t0,
    }


def tabla(res: dict) -> str:
    """Tabla por diámetro y contraste (todas las coberturas y ruidos): MIG medio y ``k`` (mediana, mín., máx.)."""
    filas = ["| Diámetro (px) | Contraste | MIG (DN/px) | k mediana | k mín. | k máx. | Conformes |",
             "| --- | --- | --- | --- | --- | --- | --- |"]  # fmt: skip
    sint = res["sinteticas"]
    for d in sorted({f["diametro"] for f in sint}):
        for c in sorted({f["contraste"] for f in sint}, reverse=True):
            g = [f for f in sint if f["diametro"] == d and f["contraste"] == c]
            if not g:
                continue
            k = [f["k"] for f in g]
            filas.append(
                f"| {d:g} | {c:.2f} | {np.mean([f['mig'] for f in g]):.0f} | {np.median(k):.3f} | {min(k):.3f} | "
                f"{max(k):.3f} | {sum(f['conforme'] for f in g)}/{len(g)} |"
            )
    if res["challenge"]:
        filas += ["", "| Conjunto | Tipo | MIG (DN/px, 8 bit) | MIG (12 bit) | σ_ruido (GL) | σ_u (px) | k | En banda |",
                  "| --- | --- | --- | --- | --- | --- | --- | --- |"]  # fmt: skip
        for f in res["challenge"]:
            filas.append(
                f"| {f['id']} | {f['tipo']} | {f['mig']:.2f} | {f['mig_12bit']:.1f} | {f['sigma_ruido']:.3f} | "
                f"{f['sigma_u']:.4f} | {f['k']:.3f} | {'—' if f['en_banda'] is None else 'sí' if f['en_banda'] else 'no'} |"
            )
    return "\n".join(filas)


def main() -> None:
    if hasattr(sys.stdout, "reconfigure"):  # consola de Windows en cp1252
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--size", type=int, default=256)
    ap.add_argument("--patrones", type=int, default=3)
    ap.add_argument("--semilla", type=int, default=2026)
    ap.add_argument("--out", type=Path, default=RAIZ / "salida" / "e9")
    ap.add_argument("--sin-challenge", action="store_true")
    ap.add_argument(
        "--rapido", action="store_true", help="prueba corta: 192 px, solo el patrón de referencia"
    )
    args = ap.parse_args()
    kw = {
        "size": args.size,
        "patrones": args.patrones,
        "semilla": args.semilla,
        "challenge": not args.sin_challenge,
    }
    if args.rapido:
        kw.update(size=192, patrones=1, challenge=False, rapido=True)
    res = campana(progreso=True, **kw)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "resultados.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"\nTiempo: {res['tiempo_s']:.0f} s · commit {res['entorno']['commit']}\n")
    print(tabla(res))
    print("\nResumen:", json.dumps(res["resumen"], ensure_ascii=False, indent=1))
    print("resultados:", args.out / "resultados.json")


if __name__ == "__main__":
    main()
