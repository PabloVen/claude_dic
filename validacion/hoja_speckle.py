"""Hoja A4 de speckle para la T-26: tres zonas con motas de 3, 4 y 5 px a 0,0755 mm/px.

Discos negros al azar, sin solaparse, rasterizados a 1200 ppp en 1 bit (sin tramado). Cobertura nominal del 42 %: al
imprimir, los puntos crecen y la cobertura real sube hacia el 50 % (R-S2: 40-60 %).

Uso: ``python validacion/hoja_speckle.py [--out salida/t26]``
"""

from __future__ import annotations

import argparse
import math
import zlib
from pathlib import Path

import numpy as np

PPP = 1200
MM = PPP / 25.4  # px de la trama por mm
A4 = (210.0, 297.0)
ANCHO, ALTO, X0 = 180.0, 78.0, 15.0  # zona, en mm
ZONAS = ((0.23, 24.0), (0.30, 111.0), (0.38, 198.0))  # diámetro y borde superior, en mm
COBERTURA = 0.42
VARIACION = 0.10  # diámetro uniforme en ±10 %
SEMILLA = 2026


def discos(ancho: float, alto: float, d: float, rng: np.random.Generator):
    """Centros y radios (mm) de discos que no se tocan, enteros dentro de la zona, hasta ``COBERTURA``."""
    rmax = d * (1 + VARIACION) / 2
    celda = 2 * rmax
    rejilla: dict[tuple[int, int], list[tuple[float, float, float]]] = {}
    out, area, meta = [], 0.0, COBERTURA * ancho * alto
    while area < meta:
        lote = rng.random((100_000, 3))
        for a, b, c in lote.tolist():
            r = d * (1 + VARIACION * (2 * c - 1)) / 2
            x, y = r + a * (ancho - 2 * r), r + b * (alto - 2 * r)
            i, j = int(x / celda), int(y / celda)
            if any(
                (x - q[0]) ** 2 + (y - q[1]) ** 2 < (r + q[2]) ** 2
                for di in (-1, 0, 1)
                for dj in (-1, 0, 1)
                for q in rejilla.get((i + di, j + dj), ())
            ):
                continue
            rejilla.setdefault((i, j), []).append((x, y, r))
            out.append((x, y, r))
            area += math.pi * r * r
            if area >= meta:
                break
    return np.array(out)


def trama(ancho: float, alto: float, q: np.ndarray) -> np.ndarray:
    """Imagen booleana (True = negro) de los discos a ``PPP``."""
    h, w = round(alto * MM), round(ancho * MM)
    im = np.zeros((h, w), dtype=bool)
    for x, y, r in (q * MM).tolist():
        c0, c1 = max(0, int(x - r)), min(w, int(x + r) + 2)
        f0, f1 = max(0, int(y - r)), min(h, int(y + r) + 2)
        yy, xx = np.ogrid[f0:f1, c0:c1]
        im[f0:f1, c0:c1] |= (xx + 0.5 - x) ** 2 + (yy + 0.5 - y) ** 2 <= r * r
    return im


def zonas() -> list[np.ndarray]:
    return [
        trama(ANCHO, ALTO, discos(ANCHO, ALTO, d, np.random.default_rng([SEMILLA, k])))
        for k, (d, _) in enumerate(ZONAS)
    ]


def pdf(tramas: list[np.ndarray]) -> bytes:
    pt = 72 / 25.4

    def texto(x, y, s, cuerpo=9):
        s = s.encode("cp1252").replace(b"(", b"\\(").replace(b")", b"\\)")
        return b"BT /F1 %d Tf %.3f %.3f Td (%s) Tj ET\n" % (cuerpo, x * pt, (A4[1] - y) * pt, s)

    c = b"0 g 0 G\n"
    c += texto(X0, 13, "Speckle para la T-26. Imprimir al 100 % (tamaño real), en negro y en papel mate.", 10)
    for k, (d, y) in enumerate(ZONAS):
        px = round(d / 0.0755)
        c += texto(
            X0, y - 2, f"Zona {k + 1}: motas de {d:.2f} mm ({px} px a 0,0755 mm/px)".replace(".", ",", 1)
        )
        c += b"q %.4f 0 0 %.4f %.4f %.4f cm /Im%d Do Q\n" % (
            *(ANCHO * pt, ALTO * pt, X0 * pt, (A4[1] - y - ALTO) * pt),
            k,
        )
    y = 284.0
    c += b"0.6 w\n"
    for a, b, e, f in ((X0, y, X0 + 100, y), (X0, y - 2, X0, y + 2), (X0 + 100, y - 2, X0 + 100, y + 2)):
        c += b"%.4f %.4f m %.4f %.4f l S\n" % (a * pt, (A4[1] - b) * pt, e * pt, (A4[1] - f) * pt)
    c += texto(X0 + 104, y + 1, "Control de escala: 100,0 mm entre las dos marcas")

    im = b" ".join(b"/Im%d %d 0 R" % (k, 6 + k) for k in range(len(tramas)))
    objs = [
        b"<< /Type /Catalog /Pages 2 0 R /ViewerPreferences << /PrintScaling /None >> >>",
        b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
        b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %.4f %.4f] /Contents 5 0 R /Resources "
        b"<< /Font << /F1 4 0 R >> /XObject << %s >> >> >>" % (A4[0] * pt, A4[1] * pt, im),
        b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
        b"<< /Length %d >>\nstream\n%s\nendstream" % (len(c), c),
    ]
    for t in tramas:
        z = zlib.compress(np.packbits(~t, axis=1).tobytes(), 9)  # DeviceGray: 1 = blanco
        objs.append(
            b"<< /Type /XObject /Subtype /Image /Width %d /Height %d /ColorSpace /DeviceGray "
            b"/BitsPerComponent 1 /Interpolate false /Filter /FlateDecode /Length %d >>\nstream\n%s\nendstream"
            % (t.shape[1], t.shape[0], len(z), z)
        )
    out, pos = b"%PDF-1.6\n%\xe2\xe3\xcf\xd3\n", []
    for k, o in enumerate(objs, 1):
        pos.append(len(out))
        out += b"%d 0 obj\n%s\nendobj\n" % (k, o)
    x = len(out)
    out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1)
    out += b"".join(b"%010d 00000 n \n" % p for p in pos)
    return out + b"trailer\n<< /Size %d /Root 1 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objs) + 1, x)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "salida" / "t26")
    args = ap.parse_args()
    t = zonas()
    for (d, _), a in zip(ZONAS, t, strict=True):
        print(f"motas de {d:.2f} mm: cobertura {100 * a.mean():.1f} %, trama {a.shape[1]} x {a.shape[0]}")
    args.out.mkdir(parents=True, exist_ok=True)
    ruta = args.out / "speckle_T26_A4.pdf"
    ruta.write_bytes(pdf(t))
    print(ruta, f"{ruta.stat().st_size / 1e6:.1f} MB")
