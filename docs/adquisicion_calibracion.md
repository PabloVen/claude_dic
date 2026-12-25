# Protocolo de adquisición con la placa de círculos — toma de prueba (etapa 3, T-03)

**Fecha:** 2026-12-25 · **Estado:** borrador para la toma de prueba; se revisa con lo aprendido en ella ·
**Decisiones:** D-063 a D-065 (cámaras e imágenes), D-069 y D-075 (placa), D-072 (montaje)

## 1. Qué es la T-03 y qué no es

Es un **ensayo en banco**, con la placa de círculos y las dos cámaras. Sirve para comprobar que las imágenes valen antes de
la sesión larga (T-16) y da las primeras imágenes reales al detector de círculos (T-09).

- **Se hace:** 12 posiciones de la placa, con 3 pares de imágenes en cada una, y 20 pares más sin mover nada. En total,
  56 pares.
- **No hace falta:** la máquina, los LVDT ni ninguna longitud de referencia. Tampoco clavar los ángulos ni las distancias:
  bastan ± 3° y ± 5 mm.
- **No se obtiene** una calibración válida para medir. Eso es la T-16.

El plan pedía 5–8 pares, pero sus posiciones (de frente, ±15° y ±30° en los dos ejes y una cortada) ya son 10. Se añaden
dos de frente, más cerca y más lejos, para medir la nitidez en los extremos de profundidad.

## 2. Material

- Las dos cámaras DMK 38UX541 con sus ópticas de 35 mm, sobre un soporte rígido común.
- La placa de círculos impresa (300 × 250 mm).
- Un soporte para la placa que se pueda inclinar en los dos sentidos y quede firme. **Nunca en la mano.** Las pinzas no
  tapan círculos ni doblan la placa.
- Dos focos LED difusos, sin parpadeo, uno a cada lado.
- Fondo oscuro y mate detrás de la placa.
- Cinta métrica, transportador o inclinómetro (vale el del móvil) y termómetro de sala.

## 3. Montaje

```
                  placa (de frente = paralela a la línea de las cámaras)
              ───────────────
                    ╱ ╲
         1000 mm   ╱   ╲   1000 mm
                  ╱ 25° ╲
             cámara 1   cámara 2
                 ├ 440 mm ┤
```

1. **Cámara 1 a la izquierda** y cámara 2 a la derecha, mirando desde las cámaras hacia la placa. No se intercambian.
2. Separación entre los centros de las ópticas: **440 mm**.
3. Las dos cámaras apuntan al centro de la placa, a **1000 mm** de cada óptica. La placa queda entonces a unos 975 mm de la
   línea que une las cámaras.
4. **Orientación de la placa.** Hay tres círculos grandes en forma de L. En la imagen de **las dos** cámaras, uno está casi
   en el centro, otro **a su derecha** y otro **encima**. La flecha «+X» queda abajo. Si no se ven así, la placa está girada
   o la imagen, volteada en IC Capture.

   ```
         ●        ← marca Y
         ●   ●    ← marca O (centro) y marca X
   ```

5. Ninguna luz se refleja como un brillo en la placa, tampoco inclinada. Se comprueba en el paso 5.5.

## 4. Ajustes de las cámaras

Iguales en las dos y sin cambios en toda la toma:

| Ajuste | Valor |
| --- | --- |
| Formato de píxel | Mono16 |
| Imagen | Sensor completo (4504 × 4504 px), sin agrupar píxeles, voltear ni girar |
| Exposición y ganancia automáticas | Desactivadas |
| Ganancia | 0 dB |
| Gamma | 1 |
| Nivel de negro | 240 (el de las series anteriores) |
| Nitidez, reducción de ruido, tabla de intensidad, mapa de tonos | Desactivados |
| Diafragma | f/8 |
| Exposición | La del paso 5.4: múltiplo de 10 ms, para evitar el parpadeo de la red |
| Fichero | TIFF de 16 bits |

## 5. Preparación

1. **Calentamiento.** Enciende las cámaras 45–60 min antes, con la imagen en directo.
2. **Placa de frente.** Colócala paralela a la línea de las cámaras y centrada en las dos imágenes. Es la posición P01.
3. **Enfoque, en cada cámara.** Abre el diafragma al máximo y amplía un círculo del **centro** de la placa. Gira el anillo
   hasta que el borde sea lo más nítido posible. Cierra a f/8, comprueba que sigue nítido y **bloquea los dos anillos**.
   Desde aquí no se tocan.
4. **Exposición.** Ajusta la luz y el tiempo hasta que el blanco de la placa quede entre **2300 y 2650**, en la escala de
   0 a 4095. Por encima de 2700 la cámara deja de responder de forma lineal y los bordes se desplazan. Si IC Capture muestra
   valores de 0 a 65535, el objetivo es de 36 800 a 42 400. Con la misma luz de las series del 22-12-2026, serán unos 80–100 ms.
5. **Ensayo de reflejos.** Inclina la placa 30° a cada lado, hacia arriba y hacia abajo, mirando el directo. Si aparece un
   brillo, mueve los focos. Si alguna posición supera 2700, baja la exposición y usa ese valor en **todas**.
6. **Primera comprobación.** Guarda un par y pásale el comando del §7 antes de seguir.

## 6. Tomas

En cada posición: coloca la placa, espera 10 s sin caminar cerca y guarda **3 pares**. Las dos cámaras disparan con la placa
quieta; no hace falta que sea en el mismo instante.

Las direcciones son **mirando desde las cámaras**. La diferencia de profundidad entre los dos bordes de la placa sirve para
ajustar el ángulo con la cinta.

| Orden | Serie | Posición de la placa | Diferencia entre bordes | Pares |
| --- | --- | --- | --- | --- |
| 1 | P01 | De frente, centrada | 0 | 3 |
| 2 | E01 | **La misma, sin tocar nada**, un par cada 1–2 s | 0 | 20 |
| 3 | P11 | De frente, 30 mm más cerca | 0 | 3 |
| 4 | P12 | De frente, 30 mm más lejos que P01 | 0 | 3 |
| 5 | P02 | Lado derecho hacia las cámaras, 15° | 78 mm | 3 |
| 6 | P04 | Lado derecho hacia las cámaras, 30° | 150 mm | 3 |
| 7 | P03 | Lado izquierdo hacia las cámaras, 15° | 78 mm | 3 |
| 8 | P05 | Lado izquierdo hacia las cámaras, 30° | 150 mm | 3 |
| 9 | P06 | Borde superior hacia las cámaras, 15° | 65 mm | 3 |
| 10 | P08 | Borde superior hacia las cámaras, 30° | 125 mm | 3 |
| 11 | P07 | Borde inferior hacia las cámaras, 15° | 65 mm | 3 |
| 12 | P09 | Borde inferior hacia las cámaras, 30° | 125 mm | 3 |
| 13 | P10 | De frente, desplazada unos 110 mm a la derecha | 0 | 3 |

- **P02 a P09:** gira la placa alrededor de su centro, para que siga a 1000 mm.
- **P10** es la placa cortada a propósito: deben salirse de la imagen 4 o 5 columnas de círculos y **seguir viéndose los tres
  grandes**, en las dos cámaras. En el resto de posiciones se ve la placa entera.
- **A 30°, los extremos se verán borrosos.** Es normal: se calculan hasta 5 px de desenfoque en el borde más alejado del foco. No
  reenfoques; medirlo es uno de los objetivos.

## 7. Ficheros y comprobación en el momento

**Carpeta:** `datasets\placa_prueba\`, con una subcarpeta por serie. `datasets\` está fuera de git.

**Nombre:** `camera<cámara>_<serie>_<exposición en ms>_<número>.tiff`, con el número desde 0. El mismo número en las dos
cámaras es el mismo par. Ejemplo, con 90 ms:

```
datasets\placa_prueba\P01\camera1_P01_90_0.tiff
datasets\placa_prueba\P01\camera2_P01_90_0.tiff
```

**Comprobación.** Desde la carpeta del repositorio, en PowerShell y con el entorno del proyecto. Revisa todas las imágenes de
la carpeta y se puede repetir tras cada serie:

```powershell
@'
import cv2
from pathlib import Path
from richelieu_dic.io import load_camera_tiff
for f in sorted(Path("datasets/placa_prueba").rglob("*.tiff")):
    a, _ = load_camera_tiff(f)
    white = cv2.blur(a.astype("float32"), (15, 15)).max()
    sat = int((a >= 4094).sum())
    ok = a.shape == (4504, 4504) and 2000 <= white <= 2700 and sat == 0
    print("OK " if ok else "MAL", f.name, a.shape, f"blanco {white:.0f}", f"saturados {sat}")
'@ | .venv\Scripts\python.exe -
```

- `OK` pide un blanco de 2000 a 2700, 0 píxeles saturados y el tamaño completo. El margen por debajo de 2300 es para las
  posiciones inclinadas, que reciben menos luz.
- `blanco` es la zona más clara de **toda** la imagen. Si sale alto, mira si es la placa o un objeto del fondo; en ese caso,
  tápalo.
- Que todo diga `OK` no asegura el enfoque ni la orientación: eso se mira en la imagen.

## 8. Ficha de la toma

Copia esto en `datasets\placa_prueba\ficha.txt`. Los números de serie de las cámaras y los nombres se quedan ahí: **no van a
git**. Guarda también al lado la configuración de IC Capture de cada cámara.

```
Fecha y hora de inicio y fin:
Cámara 1 (izquierda) y cámara 2 (derecha), identificación:
Calentamiento (min):
Temperatura de la sala al inicio y al final (°C):
Separación entre ópticas (mm):
Distancia de cada óptica al centro de la placa en P01 (mm):
Diafragma y exposición (ms):
Ganancia, gamma y nivel de negro:
Tipo y posición de las luces:
Soporte de la placa y cómo está sujeta:
Reflejos vistos y en qué serie:
Series repetidas y motivo:
Algo tocado o golpeado durante la toma, y cuándo:
```

## 9. Lista final antes de desmontar

- [ ] 13 carpetas: P01 a P12 con 6 imágenes cada una y E01 con 40. En total, **112 imágenes**.
- [ ] Todas dicen `OK` en la comprobación.
- [ ] Los tres círculos grandes se ven en todas, con la orientación del §3.
- [ ] En P10 la placa está cortada en las dos cámaras.
- [ ] El centro de la placa está nítido en P01, en las dos cámaras.
- [ ] No hay brillos sobre los círculos.
- [ ] Enfoque, diafragma, exposición y cámaras, sin tocar desde P01. Si se tocó algo, se repite todo desde P01.
- [ ] Ficha y configuración de las cámaras guardadas.

Si una serie sale mal, repítela con el mismo nombre y anótalo en la ficha.

## 10. Qué se hace después con las imágenes

Con las imágenes en su carpeta, el resto de la T-03 se hace en el repositorio:

1. Inventario con las huellas SHA-256, en `validacion/`.
2. Comprobar la aceptación de la T-03: blanco ≤ 2700 DN, 0 píxeles saturados y las tres marcas visibles.
3. Medir el ancho del borde de los círculos en el centro (P01), en los extremos de profundidad (P11 y P12) y en las
   posiciones inclinadas, y compararlo con el del generador sintético (T-07).
4. Con E01, comprobar que no hay deriva ni parpadeo. La dispersión de los centros se medirá con el detector (T-09).
5. Copiar los pares con los nombres que empareja richelieu_calibration (`camera1image0.tiff`), para probar el detector.
6. Corregir este documento con lo aprendido.

**Queda para la T-16,** y se añadirá aquí cuando esté decidido: las ≥ 25 vistas por calibración y la referencia de longitud (T-02). La
inclinación máxima sigue siendo ±30° (T-08, D-078).

## 11. Qué está comprobado y qué no

- **Comprobado por cálculo**, con el montaje del §3 y sin distorsión: en P01 a P09, P11 y P12 las dos cámaras ven los 357
  círculos y la placa entera; en P10 ven 289 y 272 círculos y las tres marcas.
- **Comprobado con las series del 22-12-2026:** el formato de los ficheros y el comando del §7.
- **Sin comprobar:** todo lo que depende de la placa real, sobre todo los reflejos, la nitidez y la exposición necesaria.
