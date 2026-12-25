# Requisitos de richelieu_dic para richelieu_calibration

**Fecha:** 2026-12-23 · **Etapa:** 3, T-01 · **Estado:** especificación aprobada; nada implementado todavía ·
**Partida:** richelieu_calibration en su commit `4dbd5be` (2.4.1 publicada, 2.5.0 en desarrollo)

Lo que richelieu_dic necesita de richelieu_calibration para la DIC 3D con las DMK 38UX541. Es el documento que el usuario
lleva a las sesiones de aquel repositorio. Aquí se dice **qué** se pide y **cómo se acepta**. El cómo, la numeración de sus
tareas, sus decisiones y sus versiones son de allí (D-017, D-067).

- «T-NN», «C-N», «A-N» y «E-NN» son de `docs/plan_etapa3.md`, y «D-NNN», de `docs/decisiones.md`, los dos de richelieu_dic.
  «Su D7» es una decisión del registro de richelieu_calibration.
- Las cifras con **(p)** son provisionales: se pueden endurecer, no relajar sin una decisión escrita.

## 1. Resumen

| Tarea | Qué se pide | Condición | Depende de |
| --- | --- | --- | --- |
| T-09 | Detector de círculos con numeración | C-3 | — |
| T-10 | Ajuste con círculos, excentricidad y covarianza | C-4 | T-09 |
| T-11 | Selección del modelo de distorsión | C-5 | T-10 |
| T-12 | Exportación en formato 2 y versión publicada | C-6 | T-10, T-11 |

**Qué no se pide:**
- la escala definitiva: la pone richelieu_dic con los desplazamientos del centro de mecanizado (D-068);
- la triangulación, ni la corrección de extrínsecos con speckle (D-070);
- cambios en las claves actuales del `.npz`, que siguen con su nombre, forma, tipo y valor;
- esperar al dataset f12b: este trabajo va en paralelo.

**Qué recibe allí:** los conjuntos sintéticos con verdad de la T-08, que ya existen (§13), y la toma de prueba de la T-03,
que está pendiente.

## 2. Montaje e imágenes

| Elemento | Valor |
| --- | --- |
| Cámaras | Dos DMK 38UX541: 4504 × 4504 px, 2,74 µm, monocromas |
| Ópticas, distancia y base | 35 mm, f/8, ≈ 1 m, base de ≈ 440 mm (25°) |
| Escala de imagen | ≈ 0,0755 mm/px: Ø 3 mm ≈ 40 px; Ø 6 mm ≈ 80 px; paso ≈ 159 px |
| Formato | TIFF Mono16, LZW, big-endian, con los 12 bits en los bits altos (D-064) |
| Niveles | Blanco ≤ 2700 DN en la escala de 0–4095 (D-065, D-072). La cámara satura en 4094, no en 4095 |
| Vistas | ≥ 25 pares, con inclinaciones de hasta ±30° en los dos ejes y las esquinas del campo cubiertas |
| Volumen | 340 × 340 × 60 mm |

**Desenfoque.** A f/8, la placa inclinada ±30° sale de la zona nítida: el borde se ensancha ≈ 3–5 px con la placa
centrada y hasta 8,5 px en los peores círculos de los conjuntos de §13 (D-078). El detector
debe seguir dentro de C-3 en ese caso o declarar una σ mayor en esos círculos.

## 3. Patrón y marco (D-069)

Placa de 300 × 250 mm con 21 × 17 círculos negros sobre fondo blanco, paso de 12 mm: 354 de Ø 3 mm y 3 marcas de Ø 6 mm. Está
impresa sobre CFRP y **sin certificar**: su geometría se estima en el ajuste.

- **Origen:** centro del primer círculo, arriba a la izquierda con la placa vista de frente.
- **X** hacia la derecha, de la marca O a la marca X. **Y** hacia abajo, contrario al sentido de O a la marca Y. **Z** hacia
  dentro de la placa. Es el criterio del marco del tablero: `X1 = Rb·Xb + t`, con `det Rb = +1`.
- **Índice** = fila · 21 + columna, desde 0. **Nominal** = `(12·columna, 12·fila, 0)` mm.
- Las coordenadas del SVG, con origen en la esquina de la placa, pasan a este marco restando (30, 29) mm.

| Círculo | Columna, fila | Índice | Coordenadas (mm) | En el SVG (mm) |
| --- | --- | --- | --- | --- |
| Primero | (0, 0) | 0 | (0, 0, 0) | (30, 29) |
| Marca Y (Ø 6 mm) | (10, 6) | 136 | (120, 72, 0) | (150, 101) |
| Marca O (Ø 6 mm) | (10, 8) | 178 | (120, 96, 0) | (150, 125) |
| Marca X (Ø 6 mm) | (13, 8) | 181 | (156, 96, 0) | (186, 125) |
| Último | (20, 16) | 356 | (240, 192, 0) | (270, 221) |

Las tres marcas solo orientan: se detectan, pero **no entran en el ajuste**. Una vista con la
numeración reflejada se rechaza con un error claro.

**Cómo se detecta un reflejo (D-075).** Ni el determinante ni el RMS lo ven: con un patrón plano, la numeración reflejada
encaja con RMS nulo y `det Rb = +1`, como si la placa se viera por detrás. Hay que comprobar que Z de la placa se aleja de la
cámara o, sin calibración, que la afinidad que lleva los puntos de la placa a la imagen tiene determinante positivo. El giro
de 180° no lo detecta ninguna de las dos: solo las marcas.

**Centro del píxel:** `(0, 0)` es el centro del píxel superior izquierdo (D-016). Un detector que use `(0,5; 0,5)` introduce
medio píxel de error en el punto principal. `cornerSubPix` ya sigue esta convención, así que
su P4 (D17) se puede cerrar: con 200 esquinas sintéticas, su ventana de 11 y sus criterios de parada, el sesgo medio + 2u es
≤ 0,0033 px por eje (T-06, `src/tests/test_pattern.py`). Da las mismas cifras con OpenCV 5.1.0 y con la
5.0.0 de su entorno. Cada esquina suelta tiene además un error de ≈ 0,017 px (1σ), sin ruido, según su
posición en el píxel y su ángulo.

## 4. T-09 · Detector de círculos

**Se pide:**
1. Círculos oscuros sobre fondo claro, en la imagen original y sin necesitar una calibración previa.
2. Refinado del centro sobre los 16 bits, sin reducir a 8.
3. Orientación por las tres marcas y numeración de §3, con la comprobación del reflejo.
4. Vistas con la placa cortada por el borde de la imagen. Los círculos que faltan se marcan como no vistos; los cortados no
   se usan. Si no se ven las marcas necesarias para numerar sin ambigüedad, la vista se rechaza con su motivo.
5. Una σ por círculo, y los parámetros de la elipse (los necesita la corrección de la excentricidad).
6. Mismo resultado bit a bit en dos ejecuciones con la misma versión.

**Aceptación (C-3; campaña E-18, en richelieu_dic):**

| Magnitud | Límite | Datos |
| --- | --- | --- |
| Sesgo del centro, frente al centro proyectado de la elipse | ≤ 0,01 px | Sintéticas, de 0 a ±30°, tres profundidades, ruido de las DMK |
| σ del centro | ≤ 0,02 px (p) | Las mismas, y las estáticas reales de la T-03 y la T-16 |
| Numeración correcta | 100 % de las vistas aceptadas | Las mismas, también con la placa cortada |

El sesgo se mide contra el centro de la elipse sin ruido, no contra la proyección del centro del círculo: la diferencia es la
excentricidad, que corrige el ajuste.

**Punto de partida:** en richelieu_estimation ya hay un detector con polaridad oscura y modo sobre la imagen original
(`estimation_core.detection`), solo de 8 bits y sin probar con imágenes reales de la placa. **Se decide allí** dónde vive el
módulo común (su D6).

## 5. T-10 · Ajuste con círculos y covarianza

**Se pide:**
1. Corrección de la excentricidad **dentro del ajuste**: cada observación se compara con el centro de la elipse que proyecta
   el círculo, con su distorsión, y no con la proyección de su centro. Sin corregir son ≈ 0,012 px a 30° con Ø 3 mm.
2. Geometría de la placa estimada, como ya se hace con el tablero, con puntos no vistos en algunas vistas.
3. Pesos según la σ de detección y tratamiento robusto de los círculos atípicos. **Ninguna vista se descarta por su RMS.**
4. La escala, como un factor común explícito. Por defecto, el patrón estimado toma el tamaño del nominal
   (`scale_source = "nominal_pattern"`).
5. Covarianza completa del ajuste y extracción de los 24 parámetros de cámara, con las unidades y el orden de §7. Al escalar
   `T` por `s`, su bloque se multiplica por `s²` y sus cruzados por `s`.

   Con el ajuste actual y un tablero sintético de 9 × 7, eso basta: σ de la base de 7,95 µm, frente a 8,15 µm de dispersión en
   185 repeticiones (D-071). Con los círculos hay que volver a comprobarlo.

**Aceptación (C-4; campaña E-19, en richelieu_dic):**

| Magnitud | Límite | Datos |
| --- | --- | --- |
| Error de longitud en 250 mm, con la escala conocida | ≤ 30 ppm (p) en todo el volumen | Imágenes sintéticas: placa nominal, con flecha y con anisotropía; sin distorsión y con cinco coeficientes |
| Error normalizado de los parámetros, `eᵀ·Cov⁻¹·e`, en los parámetros libres | Dentro del intervalo χ² del 95 % | ≥ 50 realizaciones con centros sintéticos y ruido conocido |

## 6. T-11 · Selección del modelo de distorsión

**Se pide:** comparar al menos `none`, `k1`, `k1k2`, `k1k2p1p2` y `k1k2p1p2k3`, con un criterio de información y con validación
cruzada por vistas. Con la distorsión nominal de la óptica (≈ 0,01 %, unos 0,2 px en el borde), los cinco pueden sobrar.

- El modelo elegido y la comparación quedan en el informe y en el proyecto.
- Un coeficiente no usado se exporta con valor 0, `False` en `camera_params_free` y ceros en su fila y su columna de la
  covarianza.

**Aceptación (C-5):** en la calibración real, el modelo sale de los dos criterios, que se informan. Si no coinciden, se
justifica la elección.

## 7. T-12 · Exportación: `.npz`, formato 2 (D-071)

`format_version` pasa a `2`. Las claves del formato 1 no cambian de nombre, forma, tipo ni valor. Se añaden:

| Clave | Forma y tipo | Unidad | Contenido | Si falta |
| --- | --- | --- | --- | --- |
| `camera_param_names` | `(24,)` str | — | Nombres, en este orden: `fx1 fy1 cx1 cy1 k1_1 k2_1 p1_1 p2_1 k3_1`, `fx2 fy2 cx2 cy2 k1_2 k2_2 p1_2 p2_2 k3_2`, `rx ry rz`, `tx ty tz` | error |
| `camera_params` | `(24,)` float64 | px, —, rad y mm | Valores en ese orden. Coinciden con `mtx1/2`, `dist1/2`, `R` (como vector de Rodrigues) y `T` | error |
| `camera_cov` | `(24, 24)` float64 | producto de las dos unidades | Covarianza a 1σ, multiplicada por `sigma0²`, con `T` ya escalada y **sin** la incertidumbre de la escala. Filas y columnas a cero en los parámetros fijados | error |
| `camera_params_free` | `(24,)` bool | — | `False`: fijado, no estimado | error |
| `camera_cov_dof` | escalar int32 | — | Grados de libertad del ajuste | error |
| `scale_source` | escalar str | — | `nominal_pattern` (tamaño nominal del patrón) o `reference_length` (longitud medida) | error |
| `scale_u_rel` | escalar float64 | — | Incertidumbre típica relativa (1σ) de la escala; `NaN` si no se conoce | error |
| `distortion_model` | escalar str | — | `none`, `k1`, `k1k2`, `k1k2p1p2` o `k1k2p1p2k3` | error |
| `pattern_type` | escalar str | — | `chessboard` o `circles` | error |
| `pattern_used` | `(n,)` bool | — | Puntos que entran en el ajuste, en el orden de `board_nominal`. `False` en las tres marcas de Ø 6 mm | error |
| `eccentricity_corrected` | escalar bool | — | `True` si el ajuste corrige la excentricidad de los círculos | error |
| `camera_model` | escalar str | — | Modelo de las cámaras, **sin número de serie**. Vacío si no se conoce | aviso |
| `lens_model` | escalar str | — | Modelo de las ópticas, **sin número de serie**. Vacío si no se conoce | aviso |

«Error»: richelieu_dic rechaza el fichero. «Aviso»: lo lee y lo dice.

**Reglas:**
- Se puede leer con `allow_pickle=False`: los textos son arrays de NumPy de tipo `str`, no objetos.
- `camera_cov` es simétrica y semidefinida positiva. `sigma0` es la del ajuste exportado.
- Si el ajuste no da la covarianza completa (por ejemplo, con los intrínsecos fijados), se sigue escribiendo el formato 1.
- El proyecto `.rcproj` no admite `NaN`: si `scale_u_rel` se guarda también allí, el valor desconocido es `null`.
- `scale_u_rel` **no** está dentro de `camera_cov`: richelieu_dic aplica después su propio factor de escala, y se contaría dos
  veces (D-068).
- `stereo_method`, `stereo_pairs` e `image_set_sha256` siguen identificando el ajuste y las imágenes.

**Con `pattern_type = "circles"`, además:**
- `pattern_size = [21, 17]`, y `board_nominal` y `board_points` de `(357, 3)`, en mm y en el marco de §3;
- `board_points` lleva el valor nominal en los puntos con `pattern_used = False` (sin `NaN`), y `board_points_std`, cero.

**Ejemplo de lectura:**

```python
import numpy as np

d = np.load("calibracion.npz", allow_pickle=False)
assert int(d["format_version"]) == 2
nombres = [str(n) for n in d["camera_param_names"]]
cov = d["camera_cov"]
i = nombres.index("tx")
u_tx = float(np.sqrt(cov[i, i]))          # mm, 1σ, sin la incertidumbre de la escala
```

**Aceptación (C-6):** todas las claves con su forma y tipo; `camera_params` igual a las matrices exportadas (`R` a 1e-12);
versión publicada, con su huella. richelieu_dic la comprueba con su lector en la T-13.

El lector ya existe: `richelieu_dic.stereo.load_calibration` valida todo el contrato y nombra la clave que falla (`api.md`
§5.3). Sirve para comprobar aquí un `.npz` de prueba en cuanto se exporte.

## 8. Informe de calibración (R-C6)

Con cada calibración se archiva un informe con: RMS global y por vista y cámara, residuos por punto, cobertura del campo,
modelo de distorsión y su comparación, parámetros con su incertidumbre, geometría estimada de la placa, y versiones y huellas.
Los residuos por punto y por vista pueden ir en el proyecto `.rcproj`: el `.npz` no los necesita.

## 9. Corrección pendiente en su registro: incertidumbre de la cruz (A-6)

Su D28 dice que las distancias de la cruz GOM PONTOS salen del certificado de 2012 y que no se dispone de su incertidumbre.
Vistos los certificados de 2012 y 2014 (23-12-2026):

- los dos son del **sistema de cámaras**, que usa la cruz como patrón; no son un certificado de la cruz;
- los dos declaran para la cruz una incertidumbre de **0,01 mm, sin factor k**;
- el de 2012 da como última calibración de la cruz **junio de 2006**.

La cruz sigue sirviendo solo para medir el acuerdo: veinte años sin calibrar y factor k desconocido. A 1 m, sus dianas de
Ø 32 mm tienen ≈ 1,4 px de excentricidad con 30° de inclinación, que hay que corregir para usarla.

## 10. Qué se decide allí

1. Dónde vive el detector común con richelieu_estimation (su D6).
2. Cómo se corrige la excentricidad: cónica proyectada u otro método equivalente.
3. El criterio de información, y el estimador robusto.
4. Si el tablero de ajedrez se exporta también en formato 2. Aquí se admite: `pattern_type = "chessboard"`,
   `pattern_used` todo `True` y `eccentricity_corrected = False`.
5. La versión que publica todo esto y si las entregas van por partes. La T-13 las puede aceptar una a una.

## 11. Cómo se devuelve un fallo

Con el conjunto de datos que lo reproduce, la cifra medida, el límite y la versión probada. No se corrige en richelieu_dic.

## 12. Qué está comprobado y qué no

| Afirmación | Cómo |
| --- | --- |
| Coordenadas nominales y marcas de §3 | Comparadas con las 357 del SVG de producción, en un test (T-06; `docs/patron/`) |
| Origen de `cornerSubPix` y detección del reflejo | Tests de la T-06, con sintéticas y OpenCV 5.1.0; el origen, también con la 5.0.0 |
| Orden de los 24 parámetros | Comparado con el código del ajuste actual, commit `4dbd5be` |
| Bloque de `T` escalado por `s` | Simulación con el ajuste actual y tablero de 9 × 7; código no conservado |
| Excentricidad y desenfoque | Cálculo lineal con el desenfoque del generador (T-08, D-078), sin detector |
| σ de 0,02 px alcanzable con la placa real | **Sin comprobar** (T-03, T-13) |
| Formato 2 | El lector y el evaluador, con ficheros sintéticos (T-05, T-08). **Sin exportar todavía** en richelieu_calibration |

## 13. Conjuntos de aceptación y evaluador (T-08, D-078)

Se generan en el repositorio de richelieu_dic (≈ 5 GB, unos 5 minutos) y no están en git:

```powershell
.venv\Scripts\python.exe validacion\aceptacion_calibracion.py generar
```

En `datasets\aceptacion_calibracion\` quedan cinco carpetas, cada una con su `verdad.json`:

| Carpeta | Contenido | Para |
| --- | --- | --- |
| `nominal_sin_distorsion`, `nominal_con_distorsion` | 25 pares, placa perfecta | T-09, T-10 |
| `real_sin_distorsion`, `real_con_distorsion` | 25 pares, placa con flecha, escala distinta en X y en Y y error de posición | T-09, T-10 |
| `centros_real_con_distorsion` | `centros.npz`: 50 realizaciones de centros con ruido de 0,02 px, sin imágenes | T-10, covarianza |

- **Imágenes:** `camera1image0.tiff`, `camera2image0.tiff`…, los nombres que ya empareja `calibration_files.py`. TIFF Mono16
  con los 12 bits en los bits altos (§2). Hay vistas de frente, inclinadas hasta ±30°, en las esquinas del campo y con la placa
  cortada. Las tres marcas se ven siempre. El fondo es blanco, sin bordes de la placa ni texto.
- **`centros.npz`:** `centers` `(50, 25, 2, 357, 2)` px (realización, vista, cámara, círculo en el orden de §3, `x` e `y`), con
  `NaN` en los círculos que no se ven enteros; `sigma`, `board_nominal`, `diameters`, `pattern_used` e `image_size`. Son
  centroides de la imagen de cada círculo, con su excentricidad: el ajuste la tiene que corregir.
- **`verdad.json`:** en `views[i].camera1` y `camera2`, `centroids` es lo que debe dar el detector y `centers`, la proyección del
  centro del círculo. **No debe entrar en el ajuste.**

**Evaluar** uno o varios `.npz` de formato 2 (admite una carpeta):

```powershell
.venv\Scripts\python.exe validacion\aceptacion_calibracion.py evaluar cal.npz --verdad datasets\aceptacion_calibracion\real_con_distorsion\verdad.json
```

Para la covarianza hacen falta los 50 `.npz` de las realizaciones, con los **cinco** coeficientes de distorsión libres: si se
fija uno que no es cero, los demás se sesgan y el error normalizado sube sin que la covarianza esté mal.
