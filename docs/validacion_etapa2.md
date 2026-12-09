# Validación de la etapa 2 — Núcleo de correlación 2D

**Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** §1 completo (T-02); §2 a §10 pendientes · **Plan:** `docs/plan_etapa2.md`

Resumen de las campañas de validación de la etapa 2: datos, cifras, semillas y commit de cada resultado. Los
scripts están en `validacion/`, las salidas completas en `salida/` (fuera de git) y la línea base para R-T3 en
`validacion/linea_base_etapa2.json`. Una cifra que cierra una condición de salida se copia también al registro
de `plan_etapa2.md` §10.

## 1. Datos de validación (T-02)

### 1.1 Ubicación, inventario y lector

- **Datos:** `datasets/` en la raíz del repositorio, fuera de git (`.gitignore`), o la carpeta que indique
  `RDIC_DATASETS`. Contenido copiado por el usuario el 2026-12-09 desde la página del Challenge de iDICs:
  - `datasets/dic_challenge_1/2D-Challenge 1.0/`: 19 conjuntos (`Sample1` a `Sample17`, con `Sample3b` y
    `Sample11b`), el Excel de descripciones y los scripts de MATLAB de análisis de las muestras 14 y 15.
  - `datasets/dic_challenge_2/2D-Challenge 2.0/`: 6 conjuntos (`Star1` a `Star6`) y `Results/` con los
    resultados de los códigos participantes.
  - `datasets/dic_challenge_1.0.pdf` y `datasets/dic_challenge_2.0.pdf`: los artículos (Reu et al., 2018 y
    2022).
  - `datasets/stereo_dic_challenge_1/`: vacía; es para la etapa 4.
- **Inventario:** `validacion/inventario_datasets.json` (en git): 267 TIFF con SHA-256, forma, `dtype` y rango.
  Se regenera con `python validacion/datos.py inventario`. Se ha generado con tifffile y se ha contrastado con
  una lectura independiente con PIL en el PC del usuario: los 267 SHA-256, formas y rangos coinciden.
- **Lector:** `validacion/datos.py` (no forma parte del paquete ni de la API):
  - `leer_imagen`: gris con su `dtype` original, sin reescalar; aplica la paleta de las TIFF de paleta.
  - `catalogo_challenge_1()` y `catalogo_challenge_2()`: conjuntos con referencia, imágenes y verdad de
    referencia **ya convertida a la convención propia** (`convenciones.md`: `x` = columna, `y` = fila,
    desplazamiento lagrangiano, ángulos en radianes positivos de `+x` hacia `+y`).
  - `resultados_challenge_2(ruta)`: lee un CSV de `Results/`.
  - Para la verdad de las muestras 14 a 16 hace falta `openpyxl` (extra `dev`) y SciPy.
- **Tests:** `src/tests/test_validation_data.py`, marcador `data`; se omite si no hay datos (la CI no los tiene).

### 1.2 Todas las imágenes son de 8 bit

Las 267 imágenes son `uint8` de un solo canal, como dice el artículo de 2018 (todas las del 1.0) y la tabla 2
del de 2022 (todas las del 2.0). Regla (D-031): se procesan en memoria como `float64` sin reescalar; R-D1
(«nunca 8 bit») se aplica a los datos propios. El MIG y el ruido de estas imágenes están en niveles de gris de
8 bit; para compararlos con imágenes de 12 bit se multiplican por 4095/255.

### 1.3 DIC Challenge 1.0

«Ref.» es la imagen de referencia; «n» el número de imágenes deformadas. Ruido σ nominal en niveles de gris de
8 bit (tabla 1 del artículo de 2018). La verdad está en la convención propia y sus signos se han comprobado con
las imágenes (§1.6).

| Conjunto | Ref. + n | Tamaño (filas × columnas) | Ruido (GL) | Verdad de referencia | Uso |
| --- | --- | --- | --- | --- | --- |
| Sample1 (TexGen) | `trxy_s2_00` + 20 | 512 × 512 | 1,5 | Traslación `u = 0,05·k`, **`v = −0,05·k`** px | Contraste variable |
| Sample2 (TexGen) | `trs2_b8_00` + 20 | 512 × 512 | 8 | Ídem | Ruido alto |
| Sample3 (FFT) | `Sample3 Reference` + 11 | 512 × 512 | 1,5 | Traslación del nombre (`X`, `Y`): 0 a 1 px en pasos de 0,1 | **R-U1, R-U3** |
| Sample3b (FFT) | `Sample3 Reference` + 6 | 512 × 512 | — | Escalón: filas `y ≥ 256` desplazadas `v` = 0,05, 0,1, 0,2, 0,25 y 0,5 px **en y** | Discontinuidad |
| Sample4 (FFT) | `Sample 4 Reference` + 11 | 512 × 512 | 8 | Como Sample3 | Contraste 0–50 |
| Sample5 (FFT) | `Sample5 Reference` + 11 | 512 × 512 | 1,5 | Como Sample3 | Contraste distinto en cada imagen |
| Sample6 (agrupación) | `Sample 6 Reference Image` + 11 | 325 × 487 | 0,26 | Traslación `u = v = 0,1·k` (k del nombre, 0 a 10) | **R-U1, R-U3** |
| Sample7 (agrupación) | `Sample7-Reference Image` + 11 | 325 × 487 | 0,66 | Ídem | Contraste bajo |
| Sample8 (TexGen) | `rot_s1_00` + 10 | 512 × 512 | 2 | Rotación **−k°** (antihoraria en pantalla) alrededor de (256, 256) | R-U4 (información) |
| Sample9 (FFT) | `Sample9 Reference` + 10 | 512 × 512 | 2 | Ídem | R-U4 (información) |
| Sample10, Sample11 (TexGen) | `*_00` + 9 | 512 × 512 | 2 | **No disponible**: función de Fazzini y Laurent (ref. [25] del artículo) no incluida | Solo cualitativo |
| Sample11b (FFT) | `Sample11b Reference` + 5 | 512 × 512 | 1,5 | **Incompleta**: triangular; amplitud en el nombre, periodo y posición sin documentar | Solo cualitativo |
| Sample12 (exp.) | `oht_cfrp_00` + 11 | 1040 × 400 | Bajo | Ninguna (experimental) | Robustez; TIFF de paleta |
| Sample13 (exp.) | `…-000_0` + 51 | 1392 × 1040 | Bajo | Ninguna (experimental) | Etapa 6 (incremental) |
| Sample14 (FFT) | `Sample14 Reference` + 3 (L1, L3, L5) | 589 × 2048 | 5 | `u(X)` seno de periodo variable, 0,1 px; lagrangiano (§1.5) | Comparación con códigos publicados |
| Sample15 (TexGen) | `Reference` + 8 (K50 … K400) | 1000 × 2000 | 2 | `v(Y)` con discontinuidad; lagrangiano (§1.5) | Comparación con códigos publicados |
| Sample16 (exp.) | `…00000` + 10 | 325 × 487 | 0,26 | Traslación **`u = −(p_k − p_0)`**, `v = 0`, con `p` del encoder (±0,00084 px) | **R-U1, R-U3** |
| Sample17 (exp.) | `…-0000_0` + 5 | 2048 × 2448 | — | Ninguna en la descarga (fuera del plano) | Solo cualitativo |

### 1.4 DIC Challenge 2.0

Modelo booleano (Sur et al.) sin interpolación, PSF gaussiana σ = 1 px, 8 bit (tabla 2 del artículo de 2022).
Cada conjunto con ruido trae una imagen de referencia, otra sin deformar con ruido independiente (para el ruido
de medida) y la deformada. El análisis del artículo usa la **fila central** y una resolución espacial definida
como el periodo con 10 % de atenuación, ajustando un polinomio de orden 12; MEI = `n·ℓ₁₀%` (desplazamiento) y
`n·ℓ₁₀%²` (deformación).

| Conjunto | Tamaño | Campo | Ruido | Periodo λ |
| --- | --- | --- | --- | --- |
| Star1 | 501 × 2000 | `v`, amplitud 0,5 px | No (solo cuantización) | 10 → 150 px |
| Star2 | 501 × 2000 | Ídem | Heterocedástico (GRAS-50S5) | 10 → 150 px |
| Star3 | 501 × 2000 | `ε_yy`, amplitud 5 % (lagrangiana) | No | 10 → 150 px |
| Star4 | 501 × 2000 | Ídem | Sí | 10 → 150 px |
| Star5 | 501 × 4000 | `v`, 0,5 px | Sí | 10 → 300 px |
| Star6 | 501 × 4000 | `ε_yy`, 5 % | Sí | 10 → 300 px |

Verdad (provisional, `datos.Estrella`; se confirma en T-23): `v(x, y) = A cos(2π (y − y_c)/λ(x))` para
desplazamiento, con `λ` lineal en la columna y el máximo en la fila central (`y_c ≈ 250`). El artículo da
`λ(x)` (con `x` desde 1) y la amplitud, pero no la fase. La fila del máximo y el signo se han estimado con las
imágenes sin ruido de Star 1: en la fila central `v ≈ +0,4` px a la derecha, y a lo largo de una columna `v`
oscila con el periodo `λ(x)`. Para deformación se toma `∂v/∂y = A cos(…)`; está sin comprobar.

### 1.5 Verdad de las muestras 14 y 15: de euleriana a lagrangiana

Los ficheros dan el desplazamiento aplicado en coordenadas eulerianas (en los píxeles de la imagen deformada).
El DIC es lagrangiano, así que se convierte como hacen los autores en sus scripts de MATLAB:

- **Muestra 14:** `X_L = X_E − u_E` y spline cúbico *not-a-knot* de `(X_L, u_E)` evaluado en `X_E`. L5 sale de
  `Sample14Commanded.mat` (cada píxel; es L5: coincide exactamente con la columna L5 del Excel). L1 y L3 salen de
  la hoja `Sample14_EulerCorrected` del Excel (cada 5 px). Comprobación: los tres coinciden con la hoja
  lagrangiana de los autores con un error ≤ 2·10⁻⁵ px (el Excel tiene 3 cifras significativas).
- **Muestra 15:** `Y_L = Y_E − v_E` e interpolación de Hermite (PCHIP) de `(Y_L, v_E)` en `Y_E`, con los datos
  de `CommandedDisplacementLineCut.xlsx` (cada píxel, K50 a K400). La columna K250 coincide exactamente con
  `Sample15Commanded.mat`. En la parte superior `v ≈ −9,57` px: la imagen se mueve hacia arriba.

### 1.6 Signos y centros comprobados con las imágenes

Estimación independiente por correlación de fase (solo vale para signos y décimas de píxel; tiene sesgo
subpíxel). Se repite en `test_validation_data.py`.

| Conjunto | Última imagen | Medido (u, v) | Verdad adoptada | Observación |
| --- | --- | --- | --- | --- |
| Sample1 | `trxy_s2_20` (1 px) | (1,00; −0,99) | (1; −1) | La «Y» de TexGen apunta hacia arriba |
| Sample2 | `trs2_b8_20` | (1,05; −1,08) | (1; −1) | Ídem, con ruido alto |
| Sample3, 4, 5 | `…-010 X1.00 Y1.00` | (1,00; 1,00) | (1; 1) | Mismo signo que el nombre |
| Sample6, 7 | `…Y10 X10` | (1,00; 1,00) | (1; 1) | |
| Sample16 | `…00050` | (−1,01; 0,00) | (−1,0019; 0) | La mesa mueve la imagen hacia −x |
| Sample3b | `Half05`, filas ≥ 272 | (0,00; 0,50) | (0; 0,5) | Desplazamiento en y; filas 0–255 idénticas a la referencia |
| Sample8 | `rot_s1_10` | — | −10°, centro (256, 256) | Error RMS de 0,39 GL con centro 256 frente a 1,36 GL con 255,5; con +10°, 42 GL |
| Sample9 | `Sample9-10` | — | Ídem | 2,98 GL con centro 256 frente a 3,75 con 255,5 |

### 1.7 Lista cerrada para R-U1 y R-U3 (C-7)

**Sample3, Sample6 y Sample16** (D-031): traslación uniforme con verdad exacta (o, en la 16, con un encoder de
±0,00084 px), buen contraste y ruido ≤ 1,5 GL. Quedan fuera:

- Sample5, por el contraste variable.
- Sample3b, porque es un escalón.
- Sample1, 2 y 4, por ruido alto o contraste variable.
- Sample7, por el contraste bajo.

La propuesta del plan excluía la 16 por tener una verdad «nominal», pero el fichero de la mesa da las posiciones
del encoder con su exactitud, así que se incluye. Aviso: la referencia de la Sample3 parece no tener ruido (la
imagen 000 difiere de ella con σ ≈ 1,5 GL, el ruido de una sola imagen), así que su ruido de desplazamiento será
menor que el de un par real. Se informa por separado.

### 1.8 Resultados publicados disponibles (para DE-1, T-24)

- **Challenge 2.0:** `Results/` trae, para cada código participante, la línea central (cada píxel, columnas
  desde 1) de la imagen de ruido y de la deformada, con varias longitudes de subset o elemento. Hay 27 ficheros
  de desplazamiento y 27 de deformación, dos de ellos vacíos (`*_None.csv`), nombrados como en el artículo:
  `Local.Affine.X`, `Local.Quad.X`, `Global.X` y `Misc.X`. **Aviso:** las carpetas se llaman
  `DisplacementResults_Star6` y `StrainResults_Star5`, pero por su contenido son el desplazamiento de Star 5
  (amplitud ≈ 0,5 px) y la deformación de Star 6 (≈ 0,05). Con estos ficheros, la resolución espacial, el ruido
  y el MEI de los códigos publicados se pueden **recalcular** con el mismo método que para el código propio, sin
  digitalizar figuras.
- **Challenge 1.0:** las tablas 4 a 8 del artículo (ruido, sesgo, RMSE y resolución de 12 códigos en las
  muestras 14 y 15) son **imágenes** en el PDF: hay que leerlas a mano en T-24. Se dispone además de los scripts
  de MATLAB de los autores y del resultado de ejemplo del código A (`Sample14_ExampleInput_CodeA.dat`,
  `Sample15_ExampleInput_CodeA.dat`). El formato de envío fue: columnas `x, y, u, v, Exx, Eyy, Exy, coeficiente
  de correlación, estado` cada 5 px.
- **OpenCorr y DICe** (alternativa de D-030) no hacen falta para el 2.0; para el 1.0 solo si las tablas no se
  pueden leer con suficiente precisión.

### 1.9 Discrepancias y avisos encontrados

1. En la muestra 14 la referencia mide 589 × 2048 px y las tres deformadas 589 × 2049. Las 2048 primeras
   columnas de las deformadas coinciden con la referencia en la zona sin deformar (RMS 5,0 GL, igual al ruido;
   desplazadas una columna, 15,9 GL). El lector recorta a 2048.
2. El Excel de descripciones del 1.0 (`Overview`) numera distinto que las carpetas y el artículo: su
   «Sample13b» es la muestra 14 de las carpetas, su «Sample 14» la 15, su «Sample 15» la 16 y «Interpolant» la 17.
   Manda la numeración de las carpetas, que es la del artículo. El Excel da 0,026 GL de ruido para la muestra 16 y
   el artículo 0,26.
3. La muestra 12 es una TIFF de paleta (`photometric = 3`). La paleta es la identidad en gris; leída sin
   aplicarla, los índices coinciden con los niveles.
4. «Sample3 Half01 02» (muestra 3b) no figura en el artículo: toda la imagen está desplazada ≈ 0,1 px en x y la
   mitad inferior además ≈ 0,05 px en y (estimación grosera). Queda sin verdad.
5. En la muestra 3b, la mitad superior de las imágenes es idéntica bit a bit a la referencia: no lleva ruido
   añadido, aunque la tabla 1 del artículo da 1,5 GL.
6. El centro de rotación de las muestras 8 y 9 es (256, 256) en coordenadas de centro de píxel, no el centro
   geométrico de la imagen de 512 px, (255,5; 255,5). Usar este último introduce un desplazamiento falso de
   2·sin(5°)·0,71 ≈ 0,12 px con 10°.
7. El artículo de 2022 da dos fórmulas de `λ(x)` con origen distinto: `10 + 140·x/2000` con `x ∈ [1, 2000]`
   (Star 1 a 4) y `10 + 290·(x − 1)/4000` (Star 5 y 6). El lector usa `λ` lineal de 10 en la primera columna al
   valor final en la última; la diferencia es de 0,07 px como máximo. Se resuelve en T-23.

## 2. Error de interpolación (T-06, E-11)

Pendiente.

## 3. Criterio de parada y radio de convergencia (T-10, E-10)

Pendiente.

## 4. Error del generador, ruido estático y sesgo subpíxel (T-29, T-19; E-14, E-1, E-2)

Pendiente.

## 5. Ruido de deformación y deformaciones conocidas (T-20; E-3 a E-5)

Pendiente.

## 6. Resolución espacial con sinusoides (T-21, E-6)

Pendiente.

## 7. DIC Challenge 1.0 (T-22, E-7)

Pendiente.

## 8. DIC Challenge 2.0 (T-23, E-8)

Pendiente.

## 9. Comparación con los códigos publicados (T-24)

Pendiente.

## 10. Tiempos (T-27, E-12)

Pendiente.
