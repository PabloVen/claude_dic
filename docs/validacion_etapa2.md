# Validación de la etapa 2 — Núcleo de correlación 2D

**Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** completo, §1 a §15 (T-02, T-06, T-10, T-12, T-17 a T-24 y T-26 a T-28) · **Plan:** `docs/plan_etapa2.md`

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
  Solo cubre el DIC Challenge; las imágenes de la cámara (`datasets/camara/`, `datasets/dmk38ux541/`) quedan fuera;
  las series de la T-26 tienen el suyo (`inventario_dmk38ux541.json`, §13.1).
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

Verdad (`datos.Estrella`, confirmada en T-23; §8.1 y D-058):
- **Desplazamiento:** `v(X, Y) = A cos(2π (Y − 250)/λ(X))`.
- **Deformación:** `∂v/∂Y = A cos(…)`, el gradiente del desplazamiento, no Green-Lagrange.
- **λ(X):** las fórmulas del artículo, con x = X + 1. El máximo está en la fila central.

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

**Actualización (T-22, D-056):**
- Solo se mueven con la mesa las columnas 36 a 454 de la muestra 16. Se correla con esa ROI fija
  (`Conjunto.roi_columnas`).
- La distorsión del objetivo da un error de ≈ ±3–5 % del desplazamiento. Por eso su R-U1 se mide en el primer paso,
  como en el artículo (§7.3).

### 1.8 Resultados publicados disponibles (para DE-1, T-24)

- **Challenge 2.0:** `Results/` trae, para cada código participante, la línea central (cada píxel, columnas
  desde 1) de la imagen de ruido y de la deformada, con varias longitudes de subset o elemento. Hay 27 ficheros
  de desplazamiento y 27 de deformación, dos de ellos vacíos (`*_None.csv`), nombrados como en el artículo:
  `Local.Affine.X`, `Local.Quad.X`, `Global.X` y `Misc.X`. **Aviso:** las carpetas se llaman
  `DisplacementResults_Star6` y `StrainResults_Star5`, pero por su contenido son el desplazamiento de Star 5
  (amplitud ≈ 0,5 px) y la deformación de Star 6 (≈ 0,05). Con estos ficheros, la resolución espacial, el ruido
  y el MEI de los códigos publicados se pueden **recalcular** con el mismo método que para el código propio, sin
  digitalizar figuras.
- **Challenge 1.0:** las tablas 4 a 8 del artículo (ruido, sesgo, RMSE y resolución de 11 códigos en las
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
   (Star 1 a 4) y `10 + 290·(x − 1)/4000` (Star 5 y 6).
   - **Resuelto en T-23 (D-058):** el lector usa las dos tal cual. Antes usaba λ lineal de 10 en la primera
     columna al valor final en la última; la diferencia era de 0,07 px como máximo.
   - La nota al pie dice «de 10,07 a 149,93 px», que no cuadra con su fórmula en x = 2000 (150,00 px).
8. En la muestra 16 solo se mueven con la mesa las columnas 36 a 454 (T-22). Las franjas de los lados no siguen a la
   mesa, y los POI que las tocan miden u ≈ 0. Se correla con una ROI fija (D-056, §7.3).

## 2. Error de interpolación (T-06, E-11)

Diagnóstico sin umbral: decide, junto con T-19, el interpolante por defecto (D-038) y mide el efecto del borde en
espejo que pedía D-039.

### 2.1 Método

- **Script:** `validacion/error_interpolacion.py` (commit `eb79ab0`); tests en `src/tests/test_error_interpolacion.py`.
  Ejecución: `python validacion/error_interpolacion.py` (≈ 12 min en el PC de desarrollo); salidas en `salida/t06/`
  (`resultados.json`, `error_vs_s.png`, `borde.png`).
- **Imágenes:** 256 × 256 px, `Camera()` por defecto (`supersample` 5, `psf_sigma` 0,5 px), **sin ruido ni
  cuantización**: se compara la irradiancia `float64` (fracción del pozo lleno), así que solo se mide la
  interpolación. Motas de 3, 4 y 5 px (`generate_speckle(diameter=…)`, cobertura y contraste por defecto; rango medio
  de la imagen 0,749 del pozo lleno), 5 patrones por diámetro. El margen del patrón es el de por defecto más 64 px
  (la densidad de motas no cambia), para poder renderizar la imagen ampliada del punto 2.4.
- **Semillas:** `SeedSequence(2026).spawn(3)[i].spawn(5)[j]` para el patrón j del diámetro i.
- **Traslación:** `s ∈ {0; 0,05; …; 1}` px en x y, por separado, en y. Como `D_s(x) = R(x − s)`, se compara
  `D_s[r, c]` con el spline de `R` evaluado en `(c − s, r)` (o `(c, r − s)`). Interpolante: `_core.BSplineImage`,
  grados 3 y 5.
- **Métrica:** RMS de `f − D_s` a ≥ 20 px del borde, dividido por el rango de `R`; media cuadrática entre los dos
  ejes y los 5 patrones. También el máximo absoluto.
- **Entorno:** PC de desarrollo (Windows 11, Intel Core i7-11800H), Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0.

### 2.2 Error en el interior

RMS del error relativo al rango (las cifras de s y 1 − s coinciden; con s = 0 y s = 1 el error es ≈ 1e-16, lo que
confirma la convención `x` = columna y el signo):

| Mota [px] | Grado | s = 0,1 px | s = 0,25 px | s = 0,5 px | Equivalente con s = 0,5 en DN de 12 bit | Máximo absoluto (todas las s) |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | 3 | 3,3e-4 | 8,0e-4 | 1,17e-3 | 3,6 | 1,1e-2 |
| 3 | 5 | 1,7e-4 | 3,9e-4 | 5,5e-4 | 1,7 | 5,7e-3 |
| 4 | 3 | 1,2e-4 | 2,9e-4 | 4,4e-4 | 1,3 | 4,4e-3 |
| 4 | 5 | 4,2e-5 | 9,7e-5 | 1,38e-4 | 0,42 | 2,1e-3 |
| 5 | 3 | 4,8e-5 | 1,2e-4 | 1,88e-4 | 0,58 | 2,2e-3 |
| 5 | 5 | 1,2e-5 | 2,7e-5 | 3,8e-5 | 0,12 | 7,7e-4 |

- El error es máximo en s = 0,5 px y simétrico en `s ↔ 1 − s`; x e y dan lo mismo (diferencia ≤ 1,3 %).
- La dispersión entre patrones es pequeña: desviación típica ≤ 3,1 % del RMS (con s = 0,5).
- La quíntica reduce el error a la mitad con motas de 3 px, a un tercio con 4 px y a un quinto con 5 px. Con motas
  de 3 px la cúbica deja un error de 3,6 DN (RMS), comparable al ruido de la cámara simulada en los grises medios
  (≈ 30 DN con 10 000 e⁻), aunque sistemático en lugar de aleatorio: es el origen del sesgo subpíxel en «S» que mide
  E-2 (T-19).
- El máximo es unas 10 veces el RMS: se concentra en los flancos más abruptos de las motas.
- Figura: `salida/t06/error_vs_s.png`.

### 2.3 Control del generador (A-8)

Patrón 0 de cada diámetro, traslación en x, con `supersample` 15 frente a 5:

| Mota [px] | Cúbica, s = 0,5 (ss 5 / ss 15) | Quíntica, s = 0,5 (ss 5 / ss 15) | `max_s RMS(D₁₅ − D₅)` |
| --- | --- | --- | --- |
| 3 | 1,195e-3 / 1,185e-3 | 5,72e-4 / 5,64e-4 | 2,7e-4 |
| 4 | 4,43e-4 / 4,40e-4 | 1,43e-4 / 1,41e-4 | 1,7e-4 |
| 5 | 1,83e-4 / 1,83e-4 | 3,75e-5 / 3,72e-5 | 1,2e-4 |

- Las curvas de error de interpolación cambian ≤ 1,3 % con 15 subpíxeles: E-11 no depende de la integración del
  generador.
- Pero la imagen misma cambia (1e-4 a 3e-4 del rango, RMS), tanto como el error de interpolación de la quíntica.
  Ese error es casi igual en `R` y en `D_s` y se cancela en esta comparación; si se cancela también en el
  desplazamiento medido es lo que mide T-29 (E-14).

### 2.4 Efecto del borde en espejo (D-039)

Con s = 0,5 px, a una distancia k del borde, **exceso** RMS del spline de `R` respecto al de una imagen 64 px más
ancha (o alta) de la misma escena, en la que esas posiciones son interiores. Se compara con el RMS del interior
del punto 2.2. Es una diferencia sin ruido estadístico; el borde inicial se comporta igual por simetría.

| Mota [px] | Grado | Exceso / interior en k = 0, 1, 2, 3, 5 px | k con exceso ≤ 10 % / ≤ 1 % del interior [px] |
| --- | --- | --- | --- |
| 3 | 3 | 19 · 5,1 · 1,4 · 0,37 · 0,026 | 4 / 6 |
| 3 | 5 | 45 · 18 · 7,6 · 3,3 · 0,60 | 8 / 10 |
| 4 | 3 | 40 · 11 · 2,9 · 0,77 · 0,055 | 5 / 7 |
| 4 | 5 | 140 · 55 · 23 · 10 · 1,9 | 9 / 12 |
| 5 | 3 | 81 · 22 · 5,8 · 1,6 · 0,11 | 6 / 7 |
| 5 | 5 | 440 · 170 · 73 · 31 · 5,8 | 10 / 13 |

- El exceso decae como `|z|^k`: factor 0,27 por píxel en la cúbica (`z = √3 − 2`) y 0,43 en la quíntica (su polo
  dominante). Por eso la quíntica, más exacta en el interior, necesita más distancia al borde.
- En valores absolutos (motas de 4 px, cúbica): ≈ 54 DN en el píxel del borde, ≈ 4 DN a 2 px, ≈ 0,07 DN a 5 px.
  Junto al borde, el error del espejo es mucho mayor que el de interpolación.
- Consecuencia: un subset cuya huella toca los últimos píxeles de la imagen está sesgado aunque no salga de ella
  (`status = 3` de A.2 solo lo detecta si sale). De ahí **D-041** (vigente): margen mínimo de 6 px con la cúbica y 10 px con la quíntica.
- Figura: `salida/t06/borde.png`.

### 2.5 Qué no se ha medido aquí

Imágenes con ruido y cuantización, deformaciones no rígidas y el efecto de este error sobre el desplazamiento
medido (sesgo subpíxel): son E-1, E-2 y E-4 (T-19, T-20). El error del propio generador: E-14 (T-29).

## 3. Criterio de parada y radio de convergencia (T-10, E-10)

Fija los valores por defecto de `tol` y `max_iter` del IC-GN y el radio de convergencia que la estimación inicial
(T-11) debe respetar. Decisión: **D-045**.

### 3.1 Método

- **Script:** `validacion/convergencia.py` (commit `d7ec54c`); tests en `src/tests/test_convergencia.py`.
  Ejecución: `python validacion/convergencia.py --tol 1e-4` (≈ 13 min en el PC de desarrollo); salidas en
  `salida/t10/` (`resultados.json`, `radio_convergencia.png`). Sin `--tol`, el radio y `max_iter` se calculan con
  el `tol` de la regla escrita.
- **Imágenes:** 512 × 512 px, `Camera()` por defecto **con ruido y cuantización** (`render_image`), speckle de 4 px.
  Dos patrones (`SeedSequence(2026).spawn(2)`); cada imagen con su propia semilla de ruido.
- **POI:** rejilla con paso 8 px a ≥ 64 px del borde (2304 POI por imagen); para la rotación, solo los que están a
  ≤ 192 px del centro (1800), para que el subset girado no salga de la imagen.
- **Correlación:** `_core.icgn_batch` (C++, igual a la referencia a 1e-14, T-09).
- **Estudio de `tol`:** dos estados, traslación (0,3; −0,6) px + afín (εxx = 1e-3, εyy = −5e-4, εxy = 3e-4), y
  traslación (0,45; 0,2) px + sinusoide de 0,5 px y 200 px de longitud de onda. Subsets 15, 21, 25 y 31 px; órdenes
  1 y 2; B-spline 3 y 5: 64 condiciones. Inicio en la verdad redondeada al px. Cada `tol` de {1e-2, …, 1e-6} se
  compara con `tol = 1e-8` (`max_iter = 100` en todo el estudio).
- **Radio:** B-spline cúbica, con el `tol` fijado. Traslación: error inicial de 0 a 8 px en pasos de 0,5, en una
  dirección al azar por POI, sobre el estado afín. Rotación: 0 a 10° (paso 1°) alrededor del centro, inicio con
  `(u, v)` exactos y derivadas nulas. Convergido a la verdad: `status = 0` y error de `(u, v)` ≤ 0,1 px; con
  `status = 0` más lejos, convergencia falsa. Radio: último error con ≥ 99 % de POI convergidos a la verdad.
- **Reproducibilidad:** dos ejecuciones `--rapido` con la misma semilla dan el mismo JSON (salvo tiempos y commit),
  y lo comprueba un test.
- **Entorno:** PC de desarrollo (Windows 11, Intel Core i7-11800H), Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0.

### 3.2 Efecto de `tol`

Máximo sobre las 64 condiciones. «Efecto» = |Δσ| y |Δsesgo| de `u` y `v` frente a `tol = 1e-8`; las diferencias
por POI y de las derivadas son frente a la misma referencia. Iteraciones de los POI convergidos.

| `tol` (px) | efecto σ, sesgo (px) | dif. máx. `u`, `v` por POI (px) | dif. derivadas (RMS; máx.) | iter. orden 1 (p50 / p99,9 / máx.) | iter. orden 2 (p50 / p99,9 / máx.) |
| --- | --- | --- | --- | --- | --- |
| 1e-2 | 2,2e-4 | 2,0e-2 | 1,6e-4; 5,1e-3 | 3 / 4 / 21 | 3 / 11 / 62 |
| 1e-3 | 2,0e-5 | 2,3e-3 | 1,6e-5; 4,4e-4 | 3 / 6 / 30 | 4 / 18 / 89 |
| **1e-4** | 2,2e-6 | 2,0e-4 | 1,6e-6; 4,9e-5 | 4 / 8 / 38 | 4 / 26 / 99 |
| 1e-5 | 2,1e-7 | 2,2e-5 | 1,8e-7; 7,0e-6 | 4 / 9 / 47 | 5 / 34 / 100 |
| 1e-6 | 2,2e-8 | 2,3e-6 | 1,7e-8; 4,9e-7 | 5 / 11 / 55 | 6 / 39 / 98 |

- El efecto baja un orden de magnitud por cada orden de `tol`. La convergencia es casi cuadrática con subsets
  ≥ 21 px (p99,9 de 3 a 6 iteraciones con `1e-2`–`1e-4`). Con 15 px es lenta: la Hessiana está peor condicionada.
  Con orden 2, p99,9 vale 26 iteraciones con `1e-2` y 58 con `1e-4`. En todo el estudio, 38 de 147 456 POI no
  convergen ni en 100 iteraciones con `1e-8`.
- Los máximos de las columnas 3 y 4 vienen del subset 15 con orden 2. Con subset 25, `tol = 1e-2` da hasta 4,8e-4 px
  por POI y 1,4e-4 en las derivadas, y `tol = 1e-4` da 6e-6 px y 1,2e-6.
- **Regla escrita** (el mayor `tol` con efecto ≤ 0,001 px): `1e-2`. **Fijado: `1e-4`** (D-045), porque con `1e-2`
  y `1e-3` el cambio RMS de las derivadas supera el aviso de 1e-5 fijado en el plan de T-10 (5 % de R-E1).

### 3.3 Radio de convergencia (`tol = 1e-4`)

| Subset (px) | Orden 1: traslación (px) | Orden 2: traslación (px) | Rotación, ambos órdenes (°) [px en el borde] | Falsas dentro del radio (traslación, máx.) |
| --- | --- | --- | --- | --- |
| 15 | 3,5 | 2,0 | ≥ 10 [≥ 1,22] | 0,3 % (orden 1) · 0,6 % (orden 2) |
| 21 | 4,0 | 3,0 | ≥ 10 [≥ 1,75] | 0,1 % · 0,1 % |
| 25 | **4,5** | **3,5** | ≥ 10 [≥ 2,09] | 0,1 % · 0,0 % |
| 31 | 5,0 | 4,0 | ≥ 10 [≥ 2,62] | 0,2 % · 0,1 % |

- El radio en traslación crece con el subset y es ≈ 1 px menor con orden 2, que tiene más grados de libertad para
  caer en otro mínimo.
- A partir del radio el porcentaje baja deprisa: con subset 25 y orden 1, 98,4 % a 5 px y 32 % a 8 px. Las
  convergencias falsas suben con él: 1,3 % a 5 px y 32 % a 8 px. **Son el riesgo real** de una estimación inicial
  mala: el IC-GN devuelve `status = 0` en un mínimo equivocado. La propagación (T-12) y la ZNCC mínima deben
  filtrarlas.
- **Rotación:** ≥ 99 % hasta 10°, el máximo probado, en todas las condiciones. El radio es por tanto una cota
  inferior. El subset 15 con orden 2 se queda en 99,2–99,5 % ya desde 0°: es su ruido, no la rotación. Con σ ≈
  0,025 px, algún POI pasa de 0,1 px.
- Con la regla de T-10, `max_iter` = el menor múltiplo de 5 ≥ 2 × p99,9. El p99,9 conjunto (estudio de `tol` con
  `1e-4` y radio, 772 534 POI convergidos) vale 17, así que `max_iter` = **35** (antes 20). El máximo observado es
  99, con subset 15 y orden 2.
- Precisión exigida a T-11 (criterio 2): la mitad del radio con subset 25. Es decir, **≤ 2,25 px** con orden 1 y
  ≤ 1,75 px con orden 2.

### 3.4 Qué no se ha medido aquí

- Motas de 3 y 5 px (E-1 y E-2, en T-19), imágenes reales y deformaciones grandes (> 10 %, T-20).
- Rotaciones de más de 10° y rotación combinada con error en traslación.
- Subsets que no sean cuadrados de 15 a 31 px. B-spline quíntica en el radio (en el estudio de `tol` sí).
- Tiempos en el PC de producción.

## 4. Error del generador, ruido estático y sesgo subpíxel (T-29, T-19; E-14, E-1, E-2)

### 4.1 Error del propio generador (T-29, E-14, A-8)

**Método** (`validacion/error_generador.py`, 11-12-2026, commit `ca33e3d`, 750 s; salida en `salida/e14/`):
- 3 patrones de 4 px (semillas 2029–2031), 256 × 256 px, cámara por defecto salvo `supersample` 5, 9 y 15.
- Irradiancias sin ruido ni cuantización (`render_irradiance` × 4095, en `float64`); la referencia y la deformada,
  con la misma cámara.
- Traslaciones `(s, 0)` y `(0, s)` con `s = 0…1` px en pasos de 0,05, y dos afines de E-4 alrededor del centro
  (`exx` 0,5 % y 2°; `exx` 5 % y 10°; `eyy = −0,33·exx`).
- `correlate` por defecto (subset 25, paso 8, orden 1, cúbica). Sobre los POI con estado 0 se mide el sesgo de `u`
  y `v` frente a la verdad y el del gradiente: el de la función de forma (`p[2:6]`) y el del ajuste de plano (7 × 7,
  VSG 73 px).
- La diferencia entre las medias con 5 y con 15 subpíxeles es el error de discretización del generador. Se toma el
  máximo sobre patrones, deformaciones y componentes.

**Resultado: A-8 se cumple con mucho margen.**

| Comparación | Caso | Medias: `u`, `v` (px) | `H` con `p` (µε) | `H` con plano (µε) | Por POI: px | Por POI: `H` con `p` (µε) |
| --- | --- | --- | --- | --- | --- | --- |
| ss 5 − ss 15 | traslaciones | 1,5e-6 | 0,015 | 0,0014 | 4,6e-6 | 0,88 |
| ss 5 − ss 15 | afines | 2,3e-7 | 0,14 | 0,0066 | 1,5e-5 | 3,2 |
| ss 9 − ss 15 | traslaciones | 3,4e-7 | 0,0035 | 0,0004 | 1,1e-6 | 0,19 |
| ss 9 − ss 15 | afines | 4,9e-8 | 0,031 | 0,0015 | 3,2e-6 | 0,71 |

- **Límites:** 0,001 px y 10 µε. El valor por defecto (`supersample` 5) queda ≈ 650 veces por debajo en
  desplazamiento y ≈ 70 veces en gradiente. No hace falta subir `supersample` en las campañas ni ninguna decisión
  nueva.
- **Curva de sesgo de la cúbica con `(s, 0)`** (media de los 3 patrones; es del DIC, no del generador):
  - cero en `s = 0` y `s = 1`;
  - máximo de +3,9e-4 px en `s = 0,25` y −4,0e-4 px en `s = 0,75`;
  - antisimétrica en `s ↔ 1 − s`.
- **Las afines con ss 5:**
  - sesgo de `u` y `v` ≤ 2,8e-5 px;
  - `p[2:6]` dentro de ±2 µε con 0,5 % y 2°, y hasta 15 µε (`∂v/∂Y`) con 5 % y 10°;
  - ajuste de plano dentro de ±0,9 µε.
  - Es información para T-20: la función de forma de primer orden con la cúbica tiene ese sesgo pequeño, que el
    ajuste de plano no hereda.
- **Límite de la comparación:**
  - Un error de integración que sea igual en la referencia y en la deformada se cancela y no aparece aquí. Tampoco
    aparece en E-1 a E-5, que comparan igual.
  - Por eso la comparación apenas discrimina. En el prototipo, incluso con `supersample` 1 frente a 15 la curva solo
    cambió 9e-5 px.
  - Los errores de la propia deformación (la inversión de `x = X + u(X)`) los vigila el test de D-014
    (`test_render.py`, < 1e-10 px), que sigue pasando.
- **Cuantización a 12 bit sin ruido** (ss 5, mismas traslaciones):
  - el sesgo medio cambia ≤ 1,7e-5 px;
  - la σ entre POI pasa de 2,3e-4 px a 2,4e-4 px.
  - Con ruido, el redondeo queda además diluido por el ruido de disparo (*dither*).

**Tiempos y memoria de `render_image`** (cámara por defecto, con ruido, un hilo, i7-11800H; pico con `tracemalloc`):

| Tamaño (px) | Motas | Tiempo (s) | Pico (GiB) |
| --- | --- | --- | --- |
| 512 | 16 800 | 1,2 | 0,10 |
| 1024 | 65 507 | 5,0 | 0,40 |
| 2048 | 258 671 | 21,5 | 1,59 |
| 4504 (**extrapolado, no medido**) | — | ≈ 105 | ≈ 7,7 |

- Ambos crecen linealmente con el número de píxeles (R² 0,9998 y 1,0000).
- **Aviso para el Anexo B y T-27:**
  - una imagen de 4504 × 4504 px necesita ≈ 7,7 GiB, porque el generador guarda la imagen subpíxel entera
    (25 subpíxeles por píxel) y el desenfoque la copia;
  - en el PC de desarrollo (15,6 GB, ≈ 6,7 GB libres) no se ha renderizado por decisión del usuario;
  - si hace falta, se renderiza por bandas (cambio en `render.py`, con su test) o en el PC de producción;
  - **resuelto en la T-27** sin tocar `render.py`: por teselas, sumando a la deformación una traslación
    (`validacion/tiempos.py`, `imagen`; diferencia ≤ 10⁻¹²).
  - Las campañas de E-1 a E-6 usan 256–512 px: ≈ 0,3–1,2 s por imagen, sin problema.

### 4.2 Ruido estático (T-19, E-1, R-U1)

**Método** (`validacion/ruido_sesgo.py`, 11-12-2026, commit `fc401ea` sin cambios locales, 8 procesos; la campaña
entera tardó 1038 s; salida en `salida/e1e2/`):
- 20 pares estáticos de 512 × 512 px, con patrón y ruido distintos en cada par.
- Cada par sale de una irradiancia y dos `digitize` con ruido independiente.
- Configuración de referencia: `correlate` por defecto (subset 25, paso 8, orden 1, cúbica), speckle de 4 px y
  cámara por defecto.
- σ espacial de `u` y de `v` sobre los 3481 POI de cada par.
- Regla de D-035: `σ̂` = media cuadrática de las 20 σ; `u(σ̂)` = su desviación típica (ddof = 1)/√20;
  criterio `σ̂ + 2u ≤ 0,02 px`.

| Variante | σ̂_u (px) | σ̂_v (px) | u(σ̂) | σ̂ + 2u (máx.) | Media de `u`, `v` (px) | `sigma_formal`/σ | POI válidos |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **Referencia** | **0,00503** | **0,00500** | 3,1e-5 | **0,0051** | −7,6e-5, +3,9e-5 | 1,00 | 100 % |
| Ruido ×0,5 (pozo de 40 000 e⁻) | 0,00251 | 0,00247 | 1,4e-5 | 0,0025 | −1,6e-5, +5,5e-5 | 1,01 | 100 % |
| Ruido ×2 (pozo de 2500 e⁻) | 0,01023 | 0,01019 | 4,6e-5 | 0,0103 | +3,1e-6, +6,9e-5 | 0,96 | 100 % |
| Motas de 3 px | 0,00397 | 0,00397 | 2,2e-5 | 0,0040 | −5,0e-5, +4,7e-5 | 0,99 | 100 % |
| Motas de 5 px | 0,00640 | 0,00643 | 4,4e-5 | 0,0065 | +3,5e-5, −2,1e-5 | 0,97 | 100 % |
| Subset 21 | 0,00621 | 0,00616 | 3,6e-5 | 0,0063 | −3,4e-5, +4,5e-5 | 0,99 | 96,9 % |
| Subset 31 | 0,00393 | 0,00394 | 3,8e-5 | 0,0040 | −6,3e-5, +1,2e-5 | 1,00 | 100 % |
| Subset 41 | 0,00292 | 0,00291 | 3,6e-5 | 0,0030 | −5,7e-5, +2,7e-5 | 1,01 | 100 % |

- **R-U1 se cumple:** 0,0051 px frente a 0,02, y también frente al objetivo de 0,01 px.
- **Sin aviso A-7:** σ_u = 0,005 px < 0,011.
- **Escalado del ruido:** σ escala casi exactamente con el ruido de cámara (×0,50 y ×2,03).
- **Escalado con el subset:** σ escala como ≈ 1/N (21 → 41 px: 0,0062 → 0,0029; `1/N` predice 0,0032), como
  `k ∝ 1/N` en D-052.
- **`sigma_formal`:** en media coincide con la σ espacial (0,96–1,01), así que sirve como estimación del ruido
  por POI en imágenes estáticas.
- **Media de cada par:** ≤ 8e-5 px, sin sesgo detectable.
- **POI no válidos con subset 21:** el 3,1 % tiene estado 3 (fuera del margen).
  - Son POI del borde de la rejilla: con subset 21 el primero cae en `x = 16`, justo en el margen de 6 px de
    D-041.
  - Un desplazamiento subpíxel debido al ruido los saca.
  - Con los demás subsets la rejilla anclada deja holgura. No afecta a la σ ni a la configuración de referencia.
  - Si molesta, la rejilla podría exigir un margen de medio paso más; no se cambia aquí.

### 4.3 Sesgo subpíxel (T-19, E-2, R-U3)

**Método:**
- 10 patrones de 512 × 512 px, con la configuración de referencia.
- Traslaciones `(s, 0)` y `(0, s)` con `s = 0…1` px en pasos de 0,05.
- Con ruido (independiente en cada imagen) y sin él (`digitize(noise=False)`: imagen cuantizada a 12 bit).
- Por realización, el sesgo es la media sobre los POI de la componente que se mueve menos `s`, y también la
  media de la cruzada.
- Regla de D-035: `|b̂| + 2·u(b̂) ≤ 0,01 px` en cada `s`, con `u(b̂)` de la dispersión entre los 10 patrones.

| Caso | máx_s(\|b̂\| + 2u), móvil | máx_s \|b̂\| | máx_s(\|b̂\| + 2u), cruzada | σ espacial | POI válidos |
| --- | --- | --- | --- | --- | --- |
| `(s, 0)` con ruido | 0,00058 | 0,00041 | 0,00036 | 0,0050–0,0051 | 100 % |
| `(0, s)` con ruido | **0,00069** | 0,00051 | 0,00029 | 0,0050–0,0051 | 100 % |
| `(s, 0)` sin ruido | 0,00040 | 0,00039 | 5,5e-6 | 1e-4 | 100 % |
| `(0, s)` sin ruido | 0,00040 | 0,00039 | 5,1e-6 | 1e-4 | 100 % |

- **R-U3 se cumple:** 0,00069 px frente a 0,01, y también frente al objetivo de 0,005 px.
- **La curva sin ruido** es la del sesgo de interpolación de la cúbica:
  - cero en 0, 0,5 y 1;
  - +3,9e-4 px en `s ≈ 0,25` y −3,9e-4 px en `s ≈ 0,75`;
  - igual en x y en y.
- **Con ruido** sigue la misma curva, con una u(b̂) de ≈ 1e-4 px. La σ no depende de `s`.

**Matriz de información** (256 px, solo `(s, 0)`, 10 patrones; máximo sobre `s` de `|b̂| + 2u`):

| Mota | Cúbica, orden 1 (subsets 15–41) | Quíntica, orden 1 | Cúbica, orden 2 | Quíntica, orden 2 | Sin ruido: cúbica / quíntica (orden 1, subset 25) |
| --- | --- | --- | --- | --- | --- |
| 3 px | 0,0013–0,0014 | 0,0006–0,0007 | 0,0013–0,0015 | 0,0007 | 0,00096 / 0,00014 |
| 4 px | 0,0009–0,0010 | 0,0008–0,0010 | 0,0009–0,0014 | 0,0009–0,0015 | 0,00040 / 0,00004 |
| 5 px | 0,0010–0,0012 | 0,0010–0,0014 | 0,0011–0,0019 | 0,0010–0,0021 | 0,00019 / 0,00002 |

- **Las 66 configuraciones cumplen R-U3:** el máximo es 0,0021 px (quíntica, orden 2, subset 15, motas de 5 px).
- **Por qué no ayuda la quíntica con ruido:** solo reduce el sesgo de interpolación (×7 a ×10 sin ruido). Con
  ruido, `u(b̂)` domina y no hay diferencia práctica salvo con motas de 3 px.
- **El ruido sí depende de la configuración** (información para T-20 y T-21). La σ por imagen pasa de 0,02 px en
  7 casos:
  - subset 15 con motas de 5 px (los dos interpolantes y los dos órdenes): hasta 0,043 px;
  - subset 15 con orden 2 y motas de 4 px;
  - subset 21 con orden 2 (cúbica) y motas de 5 px.
  - El orden 2 duplica la σ frente al orden 1 con el mismo subset.
- **Elección (D-053):**
  - la cúbica es el interpolante más barato que cumple R-U3 con motas de 3, 4 y 5 px, con ruido y sin él;
  - el subset 25 cumple R-U1 y R-U3 y queda por defecto.
  - Los valores por defecto de `correlate` no cambian.

**Línea base de R-T3:** `validacion/linea_base_etapa2.json` (en git) guarda las métricas de E-1 y E-2 de la
configuración de referencia, con las semillas (2019), los parámetros y el commit (`fc401ea`). La etapa 7 repite las
campañas con `python validacion/ruido_sesgo.py --linea-base` y compara.

**Conclusión: C-4 se cumple** en sintéticas con la configuración de referencia:
- ruido 0,0051 px ≤ 0,02;
- sesgo 0,00069 px ≤ 0,01;
- 100 % de POI válidos;
- también frente a los objetivos de 0,01 y 0,005 px.

Las sintéticas usan un ruido de cámara orientativo (A-4). Con el ruido medido de las dos cámaras, E-1 da 0,0052 y
0,0051 px (§13.4); con imágenes reales estáticas, ≤ 0,0089 px (§14). Falta la verificación de las etapas 4 y 10.

## 5. Ruido de deformación y deformaciones conocidas (T-20; E-3 a E-5)

`validacion/deformacion.py`. Gradiente por ajuste de plano (`plane_fit_gradient_ref`, D-051) sobre `correlate`;
cámara por defecto, motas de 4 px y regla de D-035 (k = 2) con la dispersión entre realizaciones. Campaña completa:
312 s con 8 procesos, commit `965419b` sin cambios locales.

### 5.1 Ruido de deformación (E-3, R-E1, R-E2)

**Método:**
- Los 20 pares estáticos de E-1 (mismas semillas y mismas imágenes; un test lo comprueba bit a bit).
- Configuración estándar: subset 25, paso 8, ventana 7 × 7 (VSG 73 px). Fina: 21, 4 y 5 × 5 (VSG 37 px).
- Por par, σ espacial de cada componente en los puntos con ventana completa. `σ̂` y `u(σ̂)` como en E-1.
- **Criterio en εxx, εyy y el cizallamiento tensorial εxy = ½(∂u/∂Y + ∂v/∂X)** (D-054). El ingenieril γ = 2·εxy
  se informa.

| Config. | VSG | σ εxx | σ εyy | σ εxy | σ γ | σ̂ + 2u (máx.) | Límite (objetivo) | Etapa 0 con σ_u medida | σ_u |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Estándar (25/8/7) | 73 px | 100 ± 1 | 98 ± 1 | 69 ± 1 | 139 ± 1 | **102 µε** | 200 (100) µε | 45 µε | 0,0050 px |
| Fina (21/4/5) | 37 px | 409 ± 3 | 408 ± 3 | 284 ± 1 | 569 ± 3 | **414 µε** | 500 (300) µε | 220 µε | 0,0062 px |

- **R-E1 y R-E2 se cumplen** (102 ≤ 200 y 414 ≤ 500 µε). **Los objetivos no**: 102 frente a 100 µε y 414 frente a
  300 µε.
- **Con γ, la fina no cumpliría** (569 µε > 500). Por eso el criterio se fija en el tensor (D-054).
- El ruido medido es 2,2 y 1,9 veces la fórmula de la Etapa 0 con la σ_u medida, como la propia Etapa 0 anticipa
  por el solape de los subsets (≈ 2).
- εxy ≈ 0,7·εxx: el cizallamiento promedia dos derivadas cruzadas con ruido independiente.
- POI válidos: 100 % con la estándar; ≥ 98,5 % con la fina (estado 3 en el borde de la rejilla con subset 21, la
  misma observación de §4.2).

### 5.2 Deformación homogénea y rotación (E-4)

**Método:**
- `Affine.from_strain` alrededor del centro, `exx ∈ {0,05; 0,1; 0,2; 0,5; 1; 2; 5} %`, `eyy = −0,33·exx`, rotación
  de 0, 1, 2, 5 y 10°: 35 casos.
- 10 patrones de 512 px con ruido; órdenes 1 y 2; `correlate` por defecto y ajuste de plano estándar (VSG 73).
- Por realización: media de `H − H_verdad` (4 componentes) en los puntos válidos y media del error de `u` y `v` en los
  POI con estado 0.
- Criterio en cada caso (D-035): `|b̂| + 2u ≤ 100 µε` en las cuatro componentes y `≤ 0,01 px` en `u` y `v`.

| Orden | máx. de \|b̂\| + 2u en H (70 casos) | máx. en u, v | σ de H por POI | POI observables válidos |
| --- | --- | --- | --- | --- |
| 1 | 4,4 µε | 0,00049 px | 96–101 µε | ≥ 99,94 % |
| 2 | 4,7 µε | 0,00039 px | 130–137 µε | ≥ 99,86 % |

- **Los 70 casos cumplen**, con un margen de más de 20 veces. El sesgo no depende del estiramiento ni de la rotación
  en este intervalo: lo que queda es la incertidumbre de la media con 10 patrones.
- El orden 2 sube la σ de H por POI un 35 % (99 → 134 µε), coherente con la σ de desplazamiento de E-2.
- Los pocos POI observables no válidos (≤ 0,14 %) están en el borde, donde el subset deformado roza el margen.

### 5.3 Campo cuadrático (E-5)

**Método:**
- `Quadratic` con primeras derivadas nulas y segundas `k·(1; −0,5; 0,7; −1; 0,4; −0,6)` (orden de DE-3),
  `k ∈ {1e-5, 1e-4, 3e-4, 1e-3}` px/px², alrededor del centro.
- 10 patrones de 256 px (con 512 px, k = 1e-3 llevaría el borde al 25 %), con ruido y sin él; órdenes 1 y 2.
- Mismo criterio que E-4 (para el orden 2). Información: el orden 1, las segundas derivadas del orden 2 y el sesgo
  del orden 1 frente a la teoría `½(f_xx + f_yy)·(N² − 1)/12` (media del campo en el subset de N × N px).

| k (px/px²) | Orden 1 sin ruido: b̂ u, v (teoría) | Orden 1: \|b̂\| + 2u (con / sin ruido) | Orden 2: \|b̂\| + 2u (con / sin ruido) | Orden 2: H (con / sin ruido) | 2ª der. del orden 2 sin ruido / verdad |
| --- | --- | --- | --- | --- | --- |
| 1e-5 | +0,00015, −0,00009 (+0,00013, −0,00008) | 0,00045 / 0,00016 px | 0,00071 / 0,00004 px | 13,1 / 0,1 µε | 0,995–1,002 |
| 1e-4 | +0,00125, −0,00071 (+0,00130, −0,00078) | 0,00144 / 0,00126 px | 0,00047 / 0,00002 px | 9,8 / 0,5 µε | 0,995–0,999 |
| 3e-4 | +0,00373, −0,00217 (+0,00390, −0,00234) | 0,00403 / 0,00377 px | 0,00034 / 0,00006 px | 15,1 / 0,6 µε | 0,996–0,999 |
| 1e-3 | +0,01240, −0,00726 (+0,01300, −0,00780) | **0,01272 / 0,01251 px** | 0,00071 / 0,00019 px | 16,9 / 2,0 µε | 0,996–0,999 |

- **El orden 2 cumple con todas las `k`**, con ruido y sin él: ≤ 0,00071 px y ≤ 16,9 µε. Recupera las segundas
  derivadas a ≤ 0,5 % sin ruido; con ruido, a ≤ 8 % con k = 1e-4 y ≤ 2,5 % desde k = 3e-4 (con k = 1e-5 la
  señal está por debajo del ruido).
- **El orden 1 no cumple con k = 1e-3** (0,0127 px > 0,01): su sesgo es el que predice la teoría, a un 5 % en `u` y un
  7 % en `v`. Con k ≤ 3e-4 cumple. Es la «forma insuficiente» que pide la tarea.
- **El ajuste de plano no hereda ese sesgo** (≤ 12,2 µε con el orden 1): con segundas derivadas constantes el sesgo de
  `u` es casi uniforme y no cambia la pendiente.
- Información: con k = 1e-3, el 4,9 % de los POI (las esquinas) quedan fuera de la imagen en todos los patrones y
  `nanmean` avisa de un corte vacío; no afecta a los resultados.

### 5.4 Convergencia con estiramientos grandes (información)

- Estiramiento isótropo (`exx = eyy = e`) y anisótropo en x (`exx = e`, `eyy = 0`), `e` de 2,5 a 20 %; 3 patrones de
  512 px con ruido; órdenes 1 y 2; una sola llamada a `correlate` (semilla automática y propagación).
- POI válido: estado 0 y error ≤ 0,1 px, sobre los observables (como E-13).
- **100 % en todos los casos, también con 20 %** (isótropa y anisótropa, órdenes 1 y 2). El mayor estiramiento con
  ≥ 99 % es, por tanto, al menos el 20 %, el límite del intervalo medido. La anisótropa de 10 % (cota holgada del
  cambio de escala entre cámaras) no plantea problemas.

### 5.5 Línea base y conclusión

**Línea base de R-T3:** E-3, E-4 y E-5 se añaden a `validacion/linea_base_etapa2.json` (commit `965419b`, semilla
2019), sin tocar E-1 ni E-2 (comprobado).

**Conclusión: C-5 se cumple** en sintéticas:
- ruido de deformación 102 µε con VSG 73 (≤ 200) y 414 µε con VSG 37 (≤ 500), en las componentes del tensor (D-054);
- sesgo del gradiente ≤ 4,7 µε (≤ 100) en las afines de hasta 5 % y 10°, con los órdenes 1 y 2;
- el orden 2 cumple con el campo cuadrático;
- el VSG figura en cada resultado (R-E6).

Los objetivos de R-E1 y R-E2 (100 y 300 µε) no se alcanzan con estas configuraciones: hacen falta VSG mayores o
menos ruido de imagen. Las sintéticas usan el ruido de cámara orientativo (A-4), parecido al medido en la T-26 (§13);
la verificación de la deformación con imágenes reales es de las etapas 4 y 10.

### 5.6 Qué no se ha medido aquí

- Deformaciones no homogéneas distintas del cuadrático (las sinusoides son de T-21) e imágenes reales.
- Estiramientos por encima del 20 % y rotaciones combinadas con estiramientos grandes en la convergencia.
- Otros tamaños de mota, interpolantes y subsets en E-3 y E-4 (solo las dos configuraciones de la Etapa 0).

## 6. Resolución espacial con sinusoides (T-21, E-6)

Script: `validacion/resolucion.py`; tests: `src/tests/test_resolucion.py` (30). Campaña completa con el commit
`caa237b` sin cambios, 8 procesos, 408 s. Resultados en `salida/e6/resultados.json` (fuera de git). Decisión: D-055.

### 6.1 Método

- **Teoría (Anexo A.10):** proyección por mínimos cuadrados, con pesos uniformes, de `cos(2π ξ/λ)` sobre la base de
  la función de forma en los N × N píxeles del subset; la razón teórica es el coeficiente constante (valor en el
  centro). Con orden 1 es la media de la ventana, `sin(πN/λ)/(N·sin(π/λ))`; con orden 2, el filtro de
  Savitzky-Golay cuadrático (los dos comprobados en los tests a 1e-12).
- **Imágenes:** sin ruido (`digitize(noise=False)`, cuantizadas a 12 bit), cámara por defecto, speckle de 4 px,
  512 × 160 px (ancho × alto), 10 patrones independientes (semillas `[2019, 6, 60, i]`), fase aleatoria por patrón.
- **Campo:** `Sinusoidal(amplitude=0.1, component="y", along="x")`: desplazamiento transversal que varía en x, como la
  estrella del DIC Challenge 2.0.
- **Barrido:** subsets 15, 21, 25, 31 y 41; órdenes 1 y 2; λ = 10, 12, 15, 20, 25, 30, 40, 50, 60, 75, 100 y 150 px;
  `correlate` con paso 4 (sin alias con ningún λ) y los demás valores por defecto.
- **Medida:** ajuste de `v` en los POI con estado 0 a `a·sin(ωx+φ) + b·cos(ωx+φ) + c`; razón = `a/0,1`; desfase =
  `b/0,1`.
- **Criterio (D-055):** para λ ≥ 1,5·L, `|r̂ − r_teo| + 2·u(r̂) ≤ 0,03`, con `u` entre los 10 patrones (D-035), y
  ≥ 99 % de los POI observables válidos (el subset deformado queda dentro del margen de D-041 con 0,1 px de holgura,
  como en E-4 y E-13).
- **Información:** con ruido de cámara y con desplazamiento longitudinal (`component="x"`), en la configuración de
  referencia (subset 25, órdenes 1 y 2); ℓ₁₀% teórico (λ con razón 0,9).

### 6.2 Curvas de transferencia

Razón medida (teórica) en la media de los 10 patrones. ✓: caso con criterio (λ ≥ 1,5·L), cumplido; sin marca:
λ < 1,5·L, informativo.

**Orden 1**

| λ (px) | L = 15 | L = 21 | L = 25 | L = 31 | L = 41 |
| --- | --- | --- | --- | --- | --- |
| 10 | −0,165 (−0,216) | +0,049 (+0,048) | +0,116 (+0,129) | −0,032 (−0,032) | +0,024 (+0,024) |
| 12 | −0,136 (−0,182) | −0,110 (−0,130) | +0,040 (+0,040) | +0,111 (+0,120) | −0,086 (−0,091) |
| 15 | +0,032 (+0,000) | −0,190 (−0,218) | −0,150 (−0,167) | +0,032 (+0,032) | +0,082 (+0,087) |
| 20 | +0,320 (+0,301) | −0,025 (−0,048) | −0,161 (−0,181) | −0,192 (−0,204) | +0,023 (+0,024) |
| 25 | +0,519 (+0,506) ✓ | +0,200 (+0,183) | +0,017 (+0,000) | −0,163 (−0,176) | −0,171 (−0,176) |
| 30 | +0,644 (+0,638) ✓ | +0,378 (+0,369) | +0,202 (+0,191) | −0,021 (−0,032) | −0,204 (−0,213) |
| 40 | +0,790 (+0,785) ✓ | +0,612 (+0,605) ✓ | +0,479 (+0,471) ✓ | +0,275 (+0,267) | −0,017 (−0,024) |
| 50 | +0,863 (+0,859) ✓ | +0,740 (+0,735) ✓ | +0,642 (+0,637) ✓ | +0,482 (+0,478) ✓ | +0,212 (+0,208) |
| 60 | +0,905 (+0,901) ✓ | +0,815 (+0,811) ✓ | +0,743 (+0,738) ✓ | +0,620 (+0,616) ✓ | +0,396 (+0,391) |
| 75 | +0,939 (+0,936) ✓ | +0,880 (+0,876) ✓ | +0,832 (+0,827) ✓ | +0,747 (+0,742) ✓ | +0,582 (+0,576) ✓ |
| 100 | +0,967 (+0,964) ✓ | +0,932 (+0,929) ✓ | +0,904 (+0,900) ✓ | +0,853 (+0,849) ✓ | +0,749 (+0,746) ✓ |
| 150 | +0,987 (+0,984) ✓ | +0,971 (+0,968) ✓ | +0,958 (+0,955) ✓ | +0,934 (+0,931) ✓ | +0,884 (+0,882) ✓ |

**Orden 2**

| λ (px) | L = 15 | L = 21 | L = 25 | L = 31 | L = 41 |
| --- | --- | --- | --- | --- | --- |
| 10 | +0,203 (+0,262) | −0,217 (−0,227) | −0,165 (−0,181) | +0,111 (+0,120) | −0,073 (−0,078) |
| 12 | +0,483 (+0,539) | −0,019 (−0,009) | −0,213 (−0,222) | −0,130 (−0,139) | +0,138 (+0,148) |
| 15 | +0,725 (+0,768) | +0,346 (+0,368) | +0,065 (+0,071) | −0,209 (−0,217) | −0,055 (−0,055) |
| 20 | +0,889 (+0,914) | +0,707 (+0,724) | +0,520 (+0,531) | +0,192 (+0,194) | −0,205 (−0,211) |
| 25 | +0,947 (+0,962) ✓ | +0,858 (+0,869) | +0,755 (+0,763) | +0,536 (+0,540) | +0,098 (+0,095) |
| 30 | +0,970 (+0,981) ✓ | +0,923 (+0,932) | +0,864 (+0,872) | +0,729 (+0,735) | +0,396 (+0,400) |
| 40 | +0,989 (+0,994) ✓ | +0,973 (+0,977) ✓ | +0,952 (+0,955) ✓ | +0,898 (+0,900) | +0,740 (+0,741) |
| 50 | +0,995 (+0,997) ✓ | +0,989 (+0,990) ✓ | +0,979 (+0,980) ✓ | +0,955 (+0,956) ✓ | +0,877 (+0,878) |
| 60 | +0,998 (+0,999) ✓ | +0,995 (+0,995) ✓ | +0,991 (+0,990) ✓ | +0,978 (+0,978) ✓ | +0,937 (+0,936) |
| 75 | +1,000 (+0,999) ✓ | +0,999 (+0,998) ✓ | +0,997 (+0,996) ✓ | +0,992 (+0,991) ✓ | +0,974 (+0,972) ✓ |
| 100 | +1,001 (+1,000) ✓ | +1,001 (+0,999) ✓ | +1,000 (+0,999) ✓ | +0,999 (+0,997) ✓ | +0,993 (+0,991) ✓ |
| 150 | +1,002 (+1,000) ✓ | +1,002 (+1,000) ✓ | +1,002 (+1,000) ✓ | +1,002 (+0,999) ✓ | +1,000 (+0,998) ✓ |

### 6.3 Resultado por configuración

Casos con λ ≥ 1,5·L. Δ = r̂ − r_teo en el peor caso; ℓ₁₀% teórico: λ con razón 0,9.

| Configuración | Casos | Peor λ | Δ (u) | máx. \|Δ\| + 2u | máx. desfase | ℓ₁₀% (px) | ℓ₁₀%/L | Válidos obs. (todos) | Cumple |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| L 15, orden 1 | 8 | 25 | +0,0129 (0,0019) | 0,0168 | 0,0016 | 59,8 | 3,98 | 100 % (100 %) | sí |
| L 21, orden 1 | 6 | 40 | +0,0072 (0,0010) | 0,0092 | 0,0025 | 83,8 | 3,99 | 100 % (96,2 %) | sí |
| L 25, orden 1 | 6 | 40 | +0,0075 (0,0012) | 0,0099 | 0,0034 | 99,8 | 3,99 | 100 % (100 %) | sí |
| L 31, orden 1 | 5 | 60 | +0,0050 (0,0016) | 0,0081 | 0,0012 | 123,7 | 3,99 | 100 % (100 %) | sí |
| L 41, orden 1 | 3 | 75 | +0,0056 (0,0007) | 0,0070 | 0,0008 | 163,7 | 3,99 | 100 % (100 %) | sí |
| L 15, orden 2 | 8 | 25 | −0,0153 (0,0007) | 0,0167 | 0,0006 | 19,2 | 1,28 | 99,97 % (99,97 %) | sí |
| L 21, orden 2 | 6 | 40 | −0,0032 (0,0003) | 0,0039 | 0,0008 | 27,0 | 1,29 | 100 % (96,1 %) | sí |
| L 25, orden 2 | 6 | 40 | −0,0027 (0,0004) | 0,0035 | 0,0011 | 32,2 | 1,29 | 100 % (100 %) | sí |
| L 31, orden 2 | 5 | 150 | +0,0022 (0,0000) | 0,0022 | 0,0005 | 40,0 | 1,29 | 100 % (100 %) | sí |
| L 41, orden 2 | 3 | 75 | +0,0018 (0,0002) | 0,0023 | 0,0002 | 52,9 | 1,29 | 100 % (100 %) | sí |

Información (subset 25):

| Variante | Orden | máx. \|Δ\| + 2u | Δ en λ = 150 | Válidos obs. |
| --- | --- | --- | --- | --- |
| Transversal con ruido | 1 | 0,0115 | +0,0008 | 100 % |
| Transversal con ruido | 2 | 0,0082 | −0,0002 | 100 % |
| Longitudinal sin ruido | 1 | 0,0185 | +0,0035 | 100 % |
| Longitudinal sin ruido | 2 | 0,0034 | +0,0021 | 100 % |

### 6.4 Observaciones

- **La teoría de A.10 describe el IC-GN:** en los 56 casos con criterio, |Δ| ≤ 0,0153 y |Δ| + 2u ≤ 0,0168 (límite
  0,03); el desfase es ≤ 0,0034 (la respuesta es simétrica, sin desplazamiento de fase). Por debajo de 1,5·L la
  teoría sigue reproduciendo los lóbulos negativos (inversión de signo), con desvíos de hasta 0,058 (L = 15, λ ≤ 15).
- **Desvío sistemático pequeño:** el orden 1 mide un poco más que la teoría (+0,003 a +0,013) y el orden 2, un poco
  menos cerca de su corte (−0,003 a −0,015). La teoría supone pesos uniformes y el IC-GN pondera con el gradiente de
  la imagen al cuadrado; el resto puede ser no linealidad o interpolación. No se ha investigado más.
- **Ganancia algo mayor que 1 en λ largas sin ruido:** en λ = 150, Δ = +0,002 a +0,003 en todas las configuraciones
  sin ruido (≈ 0,0003 px sobre 0,1). Con ruido baja a +0,0008 y −0,0002. Origen sin investigar; una posibilidad es la
  cuantización de las imágenes sin ruido. Es 10 veces menor que el criterio.
- **ℓ₁₀% ≈ 4·L con orden 1 y ≈ 1,29·L con orden 2:** a igual subset, el orden 2 resuelve unas 3 veces más fino, a
  costa del doble de ruido (E-1, §4.2). Son las cifras que T-23 compara con la estrella del Challenge 2.0.
- **Longitudinal:** misma teoría y mismo criterio cumplido (0,0185 con orden 1, el valor más alto de la campaña;
  Δ = +0,0158 en λ = 40).
- **POI con holgura nula en el margen:** con subset 21 y paso 4, la primera fila y la primera columna de la rejilla
  quedan justo en el margen de D-041. Cualquier desplazamiento hacia el borde las saca (estado 3), incluso al correlar
  una imagen consigo misma (42 de 3840 POI). Por eso el 96 % de válidos sobre todos los POI; sobre los observables,
  100 %. Es una propiedad de la rejilla anclada (`make_grid`), no de la resolución. Queda como punto abierto: la
  rejilla podría exigir una holgura mínima (cambiaría `correlate`, que es API).

### 6.5 Línea base y conclusión

**Línea base de R-T3:** E-6 se añade a `validacion/linea_base_etapa2.json` (commit `caa237b`, semilla 2019) con la
razón medida de las 10 configuraciones en cada λ, sin tocar E-1 a E-5 (comprobado).

**Conclusión: C-8, primera parte, se cumple** en sintéticas: la atenuación medida coincide con la proyección teórica
sobre la función de forma, con |Δ| + 2u ≤ 0,017 frente a 0,03 en las 10 configuraciones (subsets 15–41, órdenes 1 y
2). La segunda parte de C-8 (resolución espacial y MEI del DIC Challenge 2.0) es de T-23 y T-24.

### 6.6 Qué no se ha medido aquí

- Imágenes reales y otros tamaños de mota (solo 4 px); la cúbica es el único interpolante.
- Amplitudes distintas de 0,1 px y sinusoides oblicuas o en y.
- La resolución espacial de la deformación (gradiente por ajuste de plano): solo la del desplazamiento.
- ℓ₁₀% medido: se da el teórico; con la teoría validada, el medido difiere en menos de 0,017 en la razón.

## 7. DIC Challenge 1.0 (T-22, E-7)

Campaña `validacion/challenge_1.py`. Se ejecutó con el commit `881306e` sin cambios, con 8 procesos, y tardó
586 s; la serie de la muestra 13 ocupó 583 s. Las decisiones están en D-056.

### 7.1 Método

- **Una sola configuración para todo el catálogo**, sin opciones por conjunto: `correlate` por defecto (subset 25,
  paso 8, orden 1, cúbica, `zncc_min` 0,8, `tol` 1e-4, `max_iter` 35) con semillas automáticas, sobre imágenes de
  8 bit en `float64` sin reescalar.
- **Única excepción:** la ROI fija de la muestra 16 (§7.3).
- **Además, como información:**
  - las muestras 14 y 15 con la configuración de las pautas del artículo (resultados cada 5 px: paso 5, rejilla
    en los múltiplos de 5 px);
  - las muestras 2 y 4 con subsets de 41 y 61 px;
  - la 13 en serie, con `initial` = resultado anterior.
- **Métricas por imagen con verdad:**
  - fracción de POI válidos (estado 0) sobre los observables, con 0,1 px de holgura;
  - error medio b y σ espacial del error, en u y en v;
  - RMSE.
- **Regla de C-7** en la lista cerrada (muestras 3, 6 y 16): la de D-056.
  - R-U1: σ̂ + 2u ≤ 0,02 px.
  - R-U3: |b| + 2u ≤ 0,01 px en cada imagen, con u = √(σ_ruido²/N_ind + u_verdad²).
  - ≥ 99 % de válidos.
- **Cortes de las muestras 14 y 15:** como los scripts de MATLAB de los autores (`Sample14_LineCut.m`,
  `Sample14_rsme.m`, `Sample15_LineCut.m`, `Sample15_rmse.m`).
  - **Muestra 14:** media y std de u en las filas y = 50…540 (cada 10 px con paso 5), con std de N − 1.
  - **Muestra 15:** media y std de v en las columnas x = 50…1930, con std de N.
  - **En las dos:** ruido = media de la std; sesgo = media − verdad. El RMSE en la región interior divide entre
    todos sus puntos.
  - T-24 ha validado este análisis con el ejemplo del código A y ha corregido su región (§9.1).

### 7.2 C-7 en la lista cerrada

| Conjunto | Imágenes | R-U1: σ̂ + 2u, u; v (px) | Ruido medido en | R-U3: máx. \|b\| + 2u (px) | Válidos (mín.) | Cumple |
| --- | --- | --- | --- | --- | --- | --- |
| Sample3 | 11 (0 a 1 px) | 0,0049; 0,0052 | las 11 imágenes | 0,0047 | 100 % | sí |
| Sample6 | 11 (0 a 1 px) | 0,0027; 0,0028 | las 11 imágenes | 0,0041 | 100 % | sí |
| Sample16 | 10 (0,1 a 1 px) | 0,0032; 0,0016 | el primer paso (0,1 px) | 0,0087 | 100 % (en la ROI) | sí |

**C-7, parte de T-22: cumplida.** Frente a los objetivos:
- **Ruido:** las tres están por debajo de 0,01 px.
- **Sesgo:** Sample3 y Sample6 están por debajo de 0,005 px; Sample16 no (0,0087).

Observaciones:

- **Sample3 y Sample6:** el error medio frente al desplazamiento tiene la forma en S del sesgo de interpolación.
  - Es nulo en 0, 0,5 y 1 px y tiene un máximo de ≈ ±0,004 px en 0,3 y 0,7 px.
  - En las sintéticas propias (E-2) era ≤ 0,0007 px.
  - Las imágenes trasladadas por FFT o por agrupación de píxeles llevan su propio error (Anexo C.1). Aun así,
    queda en la mitad de R-U3.
- **Sample6:** su σ crece de 0,0007 px (0 px) a 0,0031 px (0,5 px) y vuelve a bajar.
- **Sample16:** b va de −0,0036 a +0,0070 px en u y de +0,0004 a +0,0054 px en v. El 2u del criterio es
  ≈ 0,0017 px, dominado por el encoder.

### 7.3 Muestra 16: franjas que no se mueven y distorsión

- **Franjas que no se mueven:** con toda la imagen, los POI de la primera columna miden u ≈ 0 en lugar de −1 px.
  - Las columnas 0 a 35 y 455 a 486 no siguen a la mesa: la std de la diferencia entre la referencia y la imagen de
    0,5 px es ≤ 1 GL, frente a 15–35 GL en el resto.
  - La ROI fija (columnas 36 a 454) son exactamente las que se mueven (test `data`).
- **Distorsión:** dentro de la ROI, el error de u es una parábola en x igual en todas las filas: ≈ +5 % del
  desplazamiento en los bordes y −2,5 % en el centro. Es la distorsión del objetivo que señala el artículo (A.8).
  - Por eso la σ espacial crece de forma lineal: 0,0029 px con 0,1 px, 0,0123 con 0,5 px y 0,0246 con 1 px
    (≈ 0,025·|u|).
  - El artículo saca el ruido del primer paso por esta razón, y aquí se hace lo mismo (D-056).
- **Sin ROI y con todos los pasos** (la regla de C-7 tal cual): σ_u de hasta 0,11 px y sesgo de hasta 0,022 px.
  No cumpliría.

### 7.4 Todos los conjuntos (configuración de referencia)

| Conjunto | Verdad | Imágenes | Válidos (mín.) | máx. \|b\| (px) | σ_u; σ_v (px) | RMSE máx. (px) | MIG (GL/px) | MIG/σ | Nota |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Sample1 | traslación | 20 | 100 % | 0,0007 | 0,0015; 0,0014 | 0,0036 | 19,5 | 13,0 | contraste variable: la ZNSSD lo absorbe |
| Sample2 | traslación | 20 | 0,03 % | — | — | — | 7,6 | **0,95** | defecto propio (R-S5) |
| Sample3 | traslación | 11 | 100 % | 0,0042 | 0,0049; 0,0051 | 0,0092 | 16,0 | 10,7 | lista cerrada |
| Sample3b | escalón | 5 | 100 % | 0,0027 | 0,0041; 0,0203 | 0,0388 | 16,0 | 10,7 | ver abajo |
| Sample4 | traslación | 11 | 24,1 % | 0,0144 | 0,0440; 0,0447 | 0,0665 | 2,7 | **0,34** | defecto propio (R-S5) |
| Sample5 | traslación | 11 | 100 % | 0,0064 | 0,0037; 0,0037 | 0,0106 | 18,5 | 12,3 | contraste distinto en cada imagen |
| Sample6 | traslación | 11 | 100 % | 0,0038 | 0,0022; 0,0022 | 0,0062 | 21,0 | 80,7 | lista cerrada |
| Sample7 | traslación | 11 | 100 % | 0,0022 | 0,0080; 0,0086 | 0,0130 | 5,4 | 8,1 | contraste bajo |
| Sample8 | rotación 1–10° | 10 | 100 % | 0,0001 | 0,0017; 0,0017 | 0,0024 | 12,8 | 6,4 | las esquinas salen de la imagen (no observables) |
| Sample9 | rotación 1–10° | 10 | 100 % | 0,0008 | 0,0067; 0,0064 | 0,0099 | 18,8 | 9,4 | ídem |
| Sample14 | u(X) | 3 | 100 % | 0,0006 | 0,0172; 0,0167 | 0,0241 | 15,0 | 3,0 | MIG/σ < 3,9 y aun así 100 % |
| Sample15 | v(Y) | 8 | 100 % | 0,0007 | 0,0135; 0,0271 | 0,0322 | 11,3 | 5,6 | discontinuidad |
| Sample16 | traslación | 10 | 100 % | 0,0070 | 0,0152; 0,0077 | 0,0282 | 39,7 | 153 | ROI fija; σ con distorsión |

Sin verdad (la fracción válida es sobre todos los POI):

| Conjunto | Imágenes | Válidos | Nota |
| --- | --- | --- | --- |
| Sample10 | 9 | 93 % → 0 % | v de hasta ±105 px (gradiente extremo). En la última imagen la semilla automática falla por diseño (`SeedError`: razón de máximos 1,02 < 1,2 y 3 parejas SIFT) y no hay POI válidos |
| Sample11 | 9 | 95 % → 63 % | ídem, sin llegar a fallar |
| Sample11b | 5 | 100 % | |
| Sample12 | 11 | 94 % → 91 % | mapas y cortes en `salida/e7/Sample12_referencia*` |
| Sample13 | 51 | 53 % → 0 % | en serie; con D-057 (commit `9514880`), 0 % desde la imagen 27; ver §7.6 |
| Sample17 | 5 | 100 % → 98,5 % | fuera del plano; los POI de los bordes salen de la imagen |

- **«Sin intervención manual» (C-7):**
  - se cumple: un único script recorre el catálogo con la misma configuración, sin excepciones sin capturar;
  - la única opción por conjunto es la ROI de la 16, que es un dato del conjunto (como el recorte de la 14);
  - los conjuntos con verdad que no se correlan bien son los dos cuyo patrón no cumple R-S5.
- **El umbral de `zncc_min` (0,8)** se mantiene (D-056).
- **Sample14 cumple al 100 %** aunque su MIG/σ = 3,0 está por debajo de 3,9. El umbral de R-S5 es
  conservador (se calcula con el `k_P95` para σ_u ≤ 0,02 px, D-052 y D-066); su σ_u es 0,017 px.
- **Sample3b:** lejos del escalón (filas a más de 13 px de y = 256), el error medio es ≤ 0,0020 px y su σ ≤ 0,0024 px.
  - En los subsets que lo cortan, el error llega a ≈ 0,8 veces el salto: 0,038 px con 0,05 px y 0,405 px con
    0,5 px.
  - El subset promedia la discontinuidad, como se espera.
  - Estas cifras se calcularon aparte, con un guion del scratchpad, porque la campaña no separa las filas cercanas.

### 7.5 Muestras 2 y 4 con subsets mayores (información)

| Conjunto | Subset | Válidos (mediana; mín.) | σ_u (px) |
| --- | --- | --- | --- |
| Sample2 | 25 / 41 / 61 | 0,1 / 0,1 / 0,4 %; 0,03 % | — |
| Sample4 | 25 | 47 %; 24 % | 0,044 |
| Sample4 | 41 | 62 %; 50 % | 0,026 |
| Sample4 | 61 | 76 %; 71 % | 0,017 |

- **Sample2:** no se correla ni con 61 px.
  - Su ZNCC entre subsets homólogos es ≈ 0,7–0,85, al borde de `zncc_min`.
  - Su IC-GN agota `max_iter`: los vecinos de la semilla quedan en estado 1 y la propagación se detiene.
  - En el prototipo hizo falta bajar `zncc_min` a 0,5 y subir `max_iter` a 200 para correlarla, y aun así salió
    σ ≈ 0,14–0,29 px.
- **Sample4:** mejora con el subset, como en el artículo, que usó un subset grande.
- Es lo esperado con MIG/σ < 1: R-S5 rechaza estos patrones.

### 7.6 Muestra 13 en serie: `correlate` con `initial` (hallazgo, corregido en D-057)

**Hallazgo** (campaña con el commit `881306e`):
- **Sin `initial`:** cada imagen correlada contra la referencia da ≈ 53 % de válidos, que es la parte de la imagen
  con patrón. A partir de la imagen 14 baja y llega a 0 % en la 19.
- **El movimiento entre imágenes:** la mediana del desplazamiento salta 10–20 px entre imágenes consecutivas (de
  (−24; 8) a (−14; −9) px, y después hasta v = +26 px). Es más que el radio de convergencia del IC-GN, 4,5 px
  (D-045).
- **Qué hacía la serie con D-050:** con `initial` = resultado anterior, `correlate` comprobaba los POI del
  resultado anterior y aceptaba como semillas los que convergían.
  - En la imagen 1, de 11 267, solo uno convergió con ZNCC ≥ 0,8, y era falso: (−12,4; 4,1) px con ZNCC 0,959,
    cuando el valor es (−14,4; −9,4) con 0,998.
  - Como esa componente ya tenía semilla, no se buscaban semillas automáticas. La propagación moría en sus cuatro
    vecinos y la imagen quedaba con 0 % (imágenes 1 y 2).
  - En otras imágenes quedaban 2–10 POI falsos con estado 0. Tenían ZNCC 0,82–0,95 y estaban a 2,6–7,4 px de sus
    vecinos (0,4–1,0 px en el resto).

**Corrección (D-057):**
- Una semilla de `initial` debe converger a no más del radio de D-045 de su valor anterior.
- Si en una componente las aceptadas son menos de la mitad de los candidatos, se buscan semillas automáticas.
- Si estas fallan, vuelven las de `initial` que cumplen el radio.

Campaña con el commit `9514880` (válidos sobre todos los POI):

| Imágenes | D-050 | D-057 | Sin `initial` |
| --- | --- | --- | --- |
| 1 / 2 | 0 % / 0 % | 53,3 % / 52,8 % | 53,3 % / 52,8 % |
| 3 a 13 | 52,3 → 37,8 % | igual | igual |
| 14 / 15 / 16 | 33,4 / 28,8 / 21,0 % | 33,2 / 27,2 / 15,5 % | 33,2 / 27,2 / 15,5 % |
| 17 a 20 | 15,8 → 7,0 % | 12,7 → 5,7 % | 9,5 → 0 % |
| 21 a 26 | 4,4 → 1,5 % | 2,8 → 0,9 % (respaldo) | 0 % |
| 27 a 50 | 0 % | 0 % | 0 % |

- **Imágenes 1 a 16:** en el prototipo, con la misma regla, los POI válidos son los mismos que sin `initial`, con
  Δ(u, v) ≤ 5,8e-4 px.
- **Imágenes 14 a 16:** lo que se pierde frente a D-050 es una mezcla de POI falsos y de POI plausibles con ZNCC
  ≈ 0,83 (en la zona de la soldadura). Ahí las semillas automáticas sí encuentran semilla en la componente, así
  que el respaldo no actúa.
- **Imágenes 17 a 26:** `initial` sigue la soldadura donde las semillas automáticas ya no pueden.
- **Desde la imagen 27:** no queda nada con la referencia fija. La correlación incremental (actualizar la
  referencia) es de la etapa 6.
- **Mapas:** los de `salida/e7/Sample13_referencia*` son de la última imagen con algún POI válido.
- **Tiempo:** la serie tarda 635 s, frente a 583 s con D-050, porque se buscan semillas automáticas en más
  imágenes.

### 7.7 Muestras 14 y 15: cortes (para T-24)

| Conjunto | Configuración | Imagen | Ruido (px) | máx. \|sesgo\| (px) | RMSE (px) |
| --- | --- | --- | --- | --- | --- |
| Sample14 | referencia (paso 8) | L1 / L3 / L5 | 0,0161 / 0,0160 / 0,0160 | 0,0120 / 0,0120 / 0,0168 | 0,0167 / 0,0166 / 0,0169 |
| Sample14 | pautas (paso 5) | L1 / L3 / L5 | 0,0164 / 0,0162 / 0,0162 | 0,0130 / 0,0134 / 0,0177 | 0,0169 / 0,0167 / 0,0171 |
| Sample15 | referencia (paso 8) | K250 (las 8: K50–K400) | 0,0135 (0,0134–0,0138) | 0,167 (0,131–0,178) | 0,029 (0,026–0,030) |
| Sample15 | pautas (paso 5) | K250 (las 8) | 0,0135 (0,0133–0,0137) | 0,177 (0,171–0,178) | 0,027 (0,027–0,028) |

- **Sample14:** el sesgo máximo está en el extremo derecho, donde el periodo del seno es más corto. Es la
  atenuación por la función de forma (T-21).
- **Sample15:** el sesgo máximo está en la discontinuidad.
- **Región corregida en T-24** (desde 50 px, no 55; D-059): las cifras de la tabla son las corregidas, con el mismo
  código de correlación. La comparación con los 11 códigos publicados está en §9.2.

### 7.8 Línea base y conclusión

- **Línea base:** la clave `E-7` de `validacion/linea_base_etapa2.json` guarda, por conjunto de la lista cerrada,
  el valor de R-U1, el de R-U3, los válidos y si cumple, más los válidos mínimos y el RMSE máximo de cada conjunto
  (commit `881306e`).
- **Conclusión:** C-7, parte de T-22, cumplida. La parte de T-24 (comparación con los códigos publicados en las
  muestras 14 y 15) está en §9.2.

### 7.9 Qué no se ha medido aquí

- La deformación (ajuste de plano) en las muestras 14 y 15: es de T-24, con el VSG que corresponda a cada
  comparación.
- El orden 2, la quíntica y otros subsets en la lista cerrada.
- La validación del análisis de cortes con el ejemplo del código A (T-24).
- La muestra 13 con correlación incremental (etapa 6).
- Las imágenes de 12 bit propias: el Challenge es de 8 bit (D-031).

## 8. DIC Challenge 2.0 (T-23, E-8)

Campaña `validacion/challenge_2.py` con el commit `7b1ecf7` sin cambios, 8 procesos, 677 s (casi todo en el barrido
de subsets). Decisiones en D-058.

### 8.1 Verdad confirmada

Imágenes sin ruido, subset 41, orden 2 y paso 4, en las columnas con λ ≥ 85 px (231 columnas de POI). En cada
columna, ajuste por mínimos cuadrados a lo largo de y:

- **Star 1:** `v = 0,5·cos(2π(y − 250)/λ)`.
  - El máximo está en y = 250, a 0,049 px como mucho.
  - La amplitud coincide con la proyección teórica (A.10) a 0,35 % como mucho.
- **Star 3:** `∂v/∂Y = 0,05·cos(2π(Y − 250)/λ)`, es decir, el gradiente del desplazamiento.
  - La amplitud coincide con la teoría a 0,45 %.
  - |pendiente media| ≤ 2,0e-5. Si la deformación de ±5 % fuera la de Green-Lagrange (`E_yy`), daría −6,25e-4, más
    un segundo armónico de ≈ 5e-4 que tampoco aparece.
  - «Lagrangiana» en el artículo se refiere a la descripción (coordenadas de referencia), no al tensor de
    Green-Lagrange.
- **λ(x):** las fórmulas del artículo, con x = columna + 1.
  - Star 1 a 4: `10 + 140·x/2000`, de la nota al pie.
  - Star 5 y 6: `10 + 290·(x − 1)/4000`, de la ec. 1.
  - La nota al pie dice «de 10,07 a 149,93 px», pero su fórmula da 150,00 en x = 2000. Se usa la fórmula; la
    diferencia es de 0,07 px (0,05 %).

### 8.2 Método (definiciones del artículo)

- **Corte:** la fila y = 250, donde la verdad tiene amplitud constante. La rejilla se ancla en ella
  (`grid_origin = (0, 250)`).
- **Razón:** v/0,5 o ε_yy/0,05, frente a λ(x). ε_yy = ∂v/∂Y sale del ajuste de plano (D-051).
- **ℓ₁₀%:** donde el polinomio de orden 12 ajustado a la razón cruza 0,9 por primera vez, recorriendo desde el mayor
  periodo.
  - Si ya está por debajo en el mayor periodo, ℓ₁₀% queda fuera del rango (`> λmax`).
- **Ruido:** σ (ddof = 1) del mismo corte en la imagen sin deformar con ruido.
- **MEI:** σ·ℓ₁₀% (desplazamiento) y σ·ℓ₁₀%² (deformación). El de un «código» (barrido de subsets) es la media de los
  tres menores, como en el artículo.
- **Teoría:** la razón teórica es la proyección sobre la función de forma (`resolucion.razon_teorica`, T-21). En
  deformación se multiplica por la transferencia del ajuste de plano de `n_w` POI a paso `s`:
  `Σ k·sin(ωk) / (ω Σ k²)`, comprobada a 1e-10 con `plane_fit_gradient_ref`.
- **Criterio de coherencia:** `|ℓ₁₀%,medido / ℓ₁₀%,teo − 1| ≤ 5 %`, con ℓ₁₀%,teo el mismo ajuste de orden 12 aplicado
  a la razón teórica en las mismas x.
  - El propio ajuste tiene sesgo: sobre la teoría da 99,3 px en Star 1 a 4 y 96,2 px en Star 5 (rango de 10 a
    300 px), frente a 99,8 px exactos con subset 25.
  - Comparar con el mismo ajuste lo elimina. Si la teoría queda fuera del rango, la medida también debe quedar.

### 8.3 Resultados con la referencia y la fina

| Conjunto | Config. | Tipo | VSG (px) | ℓ₁₀% medido (px) | ℓ₁₀% teo., ajuste (px) | ℓ₁₀% teo., exacto (px) | Desv. | Válidos en el corte |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Star1 | referencia | desplazamiento | 73 | 97,9 | 99,3 | 99,8 | −1,40 % | 100 % |
| Star1 | fina | desplazamiento | 37 | 82,5 | 83,5 | 83,8 | −1,21 % | 99,8 % |
| Star2 | referencia | desplazamiento | 73 | 98,4 | 99,3 | 99,8 | −0,94 % | 100 % |
| Star2 | fina | desplazamiento | 37 | 82,8 | 83,5 | 83,8 | −0,80 % | 99,8 % |
| Star3 | referencia | deformación | 73 | > 150 | > 150 | 195,2 | — | 100 % |
| Star3 | fina | deformación | 37 | 99,4 | 101,1 | 101,9 | −1,69 % | 99,8 % |
| Star4 | referencia | deformación | 73 | > 150 | > 150 | 195,2 | — | 100 % |
| Star4 | fina | deformación | 37 | 101,4 | 101,1 | 101,9 | +0,34 % | 99,8 % |
| Star5 | referencia | desplazamiento | 73 | 94,4 | 96,2 | 99,8 | −1,84 % | 100 % |
| Star5 | fina | desplazamiento | 37 | 83,0 | 83,5 | 83,8 | −0,62 % | 99,9 % |
| Star6 | referencia | deformación | 73 | 194,9 | 195,5 | 195,2 | −0,31 % | 100 % |
| Star6 | fina | deformación | 37 | 98,9 | 101,2 | 101,9 | −2,29 % | 99,9 % |

**C-8, parte de T-23: cumplida.**
- Las 12 combinaciones son coherentes con la teoría: |desv.| ≤ 2,3 % frente a 5 %.
- En Star 3 y 4, con la referencia, ℓ₁₀% de la deformación (195 px, teoría) queda fuera del rango de 150 px, en la
  medida y en la teoría.
- La verdad está confirmada (§8.1).
- Coherencia con T-21: ℓ₁₀% ≈ 4·L con orden 1 (99,8 px con L = 25 y 83,8 px con L = 21).

| Conjunto | Config. | Tipo | σ | ℓ₁₀% (px) | MEI |
| --- | --- | --- | --- | --- | --- |
| Star2 | referencia | desplazamiento | 0,0056 px | 98,4 | 0,548 px² |
| Star2 | fina | desplazamiento | 0,0072 px | 82,8 | 0,596 px² |
| Star5 | referencia | desplazamiento | 0,0064 px | 94,4 | 0,608 px² |
| Star5 | fina | desplazamiento | 0,0075 px | 83,0 | 0,623 px² |
| Star4 | referencia | deformación | 109 µε | > 150 | — |
| Star4 | fina | deformación | 486 µε | 101,4 | 5,00 px² |
| Star6 | referencia | deformación | 125 µε | 194,9 | 4,75 px² |
| Star6 | fina | deformación | 529 µε | 98,9 | 5,17 px² |

- **Unidades del MEI de deformación:** σ_ε·ℓ² con σ_ε adimensional y ℓ en px. Por ejemplo, 125e-6 × 194,9² = 4,75
  px².
- **Ruido frente a E-1 y E-3:**
  - El de desplazamiento con la referencia (0,0056–0,0064 px) es del orden del de las sintéticas propias (0,0051 px
    con σ̂ + 2u, E-1).
  - El de deformación (109–125 µε con VSG 73 y 486–529 µε con VSG 37) es algo mayor que en E-3 (102 y 414 µε): el
    patrón y el ruido son otros.
  - En el corte hay 250–500 POI correlados (el subset solapa), así que esta σ es la del artículo, no la de D-035.

### 8.4 Barrido de subsets (información, para T-24)

Desplazamiento, paso 4, subsets de 9 a 49 de 4 en 4 (como los `Results/` de Local.Affine.B), órdenes 1 y 2:

| Conjunto | Orden | MEI del código (media de los 3 menores) | ℓ₁₀% (subset 9 → 49) | σ (subset 9 → 49) |
| --- | --- | --- | --- | --- |
| Star2 | 1 | 0,542 px² | 36,1 → > 150 px (desde el subset 37) | 0,0214 → 0,0026 px |
| Star2 | 2 | 0,330 px² | 18,3 → 64,6 px | 0,0456 → 0,0051 px |
| Star5 | 1 | 0,570 px² | 36,3 → 190,0 px | 0,0219 → 0,0032 px |
| Star5 | 2 | 0,352 px² | 24,0 → 61,8 px | 0,0456 → 0,0056 px |

- **ℓ₁₀% frente a la teoría:** sigue la teoría (≈ 4·L con orden 1 y ≈ 1,29·L con orden 2), a ±5 % del mismo ajuste
  sobre la teoría, salvo en tres casos.
  - Orden 2 con subset 9 (ℓ₁₀% medido de 18 y 24 px frente a 11 px) y con subset 13 en Star 5 (+20 %): el ℓ₁₀%
    teórico, 11 y 17 px, está en el borde del menor periodo de la imagen (10 px) y el ruido domina.
  - Star 5, orden 1, subset 37: −5,9 %.
  - Ninguno de esos puntos entra en el MEI del código.
- **Orden 2 frente a orden 1:** el orden 2 da un MEI un 38–39 % menor, como los códigos cuadráticos del artículo.
- **MEI frente al subset:** baja con L, sin llegar a ser constante como describe el artículo salvo en los subsets
  más pequeños.
  - Orden 1: de 0,77 a 0,52 px² entre los subsets 9 y 33 en Star 2. A partir del 37, ℓ₁₀% queda fuera del rango.
  - Orden 2: de 0,83 a 0,33 px²; se estabiliza desde el subset 33, en 0,33–0,34 px².
- La comparación con los códigos publicados está en §9.3.

### 8.5 Línea base, conclusión y lo que no se ha medido

- **Línea base:** la clave `E-8` de `validacion/linea_base_etapa2.json` guarda, por conjunto y configuración, ℓ₁₀%
  medido, el teórico y la desviación, más σ, ℓ₁₀% y MEI, el MEI de cada «código» del barrido y la verdad.
- **Conclusión:** C-8, parte de T-23, cumplida. La comparación según DE-1 (T-24) está en §9.
- **No se ha medido:**
  - el MEI de deformación con el barrido (VSG variables), que es lo de la figura 12 del artículo;
  - el efecto del paso en el corte (los códigos publicados dan un valor por píxel);
  - los cortes en otras filas (el artículo usa solo la central);
  - la quíntica.

## 9. Comparación con los códigos publicados (T-24)

`validacion/comparacion_codigos.py`, commit `f1593e4` sin cambios, 8 procesos, 314 s. Criterio: D-030, modificado por
D-059. «Dentro del intervalo» es un límite superior; no ser peor que la mediana es un objetivo, no una condición.

### 9.1 Validación del análisis

- **Challenge 1.0**, con el fichero de ejemplo del código A (calculado; tabla del artículo):

| Muestra | Ruido (px) | Sesgo máx. (px) | RMSE (px), informativo |
| --- | --- | --- | --- |
| Sample14 | 0,0048; 0,005 | 0,0562; 0,056 | 0,0225; 0,022 |
| Sample15 | 0,0111; 0,0111 | 0,2723; 0,273 | 0,0444; 0,045 |

  - El RMSE de Sample15 se sale de la tolerancia que fijaba el plan (±0,0006 px) por 0,00002 px. El usuario decidió,
    visto el resultado, dejar el RMSE como información (D-059). El artículo avisa (nota 3) de que sus tablas, hechas
    con LabVIEW, difieren algo de los scripts de MATLAB, que son los que se han seguido.
- **Challenge 2.0**, MEI respecto a Local.Affine.B (calculado; rótulo de la figura 11): A +6,4 (+6), D +15,5 (+14),
  E +5,6 (+6), F −4,4 (−4), G +80,9 (+83) y H +5,6 % (+5). Todos a ±3 puntos.
- **Corrección de T-22:** la región de los cortes empezaba en 55 px y debe empezar en 50. `*_ReadData.m` completa
  la matriz desde 0, así que el índice 11 es 50 px; el artículo da (50, 50) a (545, 1995) y a (940, 1925). Las cifras
  propias cambian ≤ 0,0016 px (el sesgo de Sample14 L3 con paso 5) y ningún veredicto cambia. §7.7 ya lleva las corregidas.

### 9.2 Challenge 1.0 (C-7)

Desplazamiento, paso 5, orden 1, frente a los 11 códigos (A a K). El artículo no dice cuáles son locales, así que el
intervalo es el de todos.

| Métrica (px) | Publicado: mín.–máx.; mediana | Propio, subset 31 (criterio) | Propio, subset 25 (por defecto) |
| --- | --- | --- | --- |
| Sample14 L5, ruido | 0,005–0,015; 0,011 | 0,0124: dentro, peor que la mediana | **0,0162: fuera** |
| Sample14 L5, sesgo máx. | 0,012–0,056; 0,018 | 0,0207: dentro, peor que la mediana | 0,0177: mejor que la mediana |
| Sample14 L5, RMSE (inf.) | 0,010–0,022; 0,013 | 0,0138 | 0,0171 |
| Sample15 K250, ruido | 0,0096–0,0256; 0,0143 | 0,0109: mejor que la mediana | 0,0135: mejor que la mediana |
| Sample15 K250, sesgo máx. | 0,089–0,363; 0,185 | 0,216: dentro, peor que la mediana | 0,177: mejor que la mediana |
| Sample15 K250, RMSE (inf.) | 0,023–0,100; 0,028 | 0,0348 | 0,0273 |

**C-7: cumplida con subset 31.** Con la configuración por defecto **no** se cumpliría, por el ruido de Sample14.
- El subset 31 se eligió después de conocer ese resultado (decisión del usuario, D-059). Cada participante eligió su
  configuración y el artículo no la publica.
- El ruido teórico de un subset sin ponderar, `√2·σ_n/√(N·⟨g²⟩)`, es 0,0160 px con 25 y 0,0129 px con 31. El medido es
  0,0162 y 0,0124: está al nivel de la teoría, así que la diferencia viene del tamaño del subset.
- Es una estimación y no una cota: con 31 la medida queda un 4 % por debajo, y un código que filtre sus resultados
  puede bajar más.

### 9.3 Challenge 2.0 (C-8)

Mismas funciones para los CSV de `Results/` que para el código propio. Orden 1 frente a los locales afines:

| Métrica | Publicado: mín.–máx.; mediana | n | Propio | Resultado |
| --- | --- | --- | --- | --- |
| Star 5, MEI (px²) | 0,361–0,654; 0,597 | 7 | 0,570 | Mejor que la mediana |
| Star 5, σ con subset 25 (px) | 0,00504–0,00721; 0,00640 | 7 | 0,00641 | Dentro; 0,2 % peor que la mediana |
| Star 5, ℓ₁₀% con subset 25 (px) | 70,5–101,0; 98,0 | 7 | 94,1 | Mejor que la mediana |
| Star 6, MEI de deformación (px²) | 3,61–11,9; 4,56 | 5 | 4,82 | Dentro; 6 % peor que la mediana |

**C-8, parte de T-24: cumplida.**
- **Star 5:** el máximo excluye Local.Affine.G (1,02), atípico también para el artículo; la mediana lo incluye. A
  subset 25 se interpola en log-log.
- **Star 6:** subset 25, paso 8, ventanas de 3 a 11 POI.
- **Objetivo (mediana):** se alcanza en 3 de las 8 métricas del criterio: ruido de Sample15, y MEI y ℓ₁₀% de Star 5.

**Orden 2 frente a los `Local.Quad` (información):**

| Métrica | Publicado: mín.–máx.; mediana | Propio |
| --- | --- | --- |
| Star 5, MEI (px²) | 0,356–0,368; 0,364 | 0,352, mejor que todos |
| Star 6, MEI de deformación (px²) | 1,54–2,98; 2,25 | 3,55 (subset 21), 3,09 (29) y 2,60 (41) |

- En deformación, el orden 2 **queda fuera del intervalo** con los subsets 21 y 29. La deformación sale del ajuste de
  plano (D-051), no del gradiente de la función de forma. Si se quiere usar el orden 2 para deformación, conviene
  revisarlo.

### 9.4 Los ficheros de `Results/`

- Se leen los 54; dos están vacíos (`*_None.csv`).
- **Repetidos:**
  - `Local.B` es idéntico a `Local.Affine.C` en desplazamiento.
  - La deformación de `Local.Affine.D` es la de `Local.Quad.C`, en %. No cuenta como afín: no se sabe de cuál de los
    dos códigos es.
- **Sin ℓ₁₀%:** la deformación de `Local.Affine.G` (el artículo tampoco la incluye).
- **Local.Affine.H**, deformación: cae en los bordes de la imagen y solo 3 de sus 12 ventanas dan ℓ₁₀%. Sale 5,25, y
  ≈ 4,9 en la figura 13. No cambia ni el máximo ni la mediana.

### 9.5 Lo que no se ha comparado

- La deformación de las muestras 14 y 15: se calcula (VSG 51: ruido de 605 y 563 µε), pero los artículos no dan el VSG
  de cada código.
- Las frecuencias de corte de la tabla 6 (1.0).
- OpenCorr y DICe (alternativa de D-030): no han hecho falta.

## 10. Tiempos (T-27, E-12)

Información para la etapa 7: no hay límite que cumplir. R-T1 (≤ 60 s por estado) se juzga en el PC de producción (D-011),
que no se ha medido.

### 10.1 Método

- **Script:** `validacion/tiempos.py` (commit `070dc25`, árbol limpio); tests en `src/tests/test_tiempos.py`. Ejecución:
  `python validacion/tiempos.py --procesos 4` (≈ 15 min); salida en `salida/e12/resultados.json`.
- **Equipo:** i7-11800H (8 núcleos, 16 hilos), 16 GB, Windows 11, plan de energía «Recomendado por HP», Python 3.11.9,
  NumPy 2.4.6, OpenCV 5.1.0, núcleo 0.2.0. Un hilo, salvo en el reparto en hilos y en la semilla por características
  (OpenCV usa los suyos).
- **Imágenes:** 4504 × 4504 px, motas de 4 px, con ruido, generadas por teselas (≤ 10⁻¹² de la imagen entera). Par de
  tracción (εxx = 0,5 %, εyy = −0,15 % y traslación) y par con giro de 15°.
- **Cifras:** mediana de 5 repeticiones (3 en `correlate` y sus partes), con mínimo y máximo. Cada parte, en un proceso nuevo
  que solo carga las imágenes; la memoria es el pico residente de ese proceso.

### 10.2 Resultados

| Medida | Mediana | Mín.–máx. | Iteraciones |
| --- | --- | --- | --- |
| Prefiltro, cúbica | 0,193 s | 0,187–0,195 | — |
| Prefiltro, quíntica | 0,314 s | 0,312–0,316 | — |
| IC-GN, cúbica, orden 1 | 198 µs/POI | 196–199 | 3,11 |
| IC-GN, cúbica, orden 2 | 295 µs/POI | 294–299 | 3,71 |
| IC-GN, quíntica, orden 1 | 297 µs/POI | 292–299 | 3,27 |
| IC-GN, quíntica, orden 2 | 406 µs/POI | 404–409 | 3,90 |

IC-GN con 20 000 POI al azar y subset 25, desde la verdad más 0,1 px de ruido. La quíntica cuesta 1,5 veces más que la
cúbica con orden 1 y 1,4 con orden 2.

**`correlate` completo** (ROI central del 50 % del área, paso 8: 158 404 POI; cúbica):

| Medida | Orden 1 | Orden 2 |
| --- | --- | --- |
| Total | 31,5 s (31,4–31,9) | 45,3 s (45,3–45,4) |
| Semillas (FFT) | 2,40 s | 2,40 s |
| Propagación con IC-GN | 29,0 s | 43,0 s |
| Total por POI | 199 µs | 286 µs |
| POI válidos | 100 % | 99,997 % (4 sin converger) |
| RMS de `(u, v)` frente a la verdad | 0,0071 px | 0,0138 px |
| Pico de memoria | 1,26 GiB | 1,26 GiB |

**Reparto del IC-GN en hilos** (`icgn_batch` por trozos, 20 000 POI, cúbica, orden 1):

| Hilos | 1 | 2 | 4 | 8 | 16 |
| --- | --- | --- | --- | --- | --- |
| Tiempo [s] | 3,93 | 1,98 | 1,04 | 0,61 | 0,53 |
| Aceleración | 1 | 1,99 | 3,76 | 6,45 | 7,44 |

La dispersión pasa del 10 % con 4 hilos (11 %) y con 8 (19 %); en las demás medidas, no.

**Semilla por características con giro de 15°** (D-062): 8,95 s (8,88–9,15), 1296 parejas, a 0,004 px de la verdad y con
un pico de 5,24 GiB.

### 10.3 Sumas compensadas (D-015)

Se comparó el núcleo con una copia, fuera del repositorio, con sumas simples en el IC-GN. Mismo lote, dos rondas alternadas:

| | Compensadas [µs/POI] | Simples [µs/POI] | Parte del tiempo |
| --- | --- | --- | --- |
| Cúbica, orden 1 | 194 | 177 | 9 % |
| Cúbica, orden 2 | 293 | 250 | 15 % |
| Quíntica, orden 1 | 293 | 274 | 7 % |
| Quíntica, orden 2 | 405 | 360 | 11 % |

No son el cuello de botella. Sin ellas, `(u, v)` cambia ≤ 6·10⁻¹⁴ px y las iteraciones son las mismas. Se mantienen.

### 10.4 Lectura para la etapa 7

- Tres correlaciones por estado con un hilo serían ≈ 95 s (3 × 31,5 s), más que los 60 s de R-T1. Es una extrapolación con
  imágenes 2D: la correlación entre cámaras puede costar otra cosa.
- El 92 % del tiempo es la propagación con IC-GN, que hoy es secuencial (A-5). El IC-GN por lotes escala bien hasta los
  8 núcleos físicos. Si la propagación escalara igual (×6,45), un estado costaría ≈ 21 s; es una estimación optimista, sin comprobar.
- En esa cuenta, las semillas (2,4 s) y lo demás se dejan como están.

### 10.5 Lo que no cubre

- El PC de producción (i9): el script se ejecuta allí sin cambios.
- Imágenes reales, ROI con huecos y deformaciones grandes.
- Una semilla imposible en 4504 px tarda 48 s en descartarse (una sola medida) y se prueban hasta 20 por componente: ver
  los límites de D-062.

## 11. Movimiento rígido con semillas automáticas y propagación (T-11, T-12; E-13)

Cierra C-3 de `plan_etapa2.md`: sin intervención del usuario, traslaciones de hasta ¼ del campo y rotaciones de
hasta ±10°, solas y combinadas, con 100 % de semillas correctas y ≥ 99,9 % de POI válidos. Decisión: **D-047**.

### 11.1 Método

- **Script:** `validacion/movimiento_rigido.py` (commit de la T-12); tests en `src/tests/test_movimiento_rigido.py`.
  Ejecución: `python validacion/movimiento_rigido.py` (≈ 3,5 min en el PC de desarrollo); salida en
  `salida/e13/resultados.json`.
- **Imágenes:** 512 × 512 px, `Camera()` por defecto con ruido y cuantización, speckle de 4 px, patrón con margen
  de ½ lado (D-047). Cada realización con su patrón, su ruido y su movimiento (`SeedSequence(2026).spawn(64)`).
- **Movimientos:** 50 realizaciones al azar (17 traslaciones uniformes en ±128 px por eje, 17 rotaciones uniformes
  en ±10° alrededor del centro y 16 combinadas) y, después, **14 casos extremos fijos**: ±10° solos, (±128, ±128)
  px solos y las 8 combinaciones. Los extremos se añadieron tras ver que la muestra al azar cubría de −9,9° a
  +6,9° y hasta 127 px; no cambian las 50 primeras.
- **Correlación:** `make_grid` (subset 25, paso 8, cúbica, sin ROI: 2704 POI), `auto_seeds` (T-11, una semilla
  por componente) y `propagate` (C++), con `tol = 1e-4`, `max_iter = 35` y ZNCC mínimo 0,8.
- **Métricas** (fijadas antes de ejecutar): semilla correcta = su POI con estado 0 a ≤ 0,1 px de la verdad; POI
  observable = las cuatro esquinas de su subset, deformadas con la verdad, a ≥ 6 px del borde; POI válido =
  estado 0 a ≤ 0,1 px. Convergencia falsa = estado 0 a más de 0,1 px.
- **Reproducibilidad:** dos ejecuciones con la misma semilla dan el mismo JSON (salvo tiempos y commit); lo
  comprueba un test con una ejecución mínima.

### 11.2 Resultados

| Movimiento | Realizaciones | Semillas correctas | POI válidos / observables | Mínimo por realización | Falsos |
| --- | --- | --- | --- | --- | --- |
| Traslación | 17 | 17 / 17 | 44 893 / 44 893 (100 %) | 100 % | 0 |
| Rotación | 17 | 17 / 17 | 57 521 / 57 521 (100 %) | 100 % | 0 |
| Combinado | 16 | 16 / 16 | 41 749 / 41 749 (100 %) | 100 % | 0 |
| Extremos | 14 | 14 / 14 | 28 693 / 28 694 (99,997 %) | 99,946 % | 0 |
| **Total** | **64** | **64 / 64 (100 %)** | **172 856 / 172 857 (99,9994 %)** | **99,946 %** | **0** |

- **C-3 cumplida** (100 % de semillas correctas y ≥ 99,9 % de POI válidos), también en cada realización.
- **Semillas:** 59 por ZNCC con FFT y 5 por características (todas en los extremos combinados con ±128 px y ±10°;
  en los tres mirados, la razón del pico de la FFT es 1,02–1,10, por debajo de 1,2, y las características
  dan 556–1234 inliers); error del valor inicial ≤ 0,77 px, dentro del radio de 4,5 px de D-045.
- **El POI no válido** (+10° con (−128, 128) px, POI (128, 152)) está a 0,008 px del margen de D-041 con la
  verdad: la primera iteración, desde el valor transferido, pisa el margen y queda con estado 3. Es el efecto de
  borde esperado de la definición de observable; hay también 1 POI válido no observable (el caso simétrico).
- **POI no observables:** entre 0 y 44 % de la rejilla según el movimiento. Terminan con estado 3 (subset fuera)
  o 6 (no alcanzado); ninguno con estado 0 lejos de la verdad.
- **Exactitud de los válidos** (no es un criterio de T-12): error RMS por realización 0,0071 px de mediana
  (máximo 0,0074) y máximo 0,036 px.
- **Tiempo** (i7-11800H, un hilo): semillas 30 ms de mediana (máximo 0,15 s, con características); propagación
  0,54 s por imagen, 0,16 ms por POI.
- **Errores introducidos a propósito** (tests de `test_propagation.py`, `test_movimiento_rigido.py` y
  `test_propagation.cpp`): montículo de máximos, transferencia sin las derivadas, Δ con el signo cambiado, sin
  comprobar la ROI y umbral de ZNCC ignorado, en Python y en C++; los diez hacen fallar algún test.

### 11.3 Qué no se ha medido aquí

- ROI distintas del rectángulo completo con movimiento grande (la U y el agujero se prueban con deformación
  pequeña en `test_propagation.py`).
- Deformaciones no rígidas grandes, discontinuidades (solo el salto de 5 px de los tests), motas de 3 y 5 px.
- Imágenes reales y tiempos en el PC de producción.

## 12. MIG frente al ruido y umbral de R-S5 (T-17, E-9)

Para C-6 de `plan_etapa2.md`. Decisión: **D-052**. Script: `validacion/mig_umbral.py` (salida en
`salida/e9/resultados.json`). Commit de la medida: `1a12433` más los cambios de la T-17 (los del commit
`T-17: MIG …`), semilla 2026, Windows, Python 3.11.9, NumPy 2.4.6, núcleo 0.2.0; 100 s.

### 12.1 Método

- **MIG** (`dic2d.mig`): ec. 5 de Pan, Lu y Xie (2010), `Σ|∇f|/(W·H)`, con diferencias centrales y sobre los píxeles
  interiores; se mide sobre la imagen de referencia con su ruido.
- **Par estático:** misma escena con ruido independiente. `σ_ruido = std(I₂ − I₁)/√2` (ruido equivalente por imagen
  del par; vale también si la referencia no tiene ruido). `σ_u = √((var u + var v)/2)` en los POI con estado 0 de
  `dic2d.correlate` por defecto (subset 25, paso 8, orden 1, cúbica). `k = σ_u·MIG/σ_ruido`.
- **Teoría** (ec. 4 y 6 del artículo): `σ_u ≈ √2·σ/(N·MIG)`, es decir, `k₀ = √2/25 = 0,0566`.
- **Sintéticas** de 256 × 256 px: diámetro de mota 3, 4, 5 y 7 px; cobertura nominal 0,20, 0,34 y 0,45 (fracción
  oscura medida 30–35 %, 50–54 % y 62–67 %); contraste 0,75, 0,50 y 0,25 del pozo; ruido ×0,5, ×1 y ×2 (pozo de
  40 000, 10 000 y 2 500 e⁻, 12 bit); 3 patrones por combinación: 324 pares.
- **Conformes** (R-S1 a R-S3): diámetro 3–5 px, fracción oscura 40–60 % y contraste ≥ 0,5. Quedan 54 pares (los de
  cobertura 0,34): las coberturas 0,20 y 0,45 caen fuera de R-S2 y solo sirven de información.

### 12.2 Resultados en sintéticas

| Diámetro (px) | Contraste | MIG (DN/px) | k mediana | k mín. | k máx. | Conformes |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | 0,75 | 452 | 0,065 | 0,056 | 0,075 | 9/27 |
| 3 | 0,50 | 303 | 0,066 | 0,057 | 0,073 | 9/27 |
| 3 | 0,25 | 155 | 0,069 | 0,060 | 0,078 | 0/27 |
| 4 | 0,75 | 372 | 0,068 | 0,061 | 0,075 | 9/27 |
| 4 | 0,50 | 251 | 0,070 | 0,064 | 0,100 | 9/27 |
| 4 | 0,25 | 129 | 0,074 | 0,065 | 0,096 | 0/27 |
| 5 | 0,75 | 314 | 0,076 | 0,065 | 0,102 | 9/27 |
| 5 | 0,50 | 211 | 0,077 | 0,071 | 0,093 | 9/27 |
| 5 | 0,25 | 111 | 0,088 | 0,068 | 0,112 | 0/27 |
| 7 | 0,75 | 236 | 0,099 | 0,082 | 0,179 | 0/27 |
| 7 | 0,50 | 160 | 0,103 | 0,085 | 0,198 | 0/27 |
| 7 | 0,25 | 85 | 0,123 | 0,086 | 0,155 | 0/27 |

(Cada fila agrupa las tres coberturas, los tres ruidos y los tres patrones.)

- **Conformes:** `k` mediana 0,070, banda P5–P95 **0,063–0,077** (mín. 0,062, máx. 0,084); por diámetro, medianas
  0,066 (3 px), 0,070 (4 px) y 0,076 (5 px). Es 1,1–1,4 veces `k₀`: la aproximación del artículo (ec. 6) sustituye
  `√(Σf_x²)` por `N·MIG`.
- `k` no depende del nivel de ruido (σ_u es proporcional a σ_ruido) ni del contraste dentro de lo conforme, pero
  **crece con el tamaño de mota**: 0,08–0,20 con 7 px. Con motas grandes y escasas el MIG global no representa a cada
  subset. Por eso el umbral solo vale junto con R-S1 a R-S3, no los sustituye.
- POI válidos: 100 % en todos los conformes. En los no conformes, desde 18,9 % (7 px, cobertura 0,20, contraste
  0,25 y ruido ×2): allí `σ_u` se calcula sobre pocos POI.

### 12.3 Umbral

`σ_u ≤ σ_objetivo` con `k = k_P95 = 0,0774`:

| σ_objetivo | `MIG/σ_ruido` mínimo | MIG mínimo con la cámara por defecto (σ_ruido = 28,3 DN, 12 bit) |
| --- | --- | --- |
| 0,02 px (R-U1) | **3,9** | 110 DN/px |
| 0,01 px (objetivo; A-7) | 7,7 | 219 DN/px |

**Confirmado con imágenes reales en la T-26 (§14, D-066).** Era provisional (A-3) porque el ruido de la
cámara sintética es orientativo y faltaba medir con imágenes reales de las DMK. El patrón de referencia (4 px, 50 %, contraste 0,75) da MIG ≈ 390 DN/px y
MIG/σ_ruido ≈ 13,8: cumple con margen.

### 12.4 Comprobación con el DIC Challenge

| Conjunto | Tipo | MIG (DN/px, 8 bit) | MIG (12 bit) | σ_ruido (GL) | σ_u (px) | k | En la banda |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Sample3 | par estático (referencia y 000) | 16,01 | 257,1 | 1,079 | 0,0048 | 0,072 | sí |
| Sample6 | par estático (referencia y Y00 X00) | 20,98 | 336,9 | 0,281 | 0,0007 | 0,051 | no (por debajo) |
| Sample7 | par estático (referencia y Y00 X00) | 5,37 | 86,3 | 0,613 | 0,0074 | 0,064 | sí |
| Star2 | par estático, recorte central de 512 px | 21,61 | 347,1 | 2,070 | 0,0061 | 0,064 | sí |
| Star4 | ídem | 21,61 | 347,1 | 2,071 | 0,0062 | 0,065 | sí |
| Star5 | ídem | 21,58 | 346,6 | 2,076 | 0,0064 | 0,067 | sí |
| Star6 | ídem | 21,59 | 346,6 | 2,070 | 0,0061 | 0,064 | sí |
| Sample16 | experimental, ruido nominal 0,26 GL | 34,35 | 551,6 | 0,260 | 0,0352 | 4,65 | no comparable |

- Seis de los siete pares estáticos caen en la banda de las sintéticas. Sample6, seudoexperimental por agrupación de
  píxeles, queda por debajo: su σ_u es menor que la predicha, así que el umbral es conservador para ella.
- **Sample16 no sirve para `k`:** no tiene par estático, y su σ_u espacial crece con el desplazamiento (0,014 px con
  0,1 px y 0,063 px con 0,5 px en `u`; no se explica con un plano, que solo quita < 0,001 px). Es error sistemático
  de las imágenes reales, no ruido, con ruido nominal 0,26 GL frente a 0,0005 px predichos. Se registra como aviso:
  en imágenes reales, el MIG predice solo la parte aleatoria.

### 12.5 Qué no se ha medido aquí

- Imágenes reales de las DMK 38UX541: medidas después, en la T-26 (§14), que confirma el umbral.
- Otros subsets (la relación es para 25 px; el artículo predice `k ∝ 1/N`), otros interpolantes y orden 2.
- Ruido no gaussiano o con correlación espacial (salvo el de la Star, heterocedástico).

## 13. Ruido real de las DMK 38UX541 (T-26, E-15)

Decisión: **D-065**. Script: `validacion/camara_real.py`, commit `907f308` sin cambios locales, 8 procesos, 410 s con la
§14 (Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0); salida en `salida/t26/resultados.json`.

### 13.1 Imágenes

- Dos cámaras, 127 imágenes cada una, del 22-12-2026, en `datasets/dmk38ux541/` (fuera de git). Las 254 huellas SHA-256
  están en `validacion/inventario_dmk38ux541.json`.
- Ajustes comprobados en los ficheros de IC Capture, guardados con la serie B5: Mono16, ganancia 0 dB, gamma 1, nivel de
  negro 240; automáticos, nitidez, reducción de ruido, tabla de intensidad y mapa de tonos, desactivados.

| Serie | Qué | Exposición (ms) | Imágenes por cámara |
| --- | --- | --- | --- |
| A1 | Objetivo tapado | 0,001 | 10 |
| A2 | Objetivo tapado | 200 | 10 |
| A3 | Superficie blanca uniforme, a 70 cm | 10; 20; 40; 62,5; 83,3; 100; 125; 142,8; 166,6; 200; 250 | 2 de cada |
| A4 | Ídem | 100 | 20 |

### 13.2 Método

- Modelo `DN = negro + K·e⁻`. En bloques de 32 × 32 px de cada par de la A3, `v = var(b − a)/2` y `m` = media.
- `K = Σ(v − v₀)/Σ(m − negro)`, con los bloques de `m ≤ 2000 DN`; `v₀` es la varianza en oscuro. El valor es la media de
  las 11 exposiciones y `u(K)`, su dispersión entre √11.
- Lectura = `√(v₀ − 1/12)/K`; el 1/12 es la cuantización.
- Con pares sintéticos de parámetros conocidos, el método recupera la ganancia al 1 % y la lectura al 5 % (test).

### 13.3 Resultados

| Magnitud (± 2u) | Cámara 1 | Cámara 2 |
| --- | --- | --- |
| Nivel de negro (DN) | 239,66 | 239,84 |
| `K` (DN/e⁻) | 0,4178 ± 0,0014 | 0,4134 ± 0,0012 |
| Ruido de lectura (e⁻) | 2,13 ± 0,12 | 2,11 ± 0,01 |
| Señal hasta la saturación (e⁻, nominal) | 9224 | 9323 |
| Saturación (DN); píxeles saturados a 250 ms | 4094; 2 730 273 | 4094; 2 678 715 |
| Codo de la no linealidad, 1 % (DN) | 2738 | 2726 |
| Correlación entre píxeles vecinos, máx. | 0,0016 | 0,0013 |
| Varianza de la A4 entre la predicha | 1,0016 | 1,0013 |
| Ruido fijo con luz, PRNU (información) | 0,35 % | 0,35 % |

- **Ruido blanco:** los píxeles vecinos no están correlacionados, como supone el generador.
- **Comprobación independiente:** la A4 no interviene en el ajuste y coincide al 0,2 %.
- **Sin corriente oscura apreciable:** el negro no sube entre 0,001 y 200 ms.
- **`K` crece algo con la exposición:** de 0,412 a 0,420 en la cámara 1 y de 0,408 a 0,416 en la 2, un 2 %. La causa no
  está identificada; está dentro de la dispersión que da `u(K)`.
- **Serie A1 de la cámara 1:** varianza un 7 % mayor que en la A2 y algunos píxeles aislados altos (hasta 435 DN),
  repartidos por toda la imagen. Causa sin identificar. Es lo que da a su ruido de lectura una incertidumbre mayor.

**Linealidad.** Desviación respecto a la recta:

| Nivel (DN) | ≤ 2370 | 2625 | 2875 | 3112 | 3375 | 3610 | 3874 | 4017 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Cámara 1 | ≤ 0,04 % | −0,5 % | −1,6 % | −3,2 % | −5,0 % | −6,9 % | −8,8 % | −9,7 % |
| Cámara 2 | ≤ 0,06 % | −0,5 % | −1,7 % | −3,3 % | −5,2 % | −6,9 % | −8,6 % | −9,5 % |

### 13.4 E-1 con el ruido medido

Los mismos 20 patrones y semillas de la §4.2, con la ganancia, la lectura y el negro medidos (sin la no linealidad):

| Cámara | σ̂_u + 2u (px) | σ̂_v + 2u (px) | POI válidos |
| --- | --- | --- | --- |
| Por defecto (§4.2) | 0,0051 | 0,0051 | 100 % |
| Cámara 1 | 0,0052 | 0,0051 | 100 % |
| Cámara 2 | 0,0051 | 0,0051 | 100 % |

**R-U1 se cumple** y las cifras sintéticas de la etapa siguen siendo representativas.

## 14. Speckle real y umbral de R-S5 (T-26, E-16)

Decisión: **D-066**. Misma ejecución que la §13.

### 14.1 Método

- Hoja A4 impresa (`validacion/hoja_speckle.py`), a 1 m, con tres zonas de motas de 0,23, 0,30 y 0,38 mm.
- La escala real es de ≈ 0,07 mm/px, medida a ojo en la imagen. Las motas nominales son de ≈ 3,2, 4,2 y 5,4 px.
- Pares de imágenes consecutivas sin repetir ninguna, tomadas a una por segundo. En cada zona (≈ 2450 × 1000 px):
  `correlate` por defecto (subset 25, paso 8, orden 1, cúbica) y las definiciones de la §12.
- σ espacial restando solo la media; `σ̂` y `u(σ̂)` con la regla de D-035.
- Los criterios se escribieron tras explorar 2–3 pares por serie. Los límites son los de la Etapa 0, D-035 y D-052.

| Serie | Diafragma | Exposición (ms) | Pares por cámara |
| --- | --- | --- | --- |
| B1 | f/8 | 111,11 (normal) | 12 |
| B2 | f/8 | 27,77 (÷ 4) | 5 |
| B3 | f/8 | 6,94 (÷ 16) | 5 |
| B4 | f/8 | 3,08 (÷ 36) | 5 |
| B5 | f/5,6 | 58,8 (normal) | 5 |

### 14.2 Ruido estático con exposición normal (R-U1)

Máximo de `σ̂ + 2u` entre `u` y `v`, en px:

| Serie | Cámara | Zona 1 | Zona 2 | Zona 3 |
| --- | --- | --- | --- | --- |
| B1 | 1 | 0,0053 | 0,0049 | 0,0054 |
| B1 | 2 | 0,0050 | 0,0045 | 0,0046 |
| B5 | 1 | 0,0055 | 0,0065 | **0,0089** |
| B5 | 2 | 0,0052 | 0,0046 | 0,0045 |

- **R-U1 se cumple** en imágenes reales estáticas: máximo 0,0089 px frente a 0,02, y también el objetivo de 0,01 px.
- 100 % de POI válidos y ningún píxel saturado en las zonas.
- El peor caso se debe sobre todo a un par (σ_u de 0,0104 px; 0,0066 sin el plano): un movimiento suave entre las dos
  imágenes, no ruido de la cámara.
- La imagen entera se desplaza hasta 0,06 px entre imágenes consecutivas. Es movimiento del montaje y se resta con la media.

### 14.3 `k` y umbral

| Serie | MIG/σ_ruido | σ̂ + 2u máx. (px) | `k` medio por zona |
| --- | --- | --- | --- |
| B1 | 15,2–18,4 | 0,0054 | 0,070–0,085 |
| B5 | 15,3–19,7 | 0,0089 | 0,075–0,114 |
| B2 | 7,6–9,2 | 0,0097 | 0,068–0,071 |
| B3 | 3,8–4,6 | 0,0190 | 0,070–0,072 |
| B4 | 2,6–3,1 | 0,0298 | 0,074–0,076 |

- **`k` real** (90 pares de B2 a B4): mediana 0,072 y banda P5–P95 de 0,068–0,076, dentro de la sintética (0,063–0,077).
- **Umbral:** `k_P95/0,02` = 3,8; con la regla de D-066 queda en **3,9**.
- **Comprobación:** 157 pares por encima, con σ_u ≤ 0,0171 px; 35 por debajo, con σ_u ≥ 0,0183 px.
- En B1 y B5, `k` sube porque queda un resto ajeno a la cámara: ≈ 0,003 px en la cámara 1 y ≈ 0,001 px en la 2.

### 14.4 Efecto de la no linealidad

Última imagen de B1 (blanco por encima del codo en las zonas 2 y 3) frente a la primera de B2 (toda en la zona lineal). Entre paréntesis, la σ_u
que daría solo el ruido de las dos:

| Cámara | Zona 1 (px) | Zona 2 (px) | Zona 3 (px) |
| --- | --- | --- | --- |
| 1 | 0,0068 (0,0069) | 0,0062 (0,0063) | 0,0071 (0,0066) |
| 2 | 0,0097 (0,0072) | 0,0078 (0,0064) | 0,0067 (0,0061) |

**No es concluyente:** hay un solo par por zona, separado unos dos minutos. El mayor aumento (cámara 2, zona 1) no puede
venir de la no linealidad, porque allí el blanco no llega al codo; apunta al montaje. En las zonas 2 y 3 no se separan.

### 14.5 Qué no se ha medido aquí

- Conformidad completa de la hoja: la zona 1 tiene una cobertura de negro del 62 % (R-S2: ≤ 60 %) y un contraste del
  46–48 % en B1 (R-S3: ≥ 50 %); la zona 3 pasa algo de 5 px (R-S1). La zona 2 cumple las tres.
- Una probeta pintada, sesgo con desplazamientos reales y medida estéreo (etapas 4 y 10).
- Efecto del ruido fijo del sensor: en un par estático no se ve, porque no se mueve respecto a la imagen.

## 15. Repetición de la línea base con la versión 0.3.0 (T-28)

Las campañas de la línea base de R-T3 eran de commits anteriores a cambios en `correlate` (D-057, D-060) y en la semilla
por características (D-062). Se han repetido completas al cerrar la etapa.

- **Código:** commit `3dc1e44` (0.3.0) sin cambios locales, 8 procesos, Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0.
  Salidas en `salida/t28/`. Mismas semillas que en las secciones 4 a 9.
- **Resultado:** los 533 valores guardados son **exactamente iguales** a los anteriores. En
  `validacion/linea_base_etapa2.json` solo cambian el commit y la fecha.
- C-4, C-5, C-7 y C-8 se siguen cumpliendo.

| Campaña | Valores comparados | Distintos | Tiempo (s) |
| --- | --- | --- | --- |
| E-1 y E-2 (`ruido_sesgo.py`) | 49 | 0 | 1323 |
| E-3 a E-5 (`deformacion.py`) | 47 | 0 | 372 |
| E-6 (`resolucion.py`) | 142 | 0 | 418 |
| E-7 (`challenge_1.py`) | 46 | 0 | 756 |
| E-8 (`challenge_2.py`) | 92 | 0 | 617 |
| T-24 (`comparacion_codigos.py`) | 157 | 0 | 207 |

- **Muestra 13:** la línea base guarda los válidos de la peor imagen de cada conjunto, y las últimas de esa serie siguen en
  0 %. Por eso no refleja la mejora de D-057. En esta repetición, las imágenes 1 y 2 dan 53,3 y 52,8 %, como en §7.6.
- **Los tiempos son orientativos:** el ordenador se usó a la vez para otras tareas.
- **No repetidas:** E-9 a E-14, que no están en la línea base, y E-15 y E-16, medidas ya con el código actual.
