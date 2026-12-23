# Convenciones de richelieu_dic

**Versión documentada:** 0.3.0 · **Fecha:** 2026-12-23 (cierre de la etapa 2) · **Original:** `docs/convenciones.md` del repositorio (no hay copia en el Contexto del Proyecto).

Fuentes: código (0.1.0 a 0.3.0), `docs/formato_proyecto.md`, instrucciones del proyecto, Plan, Etapa 0 y convenciones de richelieu_calibration 2.4.1 (copia de solo lectura de 2026-12-07 en el Contexto, `richelieu calibration convenciones.md`; si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración). Cada convención indica su estado: **fijada** (por el proyecto o por el código 0.1.0), **heredada** de la calibración o **abierta**. Los detalles de interfaz están en `api.md`.

La geometría 3D hereda las convenciones de la calibración. Si allí cambian, aquí hay que revisarlas.

## 1. Unidades y tipos

| Magnitud | Unidad | Estado |
|---|---|---|
| Longitudes en el espacio | mm | Heredada |
| Coordenadas de imagen, desplazamientos de correlación, tamaños de subset | píxeles | Fijada |
| Ángulos | radianes en el núcleo; grados solo en la GUI | Heredada. También en el generador sintético (`rotation`, `angle`) desde D-026 |
| Deformación | Adimensional en el código (0,005 = 5000 µε); µε en requisitos e informes | Fijada |
| Intensidad | Niveles digitales `uint16`. Adquisición en Mono16 (12 bit útiles) y ficheros TIFF de 16 bit sin pérdidas (D-063). Las sintéticas y el formato `.rdic.h5` usan 0–4095. La irradiancia ideal es fracción del pozo lleno, 0–1 | Fijada. En Mono16 los 12 bit van en los bits altos (0–65 520, en saltos de 16); al leer se pasa a `<u2` y se desplazan 4 bits (`io.load_camera_tiff`, D-064). La cámara satura en 4094, no en 4095; su nivel de negro es 240 (ajuste de IC Capture) y deja de ser lineal por encima de ≈ 2700 DN (D-065) |
| Distorsión, `E`, `F`, `R` | sin unidades | Heredada |

Tipos: arrays del núcleo en `float64`; imágenes en `uint16` sin pérdidas, nunca 8 bit (R-D1). Las de la cámara, en TIFF Mono16, una por fichero (D-063); esos TIFF usan LZW, sin pérdidas, y son big-endian (D-064).

## 2. Marcos de referencia

### 2.1 Cámara (heredada)
Marco de OpenCV: X hacia la derecha de la imagen, Y hacia abajo, Z hacia delante, en mm, con origen en el centro óptico.

### 2.2 Imagen (fijada en el código 0.1.0; verificada con `cornerSubPix`)
- `x` es la columna e `y` es la fila. El **centro del píxel de la fila `r` y la columna `c` está en `(x = c, y = r)`**: el centro del píxel superior izquierdo es `(0, 0)` y la imagen ocupa `[−0,5; w − 0,5] × [−0,5; h − 0,5]`.
- La fijan `synthetic/deformation.py`, el dominio del speckle (`−0,5 − margen`), la integración subpíxel del render y `docs/formato_proyecto.md`. Los tests de render pasan con esta convención.
- **`cornerSubPix` sigue esta convención** (T-06, `src/tests/test_pattern.py`): sesgo medio + 2u ≤ 0,0033 px por eje con el origen en `(0, 0)`, y de 0,5 px si fuera `(0,5; 0,5)`. Mismas cifras con OpenCV 5.1.0 y con la 5.0.0 de la calibración. richelieu_calibration la tiene todavía sin fijar (P4 y D17 de su registro): se cierra allí. Falta comprobar el detector de círculos (T-13).

### 2.3 Marco global: cámara 1 = izquierda (heredada)
Todo se expresa en el marco de la cámara 1, la izquierda vista desde el sistema hacia la escena. La cámara 2 queda descrita por:

```
X2 = R · X1 + T
```

`R` es `(3, 3)` y `T` es `(3, 1)` en mm. Con cámaras casi paralelas se espera `T_x < 0`; `T_x > 0` indica cámaras o ficheros cruzados. En la configuración de referencia la base es ≈ 440 mm (ángulo estéreo de 25°). richelieu_dic 0.1.0 no usa todavía este marco: solo trabaja en imagen.

### 2.4 Patrón de calibración de círculos (fijada por D-069; en `stereo.CirclePattern`, T-06)
- 21 × 17 círculos de Ø 3 mm, paso 12,00 mm, placa de ≈ 300 × 250 mm. En el plano y en el SVG las coordenadas tienen el origen en la esquina superior izquierda de la placa, y el primer círculo está en (30, 29) mm.
- Marcas de Ø 6 mm: **O** en la columna 11, fila 9; **X** a 3 pasos a la derecha de O; **Y** a 2 pasos por encima de O. **Solo orientan**: no entran en el ajuste.
- **Marco del patrón:** origen en el centro del primer círculo (arriba a la izquierda); X hacia la derecha, de O a la marca X; **Y hacia abajo**, contrario al sentido de O a la marca Y; Z hacia dentro de la placa. Es dextrógiro y sigue el criterio del marco del tablero de la calibración, así que la pose es `X1 = Rb·Xb + t` con `det Rb = +1`, sin reflexión.
- **Numeración reflejada:** también da `det Rb = +1` y RMS nulo, porque equivale a ver la placa por detrás. Se detecta con `stereo.check_visible_side` (D-075). El giro de 180° solo lo resuelven las marcas.
- **Numeración:** índice = fila · 21 + columna, con fila y columna desde 0. Coordenadas nominales `(12·columna, 12·fila, 0)` mm; las del plano pasan a este marco restando (30, 29) mm.
- En (columna, fila) desde 0, las marcas son O = (10, 8), X = (13, 8) e Y = (10, 6), con índices 178, 181 y 136.
- La placa real está impresa a tamaño real, verificada con calibre y pegada sobre CFRP, **no certificada**: su geometría se estima en el ajuste y la escala no sale de ella (D-068).

### 2.5 Marco de la probeta (abierta)
El plan prevé «alineación con la probeta» (etapa 5). No hay definición de ejes, origen ni eje de carga.

## 3. Modelo de cámara (heredada)

- Pinhole con distorsión Brown-Conrady de OpenCV, sin sesgo. Intrínsecos `(fx, fy, cx, cy, k1, k2, p1, p2, k3)`; en OpenCV, `d = (k1, k2, p1, p2, k3)` con forma `(1, 5)`.
- Proyección (implementada en `richelieu_dic.stereo`, T-04; igual a `cv2.projectPoints`). Con `x = X/Z`, `y = Y/Z` y `r² = x² + y²` en ejes de cámara:

  ```
  L  = 1 + k1·r² + k2·r⁴ + k3·r⁶
  x' = x·L + 2·p1·x·y + p2·(r² + 2·x²)        u = fx·x' + cx
  y' = y·L + p1·(r² + 2·y²) + 2·p2·x·y        v = fy·y' + cy
  ```

- El modelo solo es invertible hasta el radio en que `r·L(r)` deja de crecer. Más allá, el punto es `NaN` (D-074).
- **Parámetros del par:** 24, en el orden de `camera_param_names` (D-071): los 9 intrínsecos de cada cámara, el vector de Rodrigues de `R` (rad) y `T` (mm).
- **Residuo epipolar:** el de Sampson, con signo y en px sin distorsión (D-074). Con ruido σ por coordenada, su desviación típica es σ.
- El modelo `synthetic.Camera` es **del sensor** (integración en el píxel, desenfoque, ruido), no de la óptica: no incluye distorsión ni proyección.

## 4. Cinemática y deformaciones (fijada en el código 0.1.0)

- Descripción lagrangiana: `u(X)` es el desplazamiento del punto que en la imagen de referencia está en `X`; la posición deformada es `x = X + u(X)`.
- Gradiente de desplazamiento `H = ∂u/∂X`, forma `(..., 2, 2)`: `H[0,0] = ∂ux/∂X`, `H[0,1] = ∂ux/∂Y`, `H[1,0] = ∂uy/∂X`, `H[1,1] = ∂uy/∂Y`. Gradiente de deformación `F = I + H`.
- Tensores 2D en el plano de la imagen (`strain_tensors`): Green-Lagrange `E = (FᵀF − I)/2`, Hencky `ln U = ln(FᵀF)/2` e ingenieril `ε = (H + Hᵀ)/2`. **Tracción positiva:** `exx > 0` alarga. La deformación ingenieril no es objetiva: no se anula con una rotación rígida (hay un test que lo comprueba).
- `Affine.from_strain`: `F = R U` con `U = I + ε` y `ε` simétrica (`exy = γ/2`). `R` es la matriz de rotación estándar con `x` hacia la derecha e `y` hacia abajo, así que un ángulo positivo gira de `+x` hacia `+y` (en pantalla, en sentido horario).
- `Superposition` suma desplazamientos evaluados todos en `X`; no compone transformaciones.
- Las deformaciones sobre la superficie 3D (plano tangente, tensores en ejes de la probeta) son de la etapa 5 y no están definidas.

## 5. Speckle y cámara sintética (fijada en el código 0.1.0)

- Modelo: `S(X) = Σ A_k exp(−|X − c_k|² / 2 s_k²)` e `I = I_white − (I_white − I_black)(1 − exp(−S))`. Motas oscuras sobre fondo claro; `I_white = 0,85` e `I_black = 0,10` (fracciones del pozo lleno).
- El diámetro de mota es la anchura a media altura de cada gaussiana (`s = d / 2,355`). Requisito R-S1: 3–5 px; por defecto, 4 px.
- Cobertura: `coverage` es la densidad nominal de motas; la fracción oscura real se mide con `dark_fraction` (umbral en el punto medio entre blanco y negro). R-S2: 40–60 %.
- Cadena del render: inversión exacta de la deformación, speckle analítico evaluado sin interpolar, desenfoque gaussiano (`psf_sigma = 0,5` px), integración en el píxel (5 × 5 subpíxeles), ruido de disparo y de lectura (`full_well = 10 000 e⁻`, `read_noise = 2,5 e⁻`, orientativos), cuantización a 12 bit con saturación.
- Reproducibilidad: semillas explícitas; cada imagen de una serie deriva la suya de `seed` con `SeedSequence.spawn`.

## 6. Términos de la correlación

| Término | Definición | Estado |
|---|---|---|
| Subset | Ventana cuadrada de correlación, `L_subset` px | Fijada |
| Paso | Separación entre centros de subset, `s` px | Fijada |
| Ventana de deformación | `n_w × n_w` puntos para ajustar el gradiente | Fijada |
| VSG | `VSG = (n_w − 1)·s + L_subset`, en px y en mm. **Se informa siempre** (R-E6) | Fijada |
| ZNCC | Correlación cruzada normalizada de media cero, en [−1, 1] | Fijada (código 0.1.0) |
| ZNSSD | `2 (1 − ZNCC)`, en [0, 4]; 0 = coincidencia perfecta. Invariante a cambios afines de intensidad | Fijada (código 0.1.0) |
| Funciones de forma | Primer orden (6 parámetros) y segundo orden (12). `p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`; `d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy` (igual `d_y` con `v`); `Δ = X − X_c` en la referencia desde el centro del subset; `p[2:6]` es `H` en orden de filas; px, px/px y px/px² | Fijada (D-032; sin código hasta T-07) |
| Estado de un punto | `0` convergido · `1` sin converger · `2` Hessiana singular · `3` fuera de la imagen · `4` subset constante · `5` ZNCC bajo el umbral · `6` no alcanzado o fuera de la ROI · `7` divergencia; con estado ≠ 0, `p = NaN` | Fijada (D-038; sin código) |
| Rejilla | Puntos en `(x₀ + i·s, y₀ + j·s)`; por defecto `(x₀, y₀)` múltiplos del paso desde el píxel (0, 0) | Fijada (D-038; sin código) |
| MIG | Gradiente medio de intensidad (Pan, Lu y Xie, 2010, ec. 5): media de `√(f_x² + f_y²)` con diferencias centrales `f_x = (f[i, j+1] − f[i, j−1])/2`, sobre los píxeles interiores (con ROI, los que están dentro con sus cuatro vecinos); DN/px de la imagen. Con 8 bit se informa también ×4095/255. Umbral provisional de R-S5: `MIG/σ_ruido ≥ 3,9` (σ_u ≤ 0,02 px con subset 25) | Fijada (D-052; umbral provisional hasta T-26) |

Configuraciones de referencia (Etapa 0): estándar 25 px / paso 8 / ventana 7 × 7 → VSG 73 px (5,5 mm); fina 21 px / paso 4 / ventana 5 × 5 → VSG 37 px (2,8 mm).

## 7. Métricas y su significado

| Magnitud | Definición | Aviso |
|---|---|---|
| Ruido (desplazamiento, deformación) | Desviación típica 1σ sobre imágenes estáticas | No incluye el sesgo |
| Sesgo subpíxel | Error medio frente a la verdad de referencia en traslación subpíxel | Se mide con sintéticas y DIC Challenge 1.0 |
| RMS de reproyección | Heredada de la calibración | **No mide la exactitud** |
| Error de longitud | Diferencia relativa con una barra o distancia certificada (R-C2) | La escala de la calibración depende del paso tecleado (ambigüedad de ≈ 53–150 ppm en f12 con un tablero anisótropo) y las referencias disponibles no tienen incertidumbre certificada: de momento mide acuerdo, no conformidad (D-020) |

Valores exigidos (1σ): desplazamiento en el plano ≤ 0,02 px; fuera del plano ≤ 0,08 px; sesgo ≤ 0,01 px; deformación ≤ 200 µε con VSG ≈ 75 px; reproyección ≤ 0,05 px; error de longitud ≤ 0,01 %. Un requisito se da por cumplido cuando el valor medido, con su incertidumbre, está por debajo del exigido.

## 8. Reproducibilidad y código

- Sin `-ffast-math` ni `-march=native`; `/fp:precise` en MSVC y `-fno-fast-math -ffp-contract=off` en los demás (en `CMakeLists.txt`; D-040: sin contracción en FMA). Mismo resultado bit a bit con los mismos datos y parámetros, en la misma máquina (R-D5). Comprobado con una doble ejecución en procesos distintos (generador, `.rdic.h5` y núcleo; `test_reproducibility.py`, T-09); falta un ensayo completo con correlación.
- Núcleo en C++17; aplicación en Python ≥ 3.10 (CI en 3.10, 3.11, 3.12 y 3.13; D-025). Cada algoritmo se escribe primero en NumPy con sufijo `_ref` y la versión C++ se valida contra él.
- **Los tests Python están en `src/tests/`** y los tests C++ en `cpp/tests/` (D-019). Lo fijan `pyproject.toml` (`testpaths`), el README y la CI. `src/tests/` no se empaqueta: `wheel.packages` solo incluye `src/richelieu_dic`.
- La versión está en tres sitios (`CMakeLists.txt`, `pyproject.toml` y el respaldo de `__version__`) y debe coincidir.
- Estilo: `ruff` con longitud de línea 110.
- Cualquier cambio de API se anota en `docs/api.md` y las decisiones en `docs/decisiones.md`.

## 9. Puntos abiertos

1. ~~Verificar que `cornerSubPix` sigue la convención de la sección 2.2~~: comprobado (T-06). Falta el detector de círculos (T-13).
2. ~~Traducción entre el marco del patrón de círculos y el marco de pose~~: resuelto (D-069 y D-075, sección 2.4), en código desde la T-06.
3. Ejes y origen del marco de la probeta (sección 2.5).
4. ~~Grados frente a radianes en el generador sintético~~: resuelto, radianes (D-026).
5. ~~Orden de los parámetros de las funciones de forma~~: resuelto (D-032, §6).
6. Esquema final de `.rdic.h5` (hoy 0.3, con la calibración, D-076). La covarianza se lee desde la T-05 (D-071); richelieu_calibration no la exporta todavía.
7. Escala absoluta frente a R-C2: método decidido (D-068); falta conocer la incertidumbre de la máquina y verificar la escala (P-11).
8. ~~Alineación de los 12 bit dentro de Mono16 y compresión de los TIFF de la cámara~~: resuelto (D-064), con el nivel de saturación, 4094 (P-14).
9. No linealidad de las cámaras por encima de ≈ 2700 DN: si conviene limitar la exposición (D-065; etapa 8).
