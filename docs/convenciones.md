# Convenciones de richelieu_dic

**Versión documentada:** 0.1.0 · **Fecha:** 2026-11-22 · **Original:** `docs/convenciones.md` del repositorio; la copia va al Contexto del Proyecto (`claude/convenciones.md`).

Fuentes: código 0.1.0, `docs/formato_proyecto.md`, instrucciones del proyecto, Plan, Etapa 0 y convenciones de richelieu_calibration 2.3.0 (copia de solo lectura en el Contexto, `claude/richelieu_calibration_convenciones.md`). Cada convención indica su estado: **fijada** (por el proyecto o por el código 0.1.0), **heredada** de la calibración o **abierta**. Los detalles de interfaz están en `api.md`.

La geometría 3D hereda las convenciones de la calibración. Si allí cambian, aquí hay que revisarlas.

## 1. Unidades y tipos

| Magnitud | Unidad | Estado |
|---|---|---|
| Longitudes en el espacio | mm | Heredada |
| Coordenadas de imagen, desplazamientos de correlación, tamaños de subset | píxeles | Fijada |
| Ángulos | radianes en el núcleo; grados solo en la GUI | Heredada. **Excepción conocida:** el generador sintético usa grados (`rotation_deg`, `angle_deg`) |
| Deformación | Adimensional en el código (0,005 = 5000 µε); µε en requisitos e informes | Fijada |
| Intensidad | Niveles digitales `uint16` (12 bit: 0–4095). La irradiancia ideal es fracción del pozo lleno, 0–1 | Fijada |
| Distorsión, `E`, `F`, `R` | sin unidades | Heredada |

Tipos: arrays del núcleo en `float64`; imágenes en `uint16` sin pérdidas, nunca 8 bit (R-D1).

## 2. Marcos de referencia

### 2.1 Cámara (heredada)
Marco de OpenCV: X hacia la derecha de la imagen, Y hacia abajo, Z hacia delante, en mm, con origen en el centro óptico.

### 2.2 Imagen (fijada en el código 0.1.0; pendiente de verificar con la calibración)
- `x` es la columna e `y` es la fila. El **centro del píxel de la fila `r` y la columna `c` está en `(x = c, y = r)`**: el centro del píxel superior izquierdo es `(0, 0)` y la imagen ocupa `[−0,5; w − 0,5] × [−0,5; h − 0,5]`.
- La fijan `synthetic/deformation.py`, el dominio del speckle (`−0,5 − margen`), la integración subpíxel del render y `docs/formato_proyecto.md`. Los tests de render pasan con esta convención.
- richelieu_calibration 2.3.0 declara que esta convención **no está fijada ni comprobada** para las esquinas de `cornerSubPix`. Hay que comprobarla allí y, con el detector de círculos, en richelieu_dic: medio píxel de diferencia es un sesgo sistemático frente al requisito de ≤ 0,01 px.

### 2.3 Marco global: cámara 1 = izquierda (heredada)
Todo se expresa en el marco de la cámara 1, la izquierda vista desde el sistema hacia la escena. La cámara 2 queda descrita por:

```
X2 = R · X1 + T
```

`R` es `(3, 3)` y `T` es `(3, 1)` en mm. Con cámaras casi paralelas se espera `T_x < 0`; `T_x > 0` indica cámaras o ficheros cruzados. En la configuración de referencia la base es ≈ 440 mm (ángulo estéreo de 25°). richelieu_dic 0.1.0 no usa todavía este marco: solo trabaja en imagen.

### 2.4 Patrón de calibración de círculos (fijada por la especificación de compra)
- 21 × 17 círculos de Ø 3 mm, paso 12,00 mm, placa de ≈ 300 × 250 mm. Origen de las coordenadas certificadas en la esquina superior izquierda de la placa; el primer círculo está en (30, 29) mm.
- Marcas de Ø 6 mm: **O** en la columna 11, fila 9; **X** a 3 pasos a la derecha de O; **Y** a 2 pasos por encima de O.
- **Abierta:** en el plano del patrón Y apunta «hacia arriba» y en el marco de cámara hacia abajo. Hay que fijar la traducción al marco de pose (`X1 = Rb·Xb + t`) y comprobar que no introduce una reflexión. El marco del tablero de ajedrez de la calibración no sirve tal cual.

### 2.5 Marco de la probeta (abierta)
El plan prevé «alineación con la probeta» (etapa 5). No hay definición de ejes, origen ni eje de carga.

## 3. Modelo de cámara (heredada)

- Pinhole con distorsión Brown-Conrady de OpenCV, sin sesgo. Intrínsecos `(fx, fy, cx, cy, k1, k2, p1, p2, k3)`; en OpenCV, `d = (k1, k2, p1, p2, k3)` con forma `(1, 5)`.
- Las ecuaciones de proyección son las de la sección 3 de las convenciones de richelieu_calibration.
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
| Funciones de forma | Primer y segundo orden; orden de los parámetros | Abierta (etapa 2) |

Configuraciones de referencia (Etapa 0): estándar 25 px / paso 8 / ventana 7 × 7 → VSG 73 px (5,5 mm); fina 21 px / paso 4 / ventana 5 × 5 → VSG 37 px (2,8 mm).

## 7. Métricas y su significado

| Magnitud | Definición | Aviso |
|---|---|---|
| Ruido (desplazamiento, deformación) | Desviación típica 1σ sobre imágenes estáticas | No incluye el sesgo |
| Sesgo subpíxel | Error medio frente a la verdad de referencia en traslación subpíxel | Se mide con sintéticas y DIC Challenge 1.0 |
| RMS de reproyección | Heredada de la calibración | **No mide la exactitud** |
| Error de longitud | Diferencia relativa con una barra o distancia certificada (R-C2) | Con la calibración 2.3.0 no es verificable |

Valores exigidos (1σ): desplazamiento en el plano ≤ 0,02 px; fuera del plano ≤ 0,08 px; sesgo ≤ 0,01 px; deformación ≤ 200 µε con VSG ≈ 75 px; reproyección ≤ 0,05 px; error de longitud ≤ 0,01 %. Un requisito se da por cumplido cuando el valor medido, con su incertidumbre, está por debajo del exigido.

## 8. Reproducibilidad y código

- Sin `-ffast-math` ni `-march=native`; `/fp:precise` en MSVC y `-fno-fast-math` en los demás (en `CMakeLists.txt`). Mismo resultado bit a bit con los mismos datos y parámetros, en la misma máquina (R-D5). **No comprobado todavía con una doble ejecución.**
- Núcleo en C++17; aplicación en Python ≥ 3.10 (CI en 3.11, 3.12 y 3.13). Cada algoritmo se escribe primero en NumPy con sufijo `_ref` y la versión C++ se valida contra él.
- **Los tests están en `tests/`**, en la raíz del repositorio, y los tests C++ en `cpp/tests/`. Lo exigen `pyproject.toml` (`testpaths`), el README y la CI.
- La versión está en tres sitios (`CMakeLists.txt`, `pyproject.toml` y el respaldo de `__version__`) y debe coincidir.
- Estilo: `ruff` con longitud de línea 110.
- Cualquier cambio de API se anota en `docs/api.md` y las decisiones en `docs/decisiones.md` (aún por crear).

## 9. Puntos abiertos

1. Verificar con richelieu_calibration que `cornerSubPix` sigue la convención de la sección 2.2, y aplicarla al detector de círculos.
2. Traducción entre el marco del patrón de círculos y el marco de pose (sección 2.4).
3. Ejes y origen del marco de la probeta (sección 2.5).
4. Grados frente a radianes en el generador sintético (sección 1): pasar a radianes o aceptar la excepción por escrito.
5. Orden de los parámetros de las funciones de forma (etapa 2).
6. Esquema final de `.rdic.h5` (hoy 0.1) y formato de intercambio de la calibración.
7. Ubicación de los tests: el repositorio usa `tests/` en la raíz, no `src/tests/` (ver `CLAUDE.md`).
