# Plan de la etapa 2 — Núcleo de correlación 2D

**Fecha:** 2026-12-09 (revisado el mismo día) · **Etapa:** 2 · **Estado:** **completada** (2026-12-23, versión 0.3.0; T-01 a T-04 hechas el 2026-12-09; T-05 a T-12, el 2026-12-10; T-13 a T-22 y T-29, el 2026-12-11; T-23 a T-25, el 2026-12-12; T-27 y T-30, el 2026-12-13; T-26 y T-28, el 2026-12-23) · **Código de partida:** 0.2.0 (commit `8136ea8`, árbol de trabajo limpio)

Documento de trabajo para ejecutar y cerrar la etapa 2 con Claude Code. Concreta la fila de la etapa 2 del
`Plan de desarrollo — Aplicación DIC 3D.md` (duración estimada: 8–10 semanas). Su criterio de salida, «DIC Challenge
2D a nivel de códigos publicados», se concreta aquí en las condiciones medibles C-1 a C-10 (§4).

- Requisitos: `Etapa 0 — Requisitos metrológicos DIC 3D.md`. Esta etapa es la primera verificación de R-U1 y R-U3
  y la primera medida de R-E1, R-E2 y R-E6 (tabla de verificación de la Etapa 0). También fija el umbral de R-S5.
- Decisiones: `decisiones.md`. Las de esta etapa son D-030 a D-062 y D-064 a D-066 (la siguiente libre es **D-067**); P-4 y P-7
  resueltos por D-032 y D-034; P-9, por D-065.
- Validación: `validacion_etapa2.md` (datos del DIC Challenge en §1; cifras de las campañas en §2 a §11).
- API: `api.md` (§1 qué es API, §2 núcleo, §3 generador, §4.2 `Project`, §8 registro de cambios).
- Formato: `formato_proyecto.md` (0.1; esta etapa lo lleva a 0.2).
- Convenciones: `convenciones.md` (§2.2 centro del píxel, §4 cinemática, §6 términos de la correlación).
- Guía de buenas prácticas de iDICs, 2.ª edición (`GPG_Ed2_251104.pdf`, en el Contexto del Proyecto): definiciones
  de ruido, sesgo, VSG y funciones de forma.

## 1. Cómo usar este documento

- Cada tarea tiene un identificador `T-NN`, las condiciones de salida que cubre (`C-N`), sus dependencias, los
  ficheros que toca, el criterio de aceptación y cómo se verifica. El criterio de aceptación está escrito **antes**
  del cambio (regla de `CLAUDE.md`). Si al ejecutar la tarea se ve que hay que afinarlo, se afina antes de cambiar
  código y se anota en §10.
- Las cifras marcadas **(provisional)** son propuestas razonadas, no requisitos de la Etapa 0. Se pueden endurecer
  con la primera medida; **no se relajan sin una entrada D-NNN**.
- Una tarea = una sesión de Claude Code en modo Plan = uno o varios commits pequeños que citan el `T-NN`.
- Hay dos clases de verificación:
  - **Tests** (`src/tests/`, `cpp/tests/`): rápidos, deterministas, con semilla fija; se ejecutan en la CI.
  - **Campañas de validación** (`validacion/`, carpeta nueva en la raíz): scripts largos que generan cifras y
    figuras en `salida/` (fuera de git). El resumen, con semillas y commit, va a `docs/validacion_etapa2.md` (nuevo)
    y las cifras que cierran una condición, a §10.
- Al terminar una tarea: marcar su casilla, añadir una fila en §10 y decir qué se ha probado (con la salida de los
  comandos) y qué no.
- **[usuario]**: necesita una acción o una decisión del usuario. **[Windows]**: se ejecuta en el PC de
  desarrollo con Visual Studio 2026 (D-021; Intel Core i7-11800H). El equipo de producción (Intel Core i9 y
  NVIDIA RTX 3080, D-011) es otro: los tiempos de esta etapa son de desarrollo y orientativos.
- Si una tarea choca con un requisito o con una decisión vigente, se para y se avisa antes de seguir.

## 2. Estado de partida (09-12-2026)

| Elemento | Estado | Evidencia |
| --- | --- | --- |
| ZNSSD y ZNCC en NumPy (`_ref`) y C++ | Hecho; coinciden con `rel = 1e-12` | D-002, D-023; `api.md` §2 |
| Generador sintético: `Translation`, `Affine` (`from_strain`, `rotation`), `Sinusoidal`, `Superposition`, `generate_series`, `ground_truth`, `strain_tensors` | Hecho; ángulos en radianes | D-014, D-026; `api.md` §3 |
| `SpecklePattern.from_dict` | **Hecho en la T-13** (D-048); antes no existía (P-7). `to_dict` ya devuelve `centers`, `sigmas` y `amplitudes` completos, como listas | `api.md` §3.2; `speckle.py` |
| Exactitud del propio generador | **Sin medir.** La integración en el píxel es una cuadratura de punto medio de 5 × 5 y el desenfoque, un filtro gaussiano discreto sobre la malla subpíxel (`render.py`). Su error depende de la posición subpíxel y no se ha comparado con una malla más fina | `render.py` |
| Velocidad del generador | Sin medir; bucle Python sobre las motas por bloques de filas. Dimensiona las campañas del Anexo B | `render.py` |
| `Project` `.rdic.h5` 0.1 | Imágenes, señales y verdad de referencia; `new_result` solo crea un grupo con atributos, **sin datasets de resultados** | `api.md` §4.2 |
| Interpolación, funciones de forma, IC-GN, estimación inicial, propagación | **No existen** | — |
| Núcleo C++ | `rdic_core` solo con `core.cpp`; sin Eigen ni OpenMP; sumas de Kahan | `CMakeLists.txt` |
| Dependencias Python | NumPy, SciPy, h5py, tifffile. **OpenCV no está** en `pyproject.toml` | `pyproject.toml` |
| Tests | 82 pytest (0 omitidos con `RDIC_REQUIRE_CORE=1`) y 1 ctest | Plan, registro de 08-12-2026 |
| CI | Verde en Ubuntu y Windows, Python 3.10–3.13, `ruff==0.17.6` | D-025, run #8 |
| DIC Challenge 1.0 y 2.0 | El usuario los tiene, pero `datasets/` está **vacío** en el repositorio (excluido de git) | `ls datasets` |
| Ruido real de las DMK 38UX541 | Sin medir; el generador usa 10 000 e⁻ y 2,5 e⁻ orientativos (P-9) | D-014 |
| Documentación | Restos desfasados de la etapa 1 (ver T-01) | `api.md` §0, §6, §7; `convenciones.md` §8 |

## 3. Avisos antes de empezar

Puntos en los que el plan choca con un requisito o en los que el Plan de desarrollo no basta para decidir.

| # | Aviso | Cómo se trata |
| --- | --- | --- |
| A-1 | «A nivel de códigos publicados» no es medible tal cual | D-030 lo concreta. El 2.0 trae los resultados de cada código en `Results/`, así que sus cifras se recalculan con el mismo método; las del 1.0 están en tablas que en el PDF son imágenes (`validacion_etapa2.md` §1.8) |
| A-2 | **Todas** las imágenes del Challenge 1.0 y 2.0 son de 8 bit (confirmado en T-02), y R-D1 dice «nunca 8 bit» | D-031: R-D1 se aplica a los datos propios. Los ajenos se procesan en memoria sin reescalar (`float64`); si se archivan en `.rdic.h5`, como `uint16` exacto (valores 0–255) con `bit_depth = 8` en la cámara |
| A-3 | La Etapa 0 (R-S5) dice que el umbral de MIG se fija en la etapa 2 **con imágenes reales**. No hay imágenes reales de las DMK | T-17 fija un umbral provisional con sintéticas y Challenge; si el usuario aporta imágenes reales (T-26, DE-8), queda fijado aquí; si no, R-S5 se cierra en la etapa 8 |
| A-4 | R-U1 y R-U3 se verifican con sintéticas cuyo ruido de cámara es orientativo (P-9). Cumplirlos aquí no demuestra el sistema real | Se mide la sensibilidad con ruido ×0,5, ×1 y ×2 (E-1). La verificación con imágenes reales es la de las etapas 4 y 10 (o T-26) |
| A-5 | La propagación guiada por fiabilidad es secuencial; R-T1 (≤ 60 s por estado, ≈ 160 000 puntos) necesitará paralelizar en la etapa 7 | Diseño sin estado compartido entre POI (T-09) y varias semillas (T-12), para que la etapa 7 paralelice sin cambiar resultados (R-T3, R-D5). T-27 mide tiempos de referencia |
| A-6 | La suma de esfuerzos por bloque (§7) da ≈ 10–13 semanas, más que las 8–10 del Plan | Las tareas elásticas son T-23, T-24 y las opcionales T-26 y T-27 |
| A-7 | R-E1 exige, en la práctica, el **objetivo** de R-U1 y no su límite. Con σ_u = 0,01 px, la Etapa 0 estima ≈ 90 µε con puntos independientes y ≈ 180 µε con subsets solapados; el ruido de deformación escala con σ_u, así que con σ_u = 0,02 px (el límite de R-U1) saldrían ≈ 360 µε, por encima de 200 | C-4 y C-5 se comprueban por separado; si C-4 se cumple con σ_u > 0,011 px, se avisa de que C-5 está en riesgo antes de hacer E-3 |
| A-8 | Las sintéticas propias son el patrón de C-4 y C-5, pero el error del propio generador no está medido (§2). Un error del generador de ≈ 0,001 px que dependa de la posición subpíxel se confundiría con sesgo del DIC | T-29 mide el error del generador antes de E-1 y E-2. Exigencia: ≤ 0,001 px (una décima parte de R-U3) en desplazamiento y ≤ 10 µε en gradiente. **Resuelto (T-29):** ≤ 1,5e-6 px y ≤ 0,14 µε con `supersample` 5 (`validacion_etapa2.md` §4.1) |
| A-9 | Los atributos HDF5 tienen un límite práctico de 64 KB. El patrón de speckle de una imagen de 4504 × 4504 px tiene del orden de 10⁶ motas, que no caben en un atributo JSON | El patrón va en datasets (DE-5, T-14), no en el atributo `generator` |

## 4. Criterio de salida

La etapa 2 se cierra cuando se cumplen **todas** estas condiciones, con la evidencia registrada en §10. Las reglas
estadísticas («valor con su incertidumbre») están en DE-6.

| ID | Condición | Cómo se verifica | Tareas |
| --- | --- | --- | --- |
| C-1 | **Interpolación.** B-spline cúbica y quíntica con prefiltrado, en NumPy (`_ref`) y C++. C++ = referencia con `rel ≤ 1e-12` (coeficientes, valor y gradiente); referencia = SciPy (`mode="mirror"`) dentro de la tolerancia de T-04; reproduce las muestras en posiciones enteras | `pytest` (`test_interpolation.py`), `ctest` (`test_bspline`). **Cumplida (T-04 y T-05, 10-12-2026)** | T-04, T-05 |
| C-2 | **IC-GN.** ZNSSD con funciones de forma de primer (6 parámetros) y segundo orden (12). C++ = referencia en los dos modos de T-09; la referencia coincide con un oráculo FA-GN y recupera deformaciones exactas sobre una imagen analítica (T-08); casos degenerados con `status`, no con valores falsos | `pytest` (`test_shape.py`, `test_icgn.py`), `ctest` (`test_icgn`). **Cumplida (T-07 a T-10, 10-12-2026)**; D-043 a D-045 | T-07 a T-10 |
| C-3 | **Estimación inicial y propagación.** Sin intervención del usuario: traslaciones rígidas de hasta ¼ del campo y rotaciones de hasta ±10°, solas y combinadas, con 100 % de semillas correctas y ≥ 99,9 % de POI válidos en 50 realizaciones sintéticas (primera comprobación de R-U4 y R-U5, que se cierran en las etapas 4 y 6). ROI con máscara y varias semillas | E-13 (T-11, T-12) y tests. **Cumplida (T-12, 10-12-2026):** 64/64 semillas y 99,9994 % de POI observables válidos | T-11, T-12 |
| C-4 | **R-U1 y R-U3 en sintéticas.** Configuración de referencia (subset 25 px, paso 8 px, interpolante por defecto, speckle de 4 px y ≈ 50 % oscuro, cámara por defecto): ruido estático σ_u, σ_v ≤ 0,02 px y sesgo subpíxel ≤ 0,01 px en todo el barrido 0–1 px, ambos con su incertidumbre (DE-6). Se informa además frente al objetivo (0,01 y 0,005 px). Requisito previo: error del generador ≤ 0,001 px (T-29, A-8) | E-1, E-2 en `docs/validacion_etapa2.md` §4.2 y §4.3. **Cumplida (T-19, 11-12-2026):** 0,0051 px y 0,00069 px | T-29, T-19 |
| C-5 | **R-E1, R-E2 y R-E6, primera medida.** Ruido de deformación por ajuste de plano: ≤ 200 µε con VSG 73 px (25/8/7 × 7) y ≤ 500 µε con VSG 37 px (21/4/5 × 5). Sesgo del gradiente ≤ 100 µε con deformación homogénea de hasta 5 % y rotación de hasta 10° (provisional, DE-6). El VSG figura en todo resultado. El ruido se mide en εxx, εyy y el cizallamiento tensorial εxy (D-054) | E-3, E-4, E-5 en `docs/validacion_etapa2.md` §5. **Cumplida (T-20, 11-12-2026):** 102 y 414 µε; sesgo ≤ 4,7 µε | T-16, T-20 |
| C-6 | **R-S5.** Función MIG implementada y probada; umbral fijado con su justificación (provisional si no hay imágenes reales; ver A-3) | E-9, E-16; D-052 y D-066 | T-17, T-26. **Cumplida** |
| C-7 | **DIC Challenge 1.0.** Todos los conjuntos con verdad de referencia procesados sin intervención manual. En la lista cerrada de T-02 (Sample3, Sample6 y Sample16; D-031), R-U1 y R-U3 se cumplen. En las muestras 14 y 15, comparación con los códigos publicados según DE-1 | E-7, T-24. **Parte de T-22 cumplida (11-12-2026):** R-U1 ≤ 0,0052 px y R-U3 ≤ 0,0087 px en las muestras 3, 6 y 16 (D-056). **Cumplida (T-24, 12-12-2026)** con subset 31 en las muestras 14 y 15, dentro del intervalo de los 11 códigos; con el subset 25 por defecto, el ruido de la 14 queda fuera (0,0162 frente a 0,015 px; D-059) | T-22, T-24 |
| C-8 | **Resolución espacial y DIC Challenge 2.0.** Con sinusoides sintéticas, la atenuación medida coincide con la proyección teórica sobre la función de forma (±0,03 en la razón de amplitudes, provisional). Resolución espacial y MEI del Challenge 2.0 calculados con las definiciones del artículo y comparados según DE-1 | E-6, E-8, T-24. **Primera parte cumplida (T-21, 11-12-2026):** \|Δ\| + 2u ≤ 0,017 (D-055). **Parte de T-23 cumplida (11-12-2026):** ℓ₁₀% del Challenge 2.0 a ≤ 2,3 % de la teoría en los 6 conjuntos y las 2 configuraciones; MEI calculados (D-058). **Cumplida (T-24, 12-12-2026):** MEI, σ y ℓ₁₀% dentro del intervalo de los locales afines (D-059) | T-21, T-23, T-24 |
| C-9 | **Trazabilidad y reproducibilidad (R-D4, R-D5).** Formato 0.2 con resultados 2D; cada resultado guarda parámetros completos (sin valores implícitos), identificación de las imágenes (SHA-256) y procedencia. Una correlación completa ejecutada dos veces en procesos distintos da arrays idénticos bit a bit, y el resultado de cada POI no depende del orden ni de la composición del lote | `test_reproducibility.py`, `test_io.py`, `test_io_dic2d.py`. **Cumplida (T-25, 12-12-2026)**; D-060 | T-09, T-14, T-25 |
| C-10 | **Calidad y documentación.** CI en verde (Ubuntu y Windows, Python 3.10–3.13, `RDIC_REQUIRE_CORE=1`, 0 omitidos salvo los tests marcados `data`), `ruff` sin avisos en `src`, `examples` y `validacion`, 0 avisos con `/W4` y `-Wall -Wextra -Wpedantic`. Línea base de métricas guardada para R-T3 (T-19). `api.md`, `convenciones.md`, `formato_proyecto.md`, `decisiones.md`, Plan, README, `CLAUDE.md`, `docs/validacion_etapa2.md` y este documento al día; versión según DE-7 | Revisión del diff de cierre. **Cumplida (T-28, 23-12-2026)** | T-01, T-18, T-28 |

Las condiciones C-4, C-5 y C-8 son las que pueden **no cumplirse** aunque el código sea correcto, porque miden el
método. Si fallan, no se cambian los requisitos ni la configuración de referencia para pasar: se avisa, se analiza
la causa con E-11 y E-10 y se proponen remedios fuera de alcance (§8: ponderación gaussiana, prefiltrado) con una
entrada D-NNN.

**Correspondencia con las tareas del Plan de desarrollo.** Cada casilla de la etapa 2 del Plan se marca cuando se
cumple lo indicado:

| Casilla del Plan | Se marca cuando | Tareas |
| --- | --- | --- |
| Criterio ZNSSD | El IC-GN minimiza ZNSSD y el valor que devuelve coincide con `core.znssd_ref` sobre los subsets (T-08, aceptación 7). La función aislada ya existe desde la 0.1.0. **Marcada el 2026-12-10** (T-08) | T-08, T-09 |
| IC-GN con funciones de forma de primer y segundo orden | C-2 | T-07 a T-10 |
| Interpolación B-spline bicúbica y quíntica con prefiltrado | C-1 | T-04 a T-06 |
| Estimación inicial por FFT o características | T-11 (las dos, con elección automática). **Marcada el 2026-12-10** (T-11) | T-11 |
| Propagación guiada por fiabilidad | C-3 (E-13: 64/64 semillas y 99,9994 % de POI válidos). **Marcada el 2026-12-10** (T-12) | T-12 |
| Curvas de sesgo y desviación típica frente a desplazamiento subpíxel | C-4 (E-2 con curvas registradas) | T-29, T-19 |
| Validación con DIC Challenge 1.0 y resolución espacial con 2.0 | C-7 y C-8 | T-21 a T-24 |

## 5. Decisiones previas del usuario

Todas decididas el 2026-12-09: el usuario acepta las ocho recomendaciones (D-030 a D-037). El diseño de T-03 es
D-038.

| ID | Cuestión | Recomendación | Bloquea |
| --- | --- | --- | --- |
| DE-1 | Qué significa «a nivel de códigos publicados» (A-1) (**decidida: D-030**, se acepta la recomendación) | En las muestras 14 y 15 del Challenge 1.0 y en el 2.0: ruido y sesgo (y MEI en el 2.0) **dentro del intervalo** de los códigos locales (por subsets) publicados; **objetivo**, no peor que su mediana. Si los artículos no permiten extraer cifras (ni de tablas ni digitalizando figuras con incertidumbre aceptable), se sustituye por OpenCorr y DICe ejecutados sobre las mismas imágenes y con los mismos parámetros: ruido y sesgo ≤ 1,5 veces los suyos (provisional) | T-22 a T-24 |
| DE-2 | Datos del DIC Challenge [usuario] (**decidida: D-031**, se acepta la recomendación) | Copiarlos en `datasets/dic_challenge_1/` y `datasets/dic_challenge_2/` (fuera de git), con la estructura de la descarga original. Regla de 8 bit de A-2 | T-02, T-22, T-23 |
| DE-3 | P-4: funciones de forma y orden de los parámetros (**decidida: D-032**, se acepta la recomendación) | Orden de la Guía de iDICs (ec. 5.3): `p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`, con `ux = ∂u/∂X`, etc. El primer orden es el prefijo de 6 elementos. Desarrollo de Taylor con ½ en los cuadrados (`½ uxx Δx² + ½ uyy Δy² + uxy Δx Δy`), de modo que los parámetros son derivadas verdaderas; `Δ` se mide en la referencia desde el centro del subset. `p[2:6]` es `H` en orden de filas (`convenciones.md` §4). Unidades: px, px/px, px/px² | T-03, T-07 |
| DE-4 | Dependencias nuevas (**decidida: D-033**, se acepta la recomendación) | Sin Eigen ni OpenMP en esta etapa: sistemas de 6 × 6 y 12 × 12 con Cholesky propio; el paralelismo es de la etapa 7. FFT de la estimación inicial en Python con `scipy.fft` (solo semillas; sin versión C++). OpenCV, como `opencv-python-headless` (la variante con GUI trae su propio Qt, que puede chocar con PySide6), solo para la estimación inicial por características. Tests C++ sin framework externo (ni GoogleTest ni Catch2): la macro `CHECK` de `test_core.cpp` pasa a una cabecera común `cpp/tests/check.hpp`; los valores de referencia de los tests C++ son constantes calculadas con la referencia NumPy, y la comparación masiva C++–NumPy se hace en pytest | T-05, T-09, T-11 |
| DE-5 | Formato `.rdic.h5` 0.2 y P-7 (**decidida: D-034**, se acepta la recomendación) | Resultados 2D como datasets en `/results/dic2d_NNN/` (Anexo A.8). Patrón de speckle completo (`centers`, `sigmas`, `amplitudes`) como datasets en `/ground_truth/pattern`, no como atributo (límite de 64 KB, A-9): la semilla no basta, porque NumPy no garantiza que el flujo de `Generator` sea igual entre versiones. Un fichero 0.1 se sigue abriendo (misma versión mayor) | T-13, T-14 |
| DE-6 | Regla «valor con su incertidumbre» (**decidida: D-035**, se acepta la recomendación) | Sesgo: `abs(b̂) + 2·u(b̂) ≤ límite`, con `u(b̂)` de la dispersión entre realizaciones independientes (patrón y ruido), no entre POI de una misma imagen, que están correlacionados. Ruido: `σ̂ + 2·u(σ̂) ≤ límite`, con `σ̂` la media cuadrática de las σ espaciales por par y `u(σ̂)` su desviación típica entre pares dividida por √N. Sesgo del gradiente ≤ 100 µε (provisional: la mitad de R-E1, la misma proporción que R-U3 respecto a R-U1; la Etapa 0 no fija sesgo de deformación) | T-19 a T-22 |
| DE-7 | Versión al cerrar la etapa (**decidida: D-036**, se acepta la recomendación) | 0.3.0: se añade API (`dic2d`, formato 0.2, `Quadratic`, `SpecklePattern.from_dict`) sin cambios incompatibles previstos. Si alguno resulta incompatible, se anota en `api.md` §8 | T-28 |
| DE-8 | Tareas opcionales (**decidida: D-037**, se acepta la recomendación) | T-26 (imágenes reales de una DMK): recomendada, porque es barata y resuelve P-9 y R-S5 (A-3, A-4). Validación cruzada con OpenCorr/DICe: solo si DE-1 la exige; si no, queda para la etapa 10 | T-24, T-26 |

## 6. Tareas

### Bloque A — Preparación

#### [x] T-01 · Saneado documental heredado de la etapa 1
- **Cubre:** C-10 · **Depende de:** nada.
- **Ficheros:**
  - `docs/api.md`: §0, filas de tests Python, `.rdic.h5` y Windows, que aún dicen «36 pasan», «No probado» y «no probados»; §6, «CMake ≥ 3.20» (es ≥ 4.2, D-022); §7, pendientes ya resueltos.
  - `docs/convenciones.md` §8: «CI en 3.11, 3.12 y 3.13» (es 3.10–3.13, D-025).
  - `docs/instrucciones_proyecto.md`: la línea de convenciones aún dice «excepción abierta: el generador sintético usa grados» (cerrada por D-026).
  - `CLAUDE.md`: añadir `plan_etapa2.md` a la estructura.
  - **[usuario]** El panel de instrucciones del Proyecto en claude.ai tiene la misma frase de los grados y solo lo puede editar el usuario.
- **Aceptación:** ninguna afirmación de `docs/` contradice D-021 a D-029; `grep -rn "excepción abierta" docs CLAUDE.md` vacío; el diff solo toca documentos.

#### [x] T-02 · Inventario de datos de validación y cargador **[usuario: DE-2]**
- **Cubre:** C-7, C-8 · **Depende de:** DE-2.
- **Ficheros:** `validacion/datos.py` (nuevo), `docs/validacion_etapa2.md` (nuevo, §1), `src/tests/test_validation_data.py` (nuevo), `pyproject.toml` (marcador `data`).
- **Contenido:**
  1. Inventario de cada conjunto del Challenge 1.0 (muestras 1 a 17, con 3b y 11b) y del 2.0: nombre, número de imágenes, tamaño, `dtype` y profundidad de bits, verdad de referencia disponible y su formato, y pautas de envío de resultados (tamaño de subset u otras condiciones) si las hay. Contrastar con la tabla de referencia del Anexo C.
  2. Para cada verdad de referencia: si está en coordenadas de referencia (lagrangiana, como `convenciones.md` §4) o de la imagen deformada (euleriana), su origen de coordenadas (centro o esquina del píxel; 0 o 1) y su signo. Un error aquí es un sesgo falso del tamaño de la deformación por la distancia, o de medio píxel.
  3. Cargador que devuelve la imagen con su `dtype` original, sin reescalar, y la verdad de referencia en un formato común (desplazamiento uniforme, campo analítico o fichero), convertida a la convención propia.
  4. Lista cerrada de los conjuntos que cuentan para R-U1 y R-U3 en C-7: traslación uniforme con verdad exacta, buen contraste («0 to 200» o más) y ruido ≤ 1,5 GL. Resultado (D-031): **3, 6 y 16**. Quedan fuera la 5 (contraste variable) y la 3b (escalón). La 16 entra, al contrario que en esta propuesta, porque el fichero de la mesa da las posiciones del encoder con ±0,00084 px.
- **Aceptación:** inventario completo en `docs/validacion_etapa2.md` §1; un test marcado `data` (se omite si no existe `datasets/`; la CI no lo ejecuta) carga una imagen de cada conjunto y comprueba forma, `dtype` y SHA-256 frente al inventario. El marcador `data` es la única omisión admitida en C-10.

#### [x] T-03 · Diseño y decisiones antes del código **[usuario: DE-3 a DE-6]**
- **Cubre:** C-2, C-9, C-10 · **Depende de:** DE-3, DE-4, DE-5, DE-6.
- **Ficheros:** `docs/decisiones.md` (D-030 y siguientes; P-4 y P-7 pasan a entradas), `docs/convenciones.md` §6 y §9, `docs/api.md` (API propuesta de `dic2d`, marcada «propuesta»), este documento (Anexo A, si cambia algo).
- **Contenido:** registrar las decisiones previas; fijar la estructura de módulos (Anexo A.9), los códigos de estado (A.7), la rejilla y el tratamiento de la ROI (A.6) y los valores por defecto **provisionales** (`tol`, `max_iter`, umbrales), que T-10 y T-19 sustituyen por los definitivos.
- **Aceptación:** P-4 resuelto; `convenciones.md` §6 deja de decir «Abierta (etapa 2)»; sin cambios de código.

### Bloque B — Interpolación (C-1)

#### [x] T-04 · B-spline cúbica y quíntica en NumPy (`_ref`)
- **Cubre:** C-1 · **Depende de:** T-03.
- **Ficheros:** `src/richelieu_dic/dic2d/interpolation.py` (nuevo), `src/tests/test_interpolation.py` (nuevo).
- **Contenido:** `bspline_prefilter_ref(image, degree)`, `bspline_value_ref(coeffs, x, y, degree)` y `bspline_value_grad_ref(...)` para grados 3 y 5, con borde en espejo y horizonte de inicialización según el Anexo A.2. Coordenadas según D-016: el centro del píxel `(r, c)` está en `(x = c, y = r)`.
- **Aceptación:**
  1. En posiciones enteras reproduce la imagen con error ≤ 1e-11 del rango.
  2. Una imagen constante y una rampa lineal se reproducen a ≥ 10 px del borde con error ≤ 1e-10. **Afinado (D-039):** con el borde en espejo la rampa solo se reproduce a ≥ 20 px en la cúbica y a ≥ 30 px en la quíntica; la constante, en todo el dominio.
  3. Frente a `scipy.ndimage.spline_filter` + `map_coordinates(order=n, mode="mirror", prefilter=False)` en 5000 puntos aleatorios, incluidos los bordes: diferencia ≤ 1e-9 del rango (provisional). Si la diferencia viene de una convención de borde distinta, se documenta y se justifica la tolerancia.
  4. El gradiente analítico coincide con diferencias centrales (h = 1e-4) con error relativo ≤ 1e-6 en el interior.
  5. Imagen con NaN o menor que el soporte del spline: `ValueError`.
- **Registro:** diferencia máxima frente a SciPy; tiempo del prefiltro con 512 × 512 y con 4504 × 4504 px.

#### [x] T-05 · B-spline en C++ y bindings
- **Cubre:** C-1 · **Depende de:** T-04.
- **Ficheros:** `cpp/include/rdic/bspline.hpp`, `cpp/src/bspline.cpp`, `cpp/tests/test_bspline.cpp` (nuevos), `CMakeLists.txt`, `cpp/bindings/module.cpp`, `src/tests/test_interpolation.py`.
- **Contenido:** clase `rdic::BSplineImage` (coeficientes en `float64`, evaluación `const` y sin estado mutable, por tanto segura entre hilos); en Python, `_core.BSplineImage` con evaluación vectorizada y el GIL liberado.
- **Aceptación:** C++ = referencia con `rel ≤ 1e-12` en coeficientes, valor y gradiente, en 10⁴ puntos aleatorios con puntos a ≤ 2 px del borde; `ctest` con `test_bspline`; 0 avisos con `/W4` y con `-Wall -Wextra -Wpedantic`; la imagen de 4504 × 4504 px se prefiltra sin error (≈ 162 MB de coeficientes). **Afinado (D-039, punto 6):** `rel` se mide como `max|C++ − ref| ≤ 1e-12·max|ref|` sobre cada array.
- **Registro:** tiempos del prefiltro y de 10⁶ evaluaciones con cada grado **[Windows]**.

#### [x] T-06 · Error de interpolación sobre speckle sintético (E-11)
- **Cubre:** C-1 (diagnóstico; decide el interpolante por defecto junto con T-19) · **Depende de:** T-05.
- **Ficheros:** `validacion/error_interpolacion.py` (nuevo), `docs/validacion_etapa2.md` §2.
- **Contenido:** sin ruido, motas de 3, 4 y 5 px, traslación `s ∈ {0,05; 0,10; …; 0,95}` px. Como en traslación pura `I_def(x) = I_ref(x − s)` y el generador integra el píxel en la posición desplazada, se compara la imagen generada con la referencia interpolada en `x − s`. Métrica: error RMS relativo al rango, en el interior.
- **Aceptación:** script reproducible con semilla; tabla y figura registradas. No hay umbral: es un diagnóstico.
- **Hecho:** `validacion_etapa2.md` §2. Además mide el exceso de error junto al borde en espejo (encargo de D-039) y el efecto de `supersample` 15 (A-8); de ahí D-041 (margen mínimo al borde: 6 px con la cúbica y 10 px con la quíntica).

### Bloque C — Funciones de forma e IC-GN (C-2)

#### [x] T-07 · Funciones de forma en NumPy (`_ref`)
- **Cubre:** C-2 · **Depende de:** T-03 (DE-3).
- **Ficheros:** `src/richelieu_dic/dic2d/shape.py`, `src/tests/test_shape.py` (nuevos).
- **Contenido:** `n_params(order)`, `displacement_ref(p, dx, dy, order)`, matriz del warp (3 × 3 o 6 × 6, Anexo A.4), `compose_inverse_update_ref(p, dp, order)` y `params_from_deformation(deformation, X, Y, order)`, que traduce una deformación del generador a `p`.
- **Aceptación:**
  1. `p = 0` da la identidad.
  2. Con `Affine.from_strain`, `p[2:6]` coincide con `ground_truth(...).grad` (1e-12).
  3. Primer orden: la actualización compuesta coincide con aplicar `W(p) ∘ W(dp)⁻¹` punto a punto (1e-12).
  4. Segundo orden (**afinado por D-042**; lo escrito antes, «al dividir `|dp|` entre 10, el error baja al menos 100 veces», es imposible con `p` fijo): exacta si `dp` es de primer orden o nulo; el error baja ≥ 90 veces al dividir `p` y `dp` entre 10, y ≥ 9 al dividir solo `dp` (desde `0,1·dp`).
  5. `uxx = a` reproduce `u = ½ a Δx²`.
- **Hecho:** también `Deformation.hess` en el generador, que necesita `params_from_deformation` de segundo orden (y `Quadratic`, T-13). API en `api.md` §2.2.

#### [x] T-08 · IC-GN en NumPy (`_ref`) y oráculo FA-GN
- **Cubre:** C-2 · **Depende de:** T-04, T-07.
- **Ficheros:** `src/richelieu_dic/dic2d/icgn.py`, `src/tests/test_icgn.py` (nuevos).
- **Contenido:** `icgn_ref` según el Anexo A.3–A.6 (ZNSSD, órdenes 1 y 2, POI no enteros, `status`, `sigma_formal`) y `fagn_ref`, Gauss-Newton aditivo directo con el gradiente de la imagen deformada, solo como oráculo de tests.
- **Aceptación:**
  1. **Imagen analítica:** suma de 6 cosenos 2D con periodos de 16 a 40 px, evaluada exactamente en la rejilla y en el punto deformado, sin ruido ni cuantización. Deformación afín conocida (p. ej. `u = 3,37`, `v = −2,15`, `H = [[0,010; 0,005]; [−0,004; −0,008]]`) e inicio a 0,5 px de la verdad: orden 1, error ≤ 1e-4 px y ≤ 1e-5 px/px. Deformación cuadrática con orden 2: ≤ 1e-3 px, ≤ 1e-4 px/px y ≤ 1e-5 px/px² (provisional). Añadido por D-043: con `tol = 1e-8` converge en ≤ 6 iteraciones.
  2. **IC-GN = FA-GN** sin ruido: diferencia ≤ 1e-5 px y ≤ 1e-6 px/px.
  3. **Invarianza afín de intensidad:** `g' = a·g + b` da el mismo `p` (1e-9).
  4. **POI no entero** (centro en (100,5; 80,25)): mismo error que en 1. Lo necesita la etapa 4 (referencia dependiente de la cámara 2).
  5. **Casos degenerados:** subset constante, Hessiana singular (franjas en una sola dirección), huella fuera de la imagen y divergencia devuelven su `status` y `p = NaN`, sin excepción. Argumentos inválidos (subset par, orden distinto de 1 y 2) lanzan `ValueError`.
  6. `sigma_formal` es finito y positivo en los puntos válidos.
  7. La ZNSSD devuelta coincide (1e-12) con `core.znssd_ref` aplicada al subset de referencia y al subset deformado, interpolado con la `p` final. Así se cierra la casilla «Criterio ZNSSD» del Plan.
  8. Simetría: correlacionar (A, B) y luego (B, A) da desplazamientos opuestos dentro del ruido. En una traslación pura, `u(A→B) + u(B→A)` tiene media ≤ 0,002 px sobre la imagen (provisional). Detecta errores de signo y de centro del píxel que los demás tests no ven.
- **Hecho:** `dic2d/icgn.py` (`icgn_ref`, `IcgnResult`; `fagn_ref` sin exportar) y `src/tests/test_icgn.py` (57 tests). El jacobiano de A.3 convergía de forma lineal y el escalado de Jacobi no detectaba franjas en una dirección: D-043 (jacobiano centrado y proyectado, singularidad en los parámetros escalados de A.5, estados). API en `api.md` §2.3. Se marca la casilla «Criterio ZNSSD» del Plan.

#### [x] T-09 · Funciones de forma e IC-GN en C++
- **Cubre:** C-2, C-9 · **Depende de:** T-05, T-08.
- **Ficheros:** `cpp/include/rdic/{shape,icgn}.hpp`, `cpp/src/{shape,icgn}.cpp`, `cpp/tests/test_icgn.cpp` (nuevos), `CMakeLists.txt`, `cpp/bindings/module.cpp`, `src/tests/test_icgn.py`.
- **Contenido:** `rdic::icgn` para un POI e `icgn_batch` para un lote (secuencial, sin estado compartido, GIL liberado); Cholesky propio con control de pivote; sumas compensadas (D-015). No se guardan plantillas por POI: con 160 000 POI, subset de 25 px y 12 parámetros serían ≈ 9,6 GB; se recalculan en cada correlación.
- **Aceptación:**
  1. **Iteraciones fijas** (`tol = 0`, `max_iter = 5`): `p` de C++ y de la referencia coinciden a 1e-10 (parámetros escalados por `M^k`, Anexo A.5) y ZNSSD con `rel 1e-12`, en 200 POI de un par sintético con ruido y de la imagen analítica. La referencia resuelve con el mismo Cholesky que el C++ (no con `np.linalg.solve`), para que la diferencia solo venga del orden de las sumas. Si en algún POI no se alcanza 1e-10, se registra el número de condición de la Hessiana escalada y se justifica la tolerancia como `κ · 1e-15`; no se relaja en general. La ZNSSD casi nula (imagen sin ruido) se compara según **D-044**.
  2. **Parada normal:** mismo `status`, iteraciones iguales ±1 y `p` dentro de 10 veces `tol`.
  3. El resultado de cada POI es idéntico bit a bit con cualquier permutación y partición del lote (requisito para paralelizar en la etapa 7 sin cambiar resultados).
  4. Dos hilos Python llamando a la vez a `icgn_batch` dan resultados correctos.
  5. `ctest` con `test_icgn`; 0 avisos.
- **Hecho:** `rdic::icgn` e `icgn_batch` (`rdic/icgn.hpp`), `rdic/shape.hpp`, `_core.icgn_batch` y `_core.shape_*`. En la referencia, `tol ≥ 0` y `nan_on_failure` (para el criterio 1). D-044 (ZNSSD casi nula). Evidencia en §10.

#### [x] T-10 · Criterio de parada y radio de convergencia (E-10)
- **Cubre:** C-2 · **Depende de:** T-09.
- **Ficheros:** `validacion/convergencia.py` (nuevo), `docs/validacion_etapa2.md` §3, `docs/decisiones.md`.
- **Contenido:**
  1. `tol ∈ {1e-2, 1e-3, 1e-4, 1e-5, 1e-6}` en la configuración de referencia: efecto sobre σ y sesgo, distribución de iteraciones.
  2. Radio de convergencia: error inicial de 0 a 8 px (paso 0,5) en traslación y de 0 a 10° en rotación; subsets de 15, 21, 25 y 31 px; órdenes 1 y 2; porcentaje de POI que convergen a la verdad.
- **Aceptación:** `tol` por defecto = el mayor cuyo efecto sobre σ y sobre el sesgo es ≤ 0,001 px; `max_iter` por defecto por encima del percentil 99,9 de iteraciones, con margen; los dos y el radio de convergencia, registrados en una entrada D-NNN. El radio fija la precisión que T-11 debe dar.
- **Hecho:** campaña en `validacion/convergencia.py`, resultados en `validacion_etapa2.md` §3. `tol = 1e-4` (la regla escrita daba `1e-2`, que se descartó por el efecto sobre las derivadas), `max_iter = 35` y radio en **D-045**. Evidencia en §10.

### Bloque D — Estimación inicial y propagación (C-3)

#### [x] T-11 · Estimación inicial automática
- **Cubre:** C-3 · **Depende de:** T-03 (DE-4); T-09 y T-10 para la aceptación.
- **Ficheros:** `src/richelieu_dic/dic2d/initial.py`, `src/tests/test_initial.py` (nuevos), `pyproject.toml` (OpenCV).
- **Contenido (Anexo A.6):** ZNCC por FFT con normalización por imágenes integrales; estimación afín por características (SIFT, prueba de razón, `cv2.estimateAffine2D` con RANSAC), con una copia normalizada a 8 bit **solo para detectar**, nunca para medir; elección automática de la semilla.
- **Aceptación:**
  1. La ZNCC por FFT coincide con la búsqueda exhaustiva con `zncc_ref` en casos pequeños (plantilla de 21 px, búsqueda ±5 px): mismo máximo y valor a 1e-10. Este es su oráculo: el código Python es la implementación y no tiene versión C++ (DE-4).
  2. Traslaciones (3,4; −2,7), (35,5; 12,2) y (120,3; −80,1) px en 512 × 512 px: error de la estimación ≤ la mitad del radio de convergencia de T-10: ≤ 2,25 px con subset 25 y orden 1, ≤ 1,75 px con orden 2 (D-045).
  3. Rotaciones de 2°, 5° y 10°, solas y con 50 px de traslación: el IC-GN de la semilla converge desde la estimación por características.
  4. 50 realizaciones con semillas distintas: 100 % de semillas correctas.
  5. Imagen sin textura: fallo explícito, no un valor.
  6. Doble ejecución idéntica, también con RANSAC: fijar la semilla de OpenCV y comprobarlo.
- **Hecho:** `dic2d/initial.py` (`estimate_seed`, `SeedResult`, `SeedError` exportados; `zncc_fft`, `estimate_translation_fft`, `estimate_affine_features`, `affine_to_params`, `sssig` y `choose_seed` sin exportar) y `src/tests/test_initial.py` (37 tests). Umbrales, recortes y API en **D-046**; OpenCV (`opencv-python-headless>=4.8`) en las dependencias. Criterios 2 y 3 con cotas de diagnóstico más estrictas (FFT ≤ 0,1 px, características ≤ 0,05 px en traslación); test añadido para la elección automática cuando la FFT no basta. Evidencia en §10.

#### [x] T-12 · Rejilla, ROI y propagación guiada por fiabilidad
- **Cubre:** C-3 · **Depende de:** T-09, T-11.
- **Ficheros:** `src/richelieu_dic/dic2d/propagation.py`, `cpp/include/rdic/propagation.hpp`, `cpp/src/propagation.cpp`, `src/tests/test_propagation.py` (nuevos), bindings.
- **Contenido (Anexo A.6):** rejilla de POI enteros dentro de la máscara y con margen; cola de prioridad por ZNSSD con desempate por índice; el valor inicial de cada vecino es la función de forma del padre evaluada en el vecino; varias semillas; `status` para cada POI no alcanzado.
- **Aceptación:**
  1. C++ = referencia por POI: mismo `status` y `p` dentro de la tolerancia de parada. El orden de proceso puede diferir en empates numéricos y no se compara.
  2. ROI conexa con deformación afín: 100 % de POI alcanzados y convergidos.
  3. ROI en U o con un agujero: con una semilla se alcanza lo conectado; con varias, todo; lo no alcanzado queda con `status = 6` y `p = NaN`.
  4. Rotación de 10°: ≥ 99,9 % de POI válidos.
  5. Discontinuidad (salto de 5 px a lo largo de una línea): los POI que la cruzan quedan con `status` distinto de 0 o ZNSSD alto y no contaminan los lejanos. Se registra; las grietas son de la etapa 6.
  6. Doble ejecución idéntica.
- **Hecho:** `dic2d/propagation.py` (`make_grid`, `Grid`, `propagate_ref`, `propagate`, `PropagationResult`, `transfer_params`, `component_labels` y `auto_seeds`; sin exportar desde `dic2d`), `rdic/propagation.hpp` y `_core.propagate`; estados 5 y 6 en `rdic::IcgnStatus`. Margen de D-041 aplicado en la rejilla. Campaña E-13 en `validacion/movimiento_rigido.py` (con 14 casos extremos fijos añadidos a las 50 realizaciones), resultados en `validacion_etapa2.md` §11: C-3 cumplida. Detalles en **D-047**. Evidencia en §10.

### Bloque E — Generador, formato y API (C-5, C-6, C-9)

#### [x] T-13 · Generador: deformación cuadrática y patrón completo (P-7)
- **Cubre:** C-5, C-9 · **Depende de:** T-03 (DE-5).
- **Ficheros:** `src/richelieu_dic/synthetic/{deformation,speckle,__init__}.py`, `src/tests/test_deformation.py`, `src/tests/test_render.py`, `docs/api.md` §3 y §8.
- **Contenido:** clase `Quadratic` (desplazamiento polinómico de segundo orden con los coeficientes en el orden de DE-3, los mismos métodos que las demás y soporte en `deformation_from_dict`); `SpecklePattern.from_dict`, que acepta tanto las listas de `to_dict` como arrays (para leer los datasets de T-14).
- **Aceptación:** `grad` coincide con diferencias finitas; `inverse ∘ forward` = identidad (1e-10); `describe` hace el viaje de ida y vuelta; `params_from_deformation(Quadratic(...), order=2)` (T-07) devuelve exactamente sus coeficientes; `from_dict(to_dict(p))` genera una imagen idéntica (`np.array_equal`). Ampliación compatible en `api.md` §8.
- **Hecho:** `Quadratic` (en `synthetic`, `deformation_from_dict` y `__init__`) y `SpecklePattern.from_dict`; `Deformation.max_stretch(domain)`, con la cota exacta de la cuadrática en las esquinas del dominio, y `render_irradiance` le pasa `pattern.domain`. Tests en `src/tests/test_quadratic.py` (42; uno nuevo en vez de repartirlos en `test_deformation.py` y `test_render.py`). Detalles en **D-048**. Evidencia en §10.

#### [x] T-14 · Formato 0.2: resultados 2D y patrón en `.rdic.h5`
- **Cubre:** C-9 · **Depende de:** T-13, DE-5.
- **Ficheros:** `src/richelieu_dic/io/project.py`, `src/tests/test_io.py`, `docs/formato_proyecto.md`, `docs/api.md` §4.2 y §8.
- **Contenido:** datasets de resultados según el Anexo A.8; escritura y lectura del patrón; `format_version = "0.2"` en ficheros nuevos.
- **Aceptación:**
  1. Ida y vuelta exacta de todos los arrays (`np.array_equal`).
  2. Un fichero 0.1 se abre y admite resultados nuevos (la carpeta `results/` es aditiva; su atributo de versión no cambia).
  3. `parameters` contiene **todas** las opciones con su valor efectivo, también las que se dejaron por defecto; `inputs` identifica cámara, índices de imagen y SHA-256 de cada imagen.
  4. Como `append_frames` (D-024), una escritura que falla deja el fichero como estaba.
- **Hecho:** `Project.add_dic2d_result`, `dic2d_result`, `results`, `frame_sha256`, `set_pattern` y `pattern`; `io.image_sha256`; `FORMAT_VERSION = "0.2"`; `formato_proyecto.md` describe la 0.2. Tests en `src/tests/test_io_dic2d.py` (47; nuevo, en vez de ampliar `test_io.py`). Corregidos dos fallos previos de `io/project.py` (grupo vacío en `new_result`, `KeyError` en `open`). Detalles en **D-049**. Evidencia en §10.

#### [x] T-15 · API Python `richelieu_dic.dic2d`
- **Cubre:** C-3, C-9 · **Depende de:** T-12, T-14.
- **Ficheros:** `src/richelieu_dic/dic2d/__init__.py`, `src/tests/test_dic2d_api.py`, `docs/api.md` (§1 punto 4, sección nueva, §8).
- **Contenido (Anexo A.9):** `correlate(...)`, resultado con arrays y `to_project`, y `vsg(subset, step, window)`. Acepta imágenes `uint8`, `uint16`, `float32` y `float64`, que pasan a `float64` sin reescalar. Para series, `initial` admite el `Dic2DResult` del estado anterior: cada imagen se correlaciona siempre con la referencia (sin actualizarla, que es de la etapa 6), y el resultado anterior solo da los valores iniciales. Si alguno no converge, ese POI vuelve a la propagación normal. Los parámetros de cálculo son API desde ahora (D-027, punto 4): sus valores por defecto quedan en `api.md` y cualquier cambio posterior se anota en §8.
- **Aceptación:** extremo a extremo sobre una serie sintética de 192 × 192 px (traslación y afín): error ≤ 0,02 px; una serie de 5 estados con deformación creciente se resuelve con `initial` = resultado anterior y da lo mismo (dentro de `tol`) que sin él; `vsg(25, 8, 7) == 73` y `vsg(21, 4, 5) == 37`; un test por cada argumento inválido; `ruff` sin avisos.
- **Hecho:** `dic2d/correlation.py` (`correlate`, `Dic2DResult` con `to_project` y `from_project`, `vsg`), exportado en `dic2d`; `auto_seeds` recibe `tol` y `max_iter`. `degree` en vez de `interpolant`; el «error ≤ 0,02 px» se fija como RMS de `(u, v)` (el máximo se informa). Tests en `src/tests/test_dic2d_api.py` (46). Detalles en **D-050** y `api.md` §2.6.

#### [x] T-16 · Gradiente por ajuste de plano (deformación 2D mínima para validar)
- **Cubre:** C-5 · **Depende de:** T-15.
- **Ficheros:** `src/richelieu_dic/dic2d/strain.py`, `src/tests/test_strain2d.py` (nuevos).
- **Contenido:** `plane_fit_gradient_ref(result, n_w)`: ajuste por mínimos cuadrados de `u` y `v` en ventanas de `n_w × n_w` POI de la rejilla. Da `NaN` si falta algún POI de la ventana. Los tensores salen de `synthetic.strain_tensors`. **No se exporta** desde `dic2d/__init__`: no es API; la API de deformaciones es de la etapa 5, que puede usar esta función como `_ref`.
- **Aceptación:**
  1. Exacta (1e-12) con campos afines.
  2. Con ruido blanco σ = 0,01 px en `u` y `v`, paso 8 y ventana 7 × 7, el σ del gradiente coincide con la fórmula de la Etapa 0, `σ/(s·√(n²(n²−1)/12))` ≈ 89 µε, a ±3 % (Monte Carlo con 10⁴ ventanas).
  3. Se informa el VSG en px y, si se da la escala, en mm.
- **Hecho:** `dic2d/strain.py` (`plane_fit_gradient_ref`, `PlaneFitGradient` con `tensors()`, `vsg_px` y `vsg_mm`), sin exportar. Ventana centrada e impar; `NaN` por `status ≠ 0` y en los bordes. Tests en `src/tests/test_strain2d.py` (33). Detalles en **D-051** y `api.md` §2.7.

#### [x] T-17 · MIG y umbral de R-S5 (E-9)
- **Cubre:** C-6 · **Depende de:** T-15; T-26 para el umbral definitivo.
- **Ficheros:** `src/richelieu_dic/dic2d/quality.py`, `src/tests/test_quality.py`, `validacion/mig_umbral.py` (nuevos), `docs/convenciones.md` (definición), `docs/decisiones.md`.
- **Contenido:** `mig(image, roi=None)`: media del módulo del gradiente en DN/px, con el operador de diferencias de la definición original del MIG (Pan et al., 2010; comprobar si es Sobel o diferencias centrales). Así el umbral es comparable con la literatura; la derivada del B-spline daría valores algo distintos. Con imágenes de 8 bit se informa también el MIG escalado a 12 bit (×4095/255), para comparar con las propias. Campaña: relación entre MIG y el ruido estático medido (E-1), variando diámetro de mota (3, 4, 5 y 7 px), cobertura, contraste y ruido; ajuste de una relación del tipo `σ_u ≈ k·σ_ruido/MIG`; comprobación con las muestras experimentales del Challenge.
- **Aceptación:** con una rampa de pendiente `g`, `MIG = g` (1e-9) en el interior; la relación empírica, su banda y el umbral (MIG para el que se predice σ_u = 0,02 px con subset de 25 px) quedan en una entrada D-NNN, marcada «provisional» si no hay imágenes reales.
- **Hecho:** `dic2d/quality.py` (`mig`, `mig_12bit`, exportados), `validacion/mig_umbral.py` (E-9). Operador: diferencias centrales (el artículo admite también Prewitt; no es Sobel). Umbral provisional `MIG/σ_ruido ≥ 3,9` (110 DN/px con la cámara por defecto). Tests en `src/tests/test_quality.py` y `test_mig_umbral.py` (35). Resultados en `validacion_etapa2.md` §12 (no §9, que es de T-24). Detalles en **D-052**. C-6 cumplida con umbral provisional (A-3).

### Bloque F — Validación (C-2 a C-9)

#### [x] T-18 · Regresión rápida en pytest y en la CI
- **Cubre:** C-10 · **Depende de:** T-15.
- **Ficheros:** `src/tests/test_dic2d_regression.py` (nuevo), `pyproject.toml` (marcadores `slow` y `data` registrados en `markers`, con `--strict-markers`), `.github/workflows/ci.yml` (`ruff check src examples validacion`; OpenCV entra con las dependencias).
- **Contenido:** casos de 128 a 192 px con semilla fija: traslación subpíxel sin ruido (error medio ≤ 0,01 px), afín con rotación de 3° (orden 1), cuadrática (orden 2), ruido estático (σ ≤ 0,03 px, cota más holgada por la muestra pequeña) y propagación con agujero.
- **Aceptación:** la CI sigue en verde en las 8 combinaciones; el tiempo añadido por job es ≤ 2 min (si no, los lentos se marcan `slow` y van a un job aparte, solo Linux y Python 3.12). Comprobación manual, una vez: invertir el signo de `Δp` en el C++ hace fallar la suite.
- **Hecho:** `src/tests/test_dic2d_regression.py` (7 tests: los cinco casos y dos de reproducibilidad; 2,7 s en local, ninguno `slow`). La CI no necesitaba más cambios (OpenCV, `ruff check src examples validacion` y los marcadores ya estaban); se pasa a `actions/checkout@v5` y `actions/setup-python@v6` (Node.js 24) para quitar el aviso de Node.js 20. Invertir el signo de `Δp` en `cpp/src/icgn.cpp` hace fallar 5 de los 7.

#### [x] T-19 · Ruido estático y sesgo subpíxel (E-1, E-2)
- **Cubre:** C-4 · **Depende de:** T-15, T-10.
- **Ficheros:** `validacion/ruido_sesgo.py` (nuevo), `docs/validacion_etapa2.md` §4, `docs/decisiones.md`.
- **Contenido:** según el Anexo B. Configuración de referencia para el criterio; matriz de interpolantes, órdenes, subsets y tamaños de mota como información.
- **Aceptación:** C-4 con la regla de DE-6. Interpolante por defecto: el más barato que cumple R-U3 con motas de 3 a 5 px; subset por defecto: el de la Etapa 0 (25 px) salvo que los datos aconsejen otro. Ambos en una entrada D-NNN. Si R-U1 o R-U3 no se cumplen, **se avisa antes de seguir**: no se cambia la configuración de referencia para pasar. Si σ_u > 0,011 px, se avisa del riesgo para C-5 (A-7).
- **Línea base para R-T3:** las métricas de E-1 y E-2 (y después las de E-3 a E-6, de T-20 y T-21) se guardan con semillas, commit y parámetros en `validacion/linea_base_etapa2.json`, que sí va a git porque es pequeño. La etapa 7 repite las campañas y compara: ninguna optimización puede empeorarlas más allá de su incertidumbre.
- **Hecho:** `validacion/ruido_sesgo.py` (E-1, E-2 y matriz) y `src/tests/test_ruido_sesgo.py` (14). **C-4 cumplida**: ruido σ̂ + 2u = 0,0051 px (≤ 0,02) y sesgo máx. |b̂| + 2u = 0,00069 px (≤ 0,01), 100 % de POI válidos; también frente a los objetivos. Sin aviso A-7 (σ_u = 0,005 px). D-053: se mantienen la cúbica y el subset 25. Línea base en `validacion/linea_base_etapa2.json`. Matriz de información con 256 px y solo `(s, 0)` (con 512 px habrían sido ≈ 4 h). Resultados en `validacion_etapa2.md` §4.2 y §4.3.

#### [x] T-29 · El generador como patrón de referencia (A-8)
- **Cubre:** C-4, C-5 (requisito previo) · **Depende de:** T-09; va antes de T-19 y T-20.
- **Ficheros:** `validacion/error_generador.py` (nuevo), `src/tests/test_render.py` (solo si aparece un defecto), `docs/validacion_etapa2.md` §4.
- **Contenido:**
  1. **Convergencia de la cuadratura y del desenfoque:** irradiancias sin ruido ni cuantización con `supersample` 5 (por defecto), 9 y 15, para traslaciones `s = 0…1` px en pasos de 0,05 y para una afín de E-4. Se correlacionan con el IC-GN y la diferencia entre la curva de sesgo con 5 y con 15 es el error de discretización del generador.
  2. **Cuantización a 12 bit sin ruido:** la misma curva, con `noise=False` y cuantizando. Mide cuánto sesgo introduce la cuantización por sí sola (con ruido, este se reduce por el efecto de *dither*).
  3. **Equivalencia ya probada:** comprobar que sigue pasando el test de D-014 (deformar la imagen equivale a mover las motas, < 1e-10).
  4. **Tiempos** de `render_image` con 512 × 512 y 4504 × 4504 px, para dimensionar el Anexo B (número de patrones y de realizaciones).
- **Aceptación:** la diferencia del punto 1 es ≤ 0,001 px en desplazamiento y ≤ 10 µε en gradiente en todo el barrido; si no, se sube `supersample` por defecto **solo en las campañas** (se registra en D-NNN; el valor por defecto de `Camera` es API y no cambia sin anotarlo). Resultados de los puntos 2 y 4 registrados.
- **Hecho:** `validacion/error_generador.py` (E-14) y `src/tests/test_error_generador.py` (11). Diferencia ss 5 − ss 15: ≤ 1,5e-6 px y ≤ 0,14 µε (límites 0,001 px y 10 µε): no se sube `supersample`, sin decisión nueva. La comparación no ve errores que se cancelan entre referencia y deformada (`validacion_etapa2.md` §4.1). Cuantización a 12 bit sin ruido: ≤ 1,7e-5 px. El tiempo y la memoria de 4504 px se extrapolan (≈ 105 s y ≈ 7,7 GiB), por decisión del usuario: no caben en la memoria libre del PC de desarrollo.

#### [x] T-20 · Ruido de deformación y deformaciones conocidas (E-3, E-4, E-5)
- **Cubre:** C-5 · **Depende de:** T-13, T-16, T-19.
- **Ficheros:** `validacion/deformacion.py` (nuevo), `docs/validacion_etapa2.md` §5.
- **Aceptación:** C-5. Además se registra, como información:
  - hasta qué deformación converge el 99 % de los POI en una sola correlación, con estiramientos homogéneos de 10 % y 20 % y una afín con escalado anisótropo de 10 % en x. Esta última es una cota holgada del cambio de escala local entre las dos cámaras: con 25° y cámaras simétricas es de ≈ ±4 % en los bordes del campo de 340 mm, estimación propia sin verificar (relevante para R-E4, etapa 6, y para el emparejamiento estéreo, etapa 4);
  - el sesgo del primer orden ante un campo cuadrático (forma insuficiente), comparado con el segundo orden.
- **Hecho:** `validacion/deformacion.py` (E-3, E-4, E-5 y convergencia) y `src/tests/test_deformacion.py` (13). **C-5 cumplida**: ruido 102 µε con VSG 73 (≤ 200) y 414 µε con VSG 37 (≤ 500) en εxx, εyy y εxy (D-054; con γ la fina daría 569); sesgo de H ≤ 4,7 µε y de u ≤ 0,00049 px en los 70 casos de E-4; el orden 2 cumple con el cuadrático (≤ 0,00071 px, ≤ 16,9 µε). Objetivos de 100 y 300 µε no alcanzados. Información: 100 % de convergencia hasta el 20 % (isótropo y anisótropo); el orden 1 tiene el sesgo teórico (0,0124 px con k = 1e-3). Línea base ampliada. Resultados en `validacion_etapa2.md` §5.

#### [x] T-21 · Resolución espacial con sinusoides sintéticas (E-6)
- **Cubre:** C-8 · **Depende de:** T-15.
- **Ficheros:** `validacion/resolucion.py` (nuevo), `docs/validacion_etapa2.md` §6.
- **Contenido:** `Sinusoidal` de 0,1 px de amplitud y longitudes de onda de 10 a 150 px; órdenes 1 y 2; subsets de 15 a 41 px. La teoría es la proyección del desplazamiento verdadero sobre la función de forma en el subset (Anexo A.10); con forma afín y pesos uniformes, la razón de amplitudes en el centro es la media de la sinusoide en la ventana.
- **Aceptación:** C-8, primera parte: |razón medida − razón teórica| ≤ 0,03 para λ ≥ 1,5·L (provisional); curva de transferencia de cada configuración registrada.
- **Hecho:** `validacion/resolucion.py` (E-6) y `src/tests/test_resolucion.py` (30); D-055 (sin ruido, desplazamiento transversal, regla de D-035 sobre la razón y POI válidos sobre los observables con 0,1 px de holgura, esto último aprobado por el usuario tras la primera campaña). **C-8, primera parte, cumplida**: |Δ| + 2u ≤ 0,017 en los 56 casos con λ ≥ 1,5·L (subsets 15–41, órdenes 1 y 2), desfase ≤ 0,0034. ℓ₁₀% teórico ≈ 4·L con orden 1 y ≈ 1,29·L con orden 2. Con ruido y longitudinal también cumple (información). Punto abierto: con subset 21 y paso 4 la rejilla deja POI con holgura nula en el margen (96 % de válidos sobre todos). Línea base ampliada. Resultados en `validacion_etapa2.md` §6.

#### [x] T-22 · DIC Challenge 1.0 (E-7)
- **Cubre:** C-7 · **Depende de:** T-02, T-15, T-16, T-19.
- **Datos:** `validacion/datos.py` da referencia, imágenes y verdad en la convención propia (signos, centro de rotación, escalón en y, recorte de la muestra 14 y conversión euleriana → lagrangiana ya resueltos; `validacion_etapa2.md` §1).
- **Ficheros:** `validacion/challenge_1.py` (nuevo), `docs/validacion_etapa2.md` §7.
- **Contenido:** todos los conjuntos con verdad de referencia, con la configuración de referencia y, si las pautas del Challenge fijan otra, también con esa. Las muestras 12 y 13 (experimentales, sin verdad) se procesan y se registran cortes y mapas sin criterio.
- **Aceptación:** ningún conjunto necesita intervención manual; R-U1 y R-U3 se cumplen en la lista cerrada de T-02 (si un conjunto falla por un defecto propio, como motas submuestreadas, se documenta y **no se relaja** el requisito sin D-NNN); tabla de resultados por conjunto.
- **Hecho:** `validacion/challenge_1.py` (E-7) y `src/tests/test_challenge_1.py` (22, 4 con datos); ROI fija de la Sample16 en `datos.py`; D-056. **C-7, parte de T-22, cumplida**: R-U1 0,0052, 0,0028 y 0,0032 px; R-U3 0,0047, 0,0041 y 0,0087 px (muestras 3, 6 y 16); 100 % de válidos. Decisiones del usuario: en la Sample16, ROI con las columnas que se mueven (36–454) y ruido del primer paso, por la distorsión del objetivo, como en el artículo; las muestras 2 y 4 (MIG/σ 0,95 y 0,34) como defecto propio. Desviación aprobada tras la campaña de prueba: u(b) de R-U3 con la σ de ruido del conjunto, no la espacial de cada imagen (con esta, la 16 daba 0,0102). Cortes de las muestras 14 y 15, con la configuración de las pautas, listos para T-24. Hallazgo: `correlate` con `initial` falla con saltos de más de 4,5 px entre estados (Sample13, `validacion_etapa2.md` §7.6). Resultados en `validacion_etapa2.md` §7.

#### [x] T-23 · DIC Challenge 2.0 (E-8) **[usuario: acceso al artículo]**
- **Cubre:** C-8 · **Depende de:** T-02, T-16, T-21.
- **Ficheros:** `validacion/challenge_2.py` (nuevo), `docs/validacion_etapa2.md` §8.
- **Contenido:** imágenes de la 2.0 (ver Anexo C). La resolución espacial y el MEI se calculan **con las definiciones del artículo** (Reu et al., 2022, en `datasets/`): fila central; periodo con 10 % de atenuación según un polinomio de orden 12; MEI = `n·ℓ₁₀%` (desplazamiento) y `n·ℓ₁₀%²` (deformación). Antes hay que confirmar la verdad provisional `datos.Estrella` (fase, fila del máximo, origen de `λ(x)` y campo de deformación; `validacion_etapa2.md` §1.4 y §1.9): con las imágenes sin ruido (Star 1 y 3) y un subset grande, el resultado debe coincidir con la proyección teórica del Anexo A.10.
- **Aceptación:** resolución espacial y MEI de desplazamiento y deformación con la configuración de referencia y con la fina; coherencia con T-21.
- **Hecho:** `validacion/challenge_2.py` (E-8) y `src/tests/test_challenge_2.py` (26, 5 con datos); `datos.Estrella` con las fórmulas de λ del artículo; D-058. Verdad confirmada: máximo en la fila 250 (±0,049 px) y deformación = gradiente del desplazamiento (no Green-Lagrange). Coherencia con T-21 fijada como |ℓ₁₀%,medido/ℓ₁₀%,teo − 1| ≤ 5 % (provisional) frente al mismo ajuste de orden 12 sobre la teoría. **C-8, parte de T-23, cumplida**: desviaciones de −2,3 % a +0,3 %; Star 3 y 4 con la referencia (VSG 73) fuera del rango de 150 px en la medida y en la teoría. MEI de desplazamiento 0,55–0,62 px²; barrido de subsets para T-24 (MEI del código 0,54–0,57 px² con orden 1 y 0,33–0,35 px² con orden 2). Resultados en `validacion_etapa2.md` §8.

#### [x] T-24 · Comparación con los códigos publicados **[usuario: DE-1]**
- **Cubre:** C-7, C-8 · **Depende de:** T-22, T-23, DE-1.
- **Ficheros:** `docs/validacion_etapa2.md` §9.
- **Contenido:**
  - **2.0:** recalcular ruido, resolución espacial y MEI de cada código de `Results/` con el mismo script que para el código propio (los nombres de carpeta Star5 y Star6 están intercambiados; `datos.resultados_challenge_2`). Comprobar el script reproduciendo alguna cifra de las figuras 8 a 10 del artículo.
  - **1.0:** leer las tablas 4 a 8 del artículo (son imágenes en el PDF) para las muestras 14 (L5) y 15 (K250), y validar el análisis propio de líneas de corte reproduciendo con él el resultado de ejemplo del código A (`Sample14_ExampleInput_CodeA.dat`), que está en esas tablas.
  - Si alguna cifra no se puede obtener con incertidumbre aceptable, alternativa de D-030: OpenCorr y DICe compilados **fuera del repositorio** (D-001) y ejecutados sobre las mismas imágenes y parámetros, registrando versión y commit.
- **Aceptación:** criterio de DE-1, cumplido y documentado.
- **Hecho:** `validacion/comparacion_codigos.py` y `src/tests/test_comparacion_codigos.py` (20, 7 con datos); `datos.resultados_challenge_2` lee los 54 CSV; D-059. **C-7 y C-8 cumplidas**, y la mediana en 3 de 8 métricas. Decisiones del usuario, conocidas las cifras: subset 31 en el 1.0 (con 25, el ruido de Sample14 queda fuera) y RMSE del código A como información. Corregida la región de los cortes de T-22 (50 px, no 55). Hallazgos: dos series publicadas repetidas, y el MEI de deformación con orden 2 fuera del intervalo con subsets 21 y 29. Resultados en `validacion_etapa2.md` §9.

#### [x] T-25 · Reproducibilidad y trazabilidad de una correlación completa
- **Cubre:** C-9 · **Depende de:** T-14, T-15.
- **Ficheros:** `src/tests/test_reproducibility.py`.
- **Contenido:** dos procesos Python distintos generan un par, correlacionan con propagación, guardan en `.rdic.h5` y releen.
- **Aceptación:** SHA-256 iguales de todos los arrays de resultado; resultado independiente del orden de los POI (T-09); procedencia y parámetros presentes. Pasa en local **[Windows]** y en la CI (cada máquina contra sí misma; R-D5 no exige igualdad entre sistemas).
- **Hecho:** `test_reproducibility.py` (4 tests nuevos, más 5 en `test_dic2d_api.py` y 3 en `test_io_dic2d.py`). **C-9 cumplida.**
  - Siete casos (órdenes 1 y 2, ROI, giro de 15° con semilla por características, semillas dadas, serie con `initial` y parámetros distintos de los de por defecto): huellas iguales en dos procesos y en un tercero con un hilo.
  - Un proceso nuevo rehace cada resultado bit a bit solo con el `.rdic.h5`.
  - Ampliación aprobada por el usuario: `initial_sha256` y núcleo y versiones en la procedencia (D-060). Los arrays no cambian.

#### [x] T-30 · Lectura de los TIFF Mono16 de la cámara (D-063, D-064)
- **Cubre:** requisito previo de la T-26; R-D1 y R-D4 · **Depende de:** T-14 (`image_sha256`) **[Windows]**.
- **Ficheros:** `pyproject.toml` (dependencia `imagecodecs`), `src/richelieu_dic/io/{images,__init__}.py`,
  `src/tests/test_io_camera.py` (nuevo), `docs/api.md` §4.1 y §8, `docs/convenciones.md` §1, README (dependencia).
- **Contenido:**
  1. `load_camera_tiff(path, bit_shift=4) -> (imagen, meta)`:
     - lee con tifffile (más `imagecodecs`);
     - exige una página, imagen 2D, `uint16` y una muestra por píxel;
     - pasa a `<u2` contiguo;
     - comprueba que los `bit_shift` bits bajos valen 0 en todos los píxeles (si no, `ValueError` con el número de
       píxeles afectados);
     - desplaza `bit_shift` bits a la derecha.
     `meta` incluye `compression`, `byteorder` del fichero, `pixel_format = "Mono16"`, `bit_shift`, `bit_depth = 12`
     y `file_sha256` (SHA-256 de los bytes del fichero). `bit_shift` admite de 0 a 4.
  2. `image_sha256`: pasa a little-endian antes de calcular la huella. Las huellas de arrays `<u2` no cambian.
  3. `imagecodecs` en `dependencies` de `pyproject.toml`; CI y README al día.
  4. Fuera de esta tarea: el nivel de saturación (P-14) y las imágenes externas en el `.rdic.h5` (P-5).
- **Aceptación** (criterios escritos antes del código):
  1. **Fichero real** (`datasets/camara/example_mo16.tiff`, marcador `data`):
     - forma 4504 × 4504, `dtype` `<u2`, mínimo 416, máximo 4094, 3593 niveles y media 2219,0436311890912 (±1e-9);
     - igual bit a bit a la lectura independiente con Pillow (que llega con matplotlib, del extra `dev`), desplazada
       4 bits;
     - `meta["compression"]` = LZW, `meta["byteorder"]` = big-endian y `meta["file_sha256"]` =
       `c3aa3a806b94477ea986fd8fb7292de8c60ceaa99caf7aacd8d5ad3c7bfd154d`.
  2. **Sintéticos** (corren en la CI): TIFF escritos con tifffile en las cuatro combinaciones de big y little-endian y
     de LZW y sin compresión, con valores `v << 4`. Los cuatro se leen como `v` exactamente y dan la misma
     `image_sha256`.
  3. **Errores:**
     - `ValueError` con: un píxel con bits bajos distintos de 0, varias páginas, imagen RGB o con 2 muestras, y
       `bit_shift` fuera de 0–4;
     - `TypeError` con imágenes de 8 bit o `float32`.
  4. **Huellas:**
     - `image_sha256(a.astype(">u2")) == image_sha256(a)`;
     - las huellas ya registradas siguen iguales (`test_io_dic2d.py` y `test_reproducibility.py` pasan sin cambios).
  5. **Errores introducidos a propósito:** sin desplazar, sin pasar a little-endian y sin comprobar los bits bajos.
     Cada uno debe hacer fallar al menos un test.
  6. **Suite y estilo:** suite completa en Windows con `RDIC_REQUIRE_CORE=1`, 0 omitidos con los datos; CI en verde con
     `imagecodecs` en Ubuntu y Windows y Python 3.10–3.13; `ruff` sin avisos.
- **Hecho:** `io.load_camera_tiff`, `image_sha256` en little-endian e `imagecodecs>=2025.3.30`; `test_io_camera.py`, 29
  tests. Se cumplen los seis criterios. Añadidos aprobados por el usuario: `ValueError` si un valor no cabe en 12 bit, y
  corrección de D-064 (la cámara satura en 4094; P-14 resuelto, a confirmar en la T-26).

#### [x] T-26 · Imágenes reales de una DMK 38UX541 (opcional, recomendada) **[usuario: DE-8]**
- **Cubre:** C-6 (umbral definitivo); información para C-4 · **Depende de:** T-15, T-17, T-30 (lectura de los TIFF de
  la cámara).
- **Contenido:**
  1. ≥ 20 imágenes estáticas a 12 bit de una probeta pintada, en la configuración de referencia (≈ 1 m, f/5,6–f/8, LED en continua), guardadas como TIFF de 16 bit con el software del fabricante (la adquisición propia es de la etapa 8).
  2. Pares de imágenes de una superficie uniforme a varias exposiciones para estimar ganancia, pozo lleno y ruido de lectura (curva de transferencia simplificada; la caracterización EMVA 1288 completa queda fuera).
- **Aceptación:** ruido estático real 2D registrado; P-9 resuelto o con valores parciales en una entrada D-NNN; E-1 repetido con el ruido medido; umbral de R-S5 fijado.
- **Hecho:** `validacion/camara_real.py` (E-15 y E-16), `hoja_speckle.py`, inventario de las 254 imágenes y
  `src/tests/test_camara_real.py` (17 tests). P-9 resuelto (D-065); E-1 con el ruido medido, 0,0052 y 0,0051 px; ruido
  estático real ≤ 0,0089 px; umbral de R-S5 confirmado en 3,9 (D-066). Resultados en `validacion_etapa2.md` §13 y §14.
  - Desviación: hoja de speckle impresa en lugar de probeta pintada, aceptada por el usuario.
  - Hallazgo: las cámaras no son lineales por encima de ≈ 2700 DN (punto abierto para la etapa 8).

#### [x] T-27 · Tiempos de referencia (E-12; informativa)
- **Cubre:** información para la etapa 7 (no es condición) · **Depende de:** T-12 **[Windows]**.
- **Contenido:** tiempo por POI (subset de 25 px; órdenes 1 y 2; cúbica y quíntica; un hilo), prefiltro de 4504 × 4504 px, propagación de ≈ 160 000 POI y memoria máxima. Contexto: con 3 correlaciones por estado estéreo y ≈ 160 000 POI, 60 s por estado son ≈ 125 µs por correlación con un hilo; con paralelismo, ese presupuesto se multiplica por el número de hilos útiles.
- **Equipo:** se mide en el PC de desarrollo (i7-11800H) y, si está disponible, también en el de producción (i9); R-T1 se juzga con el de producción (D-011).
- **Aceptación:** cifras registradas en §10 y en `docs/validacion_etapa2.md` §10, con el equipo de cada cifra. Si las sumas compensadas resultan ser el cuello de botella, se anota para la etapa 7: no se quitan aquí (D-015).
- **Hecho:** `validacion/tiempos.py` (E-12) y `src/tests/test_tiempos.py` (9 tests). En el PC de desarrollo, con un hilo: 198 µs por POI (cúbica, orden 1), prefiltro en 0,19 s y `correlate` de 158 404 POI en 31,5 s con 1,26 GiB. Las sumas compensadas cuestan entre el 7 y el 15 %: no son el cuello de botella. Cifras en `validacion_etapa2.md` §10. El PC de producción, sin medir.
  - Hallazgo corregido (D-062): la semilla por características fallaba en imágenes de 4504 px.

### Bloque G — Cierre

#### [x] T-28 · Documentación, versión y cierre de la etapa
- **Cubre:** C-10 · **Depende de:** todas las anteriores que entren en la etapa.
- **Ficheros y cambios:**
  - `Plan de desarrollo — Aplicación DIC 3D.md`: tareas de la etapa 2 marcadas, etapa 2 «Completada», fila en el registro de avance.
  - `api.md`: §0 con lo comprobado, §1, secciones de `dic2d` y del formato 0.2, §8 con todos los cambios.
  - `convenciones.md`: §6 (formas, VSG, MIG), §9 (puntos abiertos).
  - `formato_proyecto.md`: versión 0.2.
  - `decisiones.md`: entradas D-030 y siguientes; P-4, P-7 (y P-9, si procede) resueltos.
  - `CLAUDE.md` (estructura con `validacion/`, `dic2d/` y `docs/validacion_etapa2.md`; estado), `instrucciones_proyecto.md` (estado) y README (dependencia de OpenCV, cómo ejecutar las campañas y dónde poner los datos del Challenge).
  - `docs/validacion_etapa2.md` completo, con commit, semillas y versión de cada cifra; `validacion/linea_base_etapa2.json` al día.
  - Versión según DE-7 en `CMakeLists.txt`, `pyproject.toml` y el respaldo de `__version__`; etiqueta `Version-0.3.0`.
  - Este documento: estado «Completada» y §10 completo.
- **Aceptación:** C-1 a C-10 con evidencia en §10; CI en verde sobre el commit de cierre; diff revisado por el usuario.
- **Hecho:** versión 0.3.0 con `src/tests/test_version.py`, que compara los tres sitios; línea base de R-T3 repetida con
  el código final (`validacion_etapa2.md` §15); documentación al día. Resumen de C-1 a C-10 en §10.

## 7. Orden recomendado y esfuerzo

```
DE-1..DE-8 (decisiones; DE-3..DE-6 antes de T-03)
T-01, T-02 (en paralelo con todo)
T-03 → T-04 → T-05 → T-06
T-03 → T-07 → T-08 (necesita T-04) → T-09 (necesita T-05) → T-10
T-03 → T-11
T-09, T-10, T-11 → T-12 → T-15
T-03 → T-13 → T-14 → T-15
T-15 → T-16, T-17, T-18, T-21, T-25
T-09 → T-29 (error del generador; antes de cualquier campaña de E-1 a E-5)
T-10, T-15, T-29 → T-19 → T-20 (con T-13, T-16)
T-02, T-19 → T-22 ; T-21 → T-23 ; T-22, T-23 → T-24
T-14 → T-30 → T-26 ; T-27 (opcional e informativa, cuando haya T-15 y T-12)
T-28 (al final)
```

| Bloque | Esfuerzo estimado (dedicación parcial) |
| --- | --- |
| A — Preparación | 0,5–1 semana |
| B — Interpolación | 1,5–2 semanas |
| C — Formas e IC-GN | 2,5–3 semanas |
| D — Estimación inicial y propagación | 1,5–2 semanas |
| E — Generador, formato y API | 1–1,5 semanas |
| F — Validación (incluida T-29) | 2,5–3,5 semanas |

Estimación propia, no medida (A-6). T-04 a T-09 son las de más riesgo (primer código numérico serio en C++) y van
primero; T-02 conviene hacerla pronto, porque el formato real de los datos puede cambiar T-22 y T-23.

## 8. Fuera de alcance

- Correlación estéreo, triangulación y seguimiento temporal en dos cámaras (etapa 4). Sí se deja preparado el IC-GN con POI no enteros.
- Lectura del `.npz` de calibración, D-020, P-11 y verificación de D-016 frente a `cornerSubPix` (etapa 3). En 2D la convención del centro del píxel no afecta al desplazamiento medido.
- Deformaciones sobre la superficie 3D, plano tangente, extensómetro virtual y alineación con la probeta (etapa 5). Aquí solo hay un ajuste de plano 2D para validar (T-16).
- Actualización incremental de la referencia, grietas y bordes, iluminación no afín y atípicos (etapa 6).
- Paralelización (OpenMP o TBB), GPU y gestión de memoria de series largas (etapa 7).
- Comprobación automática de R-S1 a R-S4 (tamaño de mota, cobertura, contraste y saturación) sobre la imagen de referencia: etapa 8, según la tabla de verificación de la Etapa 0. Aquí solo se fija el umbral de R-S5 (T-17).
- Recorte de subsets por la máscara y exclusión de píxeles saturados dentro del subset (etapa 6).
- Ponderación gaussiana del subset, prefiltrado gaussiano de las imágenes y DIC global. Se consideran solo si R-U3 o C-8 no se cumplen, con una entrada D-NNN.
- Comparación completa con OpenCorr y DICe (etapa 10), salvo lo que exija DE-1.
- Esquema definitivo de `.rdic.h5` e intercambio de la covarianza de la calibración (P-5, etapas 3 y 4).

## 9. Reglas para la ejecución con Claude Code

- Leer antes `CLAUDE.md`, este documento (con los anexos que cite la tarea) y la tarea concreta; empezar en modo Plan.
- Todo algoritmo nuevo del núcleo, primero en NumPy (`_ref`) y la versión C++ validada contra él (D-002). La
  estimación inicial por FFT y por características es la excepción: vive solo en Python y su oráculo es la búsqueda
  exhaustiva (DE-4).
- Código como ficheros completos y con tests: Python en `src/tests/`, C++ en `cpp/tests/`.
- Sin `-ffast-math`, `-march=native` ni `/arch`; `/fp:precise` en MSVC; `-ffp-contract=off` en GCC y Clang (D-040); sumas compensadas; semillas explícitas
  (D-015). Ningún estado compartido entre POI en el núcleo.
- Tras cambiar C++, repetir `python -m pip install -e ".[dev]"` (D-022) y ejecutar `RDIC_REQUIRE_CORE=1 python -m pytest`.
- Las campañas escriben en `salida/`; a git solo van los scripts y el resumen de `docs/validacion_etapa2.md`, con
  commit, semillas y versión de cada cifra.
- Los datos (Challenge, imágenes reales) no entran en git.
- Commits pequeños que citan el `T-NN`. Cambios de API en `api.md` §8; decisiones como entradas nuevas en
  `decisiones.md` (nunca se borra una entrada).
- richelieu_calibration no se edita desde este repositorio (D-017). OpenCorr y DICe no son dependencia (D-001).
- Al terminar cada tarea, informar con claridad de qué se ha probado (con la salida de los comandos) y qué no.

## 10. Registro de ejecución

Una fila por tarea terminada o por evidencia de una condición de salida, la más reciente arriba.

| Fecha | Tarea | Condición | Entorno | Resultado y evidencia | Pendiente |
| --- | --- | --- | --- | --- | --- |
| 23-12-2026 | T-28 (CI final) | C-10 con 0.3.0 | GitHub Actions, run #66, commit `9b436fc`: https://github.com/PabloVen/claude_dic/actions/runs/51305228831 | En verde en Ubuntu y Windows con Python 3.10–3.13 (el registro no se ha abierto: el número de tests no se ha leído). Etiqueta `Version-0.3.0` (ligera, como las anteriores) sobre `9b436fc`, subida a `origin`. Diff de cierre revisado por el usuario | — |
| 23-12-2026 | T-28 | C-10 y resumen C-1 a C-10 | Windows 11, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.3.0 (MSVC 19.52 y g++ 8.3), ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo); GitHub Actions | Versión 0.3.0 en los tres sitios (commit `3dc1e44`): `True 0.3.0 0.3.0`; 848 tests con `RDIC_REQUIRE_CORE=1`, 0 omitidos; `ctest` 4/4; 0 avisos con `/W4` y con `-Wall -Wextra -Wpedantic`; `ruff` sin avisos; CI, run #65 en verde. Error a propósito (cambiar la versión en uno solo de los tres sitios): detectado en los tres casos. Línea base repetida con `3dc1e44`: los 533 valores de E-1 a E-8 y T-24, exactamente iguales (`validacion_etapa2.md` §15). Ejemplos de código del README ejecutados. **Resumen:** C-1 T-04 y T-05; C-2 T-07 a T-10; C-3 T-11 y T-12; C-4 T-29 y T-19 (0,0051 y 0,00069 px); C-5 T-16 y T-20 (102 y 414 µε; sesgo ≤ 4,7 µε); C-6 T-17 y T-26 (umbral 3,9); C-7 T-22 y T-24 (D-059); C-8 T-21, T-23 y T-24; C-9 T-09, T-14 y T-25; C-10 T-01, T-18 y este cierre | CI del commit de cierre y revisión del diff por el usuario. Pasan a otras etapas: orden 2 en el MEI de deformación (5), POI con holgura nula en el margen (6), tiempos en producción y semillas imposibles en 4504 px (7), no linealidad de las cámaras (8) |
| 23-12-2026 | T-26 | C-6 (definitiva); información para C-4 | Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`; dos DMK 38UX541, imágenes del 22-12-2026 | `validacion/camara_real.py`, commit `907f308`, 410 s; 17 tests nuevos, 845 en total, 0 omitidos. Cámaras 1 y 2: `K` 0,4178 y 0,4134 DN/e⁻, lectura 2,13 y 2,11 e⁻, negro 240, saturación 4094. E-1 con el ruido medido: 0,0052 y 0,0051 px. Speckle real, exposición normal: σ̂ + 2u ≤ 0,0089 px, 100 % de POI válidos, 0 saturados. `k` real 0,068–0,076 (P5–P95, 90 pares); umbral 3,9: 157 pares por encima, σ_u ≤ 0,0171 px. Errores a propósito (12: negro, factor 2, cuantización, percentil, redondeo, pares, orden, series del umbral, válidos, luz, umbral previo, ddof): todos detectados. CI, run #63 en verde | No linealidad por encima de ≈ 2700 DN: su efecto con cambios de luz, sin concluir (etapa 8). Probeta pintada, sesgo real y estéreo: etapas 4 y 10 |
| 13-12-2026 | T-30 | Requisito previo de la T-26; R-D1 y R-D4 | Windows, Python 3.11.9, NumPy 2.4.6, tifffile 2026.3.3, imagecodecs 2026.3.6, pytest con `RDIC_REQUIRE_CORE=1` | `load_camera_tiff` y huella independiente del orden de bytes, commit `ce7df6b`; 29 tests nuevos, 828 en total, 0 omitidos. Fichero real: igual bit a bit a Pillow desplazado 4 bits, con las cifras y la huella de D-064. Sintéticos: big y little-endian, con y sin LZW, exactos y con la misma huella. Huellas anteriores iguales. Errores a propósito (sin desplazar, sin little-endian al leer y en la huella, sin comprobar bits bajos, límite de 12 bit ni páginas): todos detectados. CI, run #61 en verde en los 11 jobs, con `imagecodecs` instalado en Ubuntu y Windows y Python 3.10–3.13 (número de tests sin leer: el registro pide sesión). El test del inventario fallaba con los TIFF de la cámara en `datasets/`: el inventario se limita ahora al DIC Challenge (267 imágenes, igual que antes) | Confirmar la saturación en 4094 con la serie A3 (T-26). Imágenes externas en el `.rdic.h5` (P-5) |
| 13-12-2026 | T-27 | Información para la etapa 7 | Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`; Intel Core i7-11800H (PC de desarrollo) | `validacion/tiempos.py` (E-12) y D-062, commits `0509847`, `3b5cee1` y `070dc25`; 14 tests nuevos. Campaña con `070dc25`, ≈ 15 min. IC-GN: 198 y 295 µs por POI (cúbica, órdenes 1 y 2), 297 y 406 (quíntica). `correlate` con 158 404 POI: 31,5 y 45,3 s, válidos ≥ 99,997 %, RMS ≤ 0,0138 px, pico de 1,26 GiB. IC-GN en 8 hilos, ×6,45. D-062: 4504 px con 15°, semilla a 0,004 px; ≤ 512 px, igual bit a bit; 238 imágenes del DIC Challenge con los mismos POI válidos; E-7 y E-8 repetidas, C-7 y C-8 iguales. Errores a propósito (índice del bloque, un solo vecino, recortes, segundo intento, puntos más lejanos o sin filtrar, signo de la tesela, pico leído antes): todos detectados. pytest: 799 pasados, 0 omitidos. CI: los runs #56 y #57 fallaron en Linux por el test del pico de memoria (el núcleo lo cuenta con un error de 0,0002 GiB); corregido en `5b70577`, run #58 en verde, con 762 pasados, 35 omitidos (datos) y 2 deseleccionados en Ubuntu con 3.11 | PC de producción (i9); coste de descartar semillas imposibles en imágenes grandes (D-062) |
| 12-12-2026 | T-25 | C-9 | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1` | `test_reproducibility.py` y D-060, commit `2b0b986`; 12 tests nuevos. Siete casos de `correlate` guardados y releídos: huellas de arrays, parámetros, entradas y procedencia (sin fecha) iguales en dos procesos y con un hilo; rehechos bit a bit desde el fichero. Huellas de los arrays iguales antes y después del cambio (6 casos). Errores a propósito detectados: `initial_sha256` siempre `None`, huella sin `status`, `core` fijo, ruido sin semilla, `grid_origin` y `tol` mal guardados, azar en la semilla por características. Quitar o cambiar `cv2.setRNGSeed` no se detecta porque no tiene efecto (D-060). pytest: 785 pasados, 0 omitidos. CI (run #53): en verde en los 8 jobs de Python (Ubuntu y Windows, 3.10–3.13), cada máquina contra sí misma; 749 pasados, 35 omitidos (datos) y 1 deseleccionado en Windows con 3.11 | Igualdad entre sistemas (R-D5 no la exige); imágenes grandes o reales |
| 12-12-2026 | T-24 | C-7 y C-8 | Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`; 8 procesos | `validacion/comparacion_codigos.py`, lector de `Results/`, 21 tests nuevos; D-059; `validacion_etapa2.md` §9. Campaña con `f1593e4`, 314 s. Análisis validado con el código A (ruido y sesgo) y la figura 11 (±3 puntos). Las 8 métricas del criterio, dentro del intervalo; 3 mejores que la mediana. Con subset 25, ruido de Sample14 fuera (0,0162 frente a 0,015 px). Errores a propósito (ruido y deformada cambiados, sin convertir el %, ceros de borde, mediana por máximo, repetido, sentido del límite, subset 25, región desplazada): todos detectados. pytest: 773 pasados, 0 omitidos | Deformación con orden 2 (fuera del intervalo con subsets 21 y 29) |
| 11-12-2026 | T-23 | C-8 (parte de T-23) | Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`; 8 procesos | `validacion/challenge_2.py` (E-8), `datos.Estrella` (λ del artículo), 26 tests nuevos en `test_challenge_2.py`; D-058; `validacion_etapa2.md` §8. Campaña con `7b1ecf7`, 677 s. Verdad confirmada con Star 1 y 3 (amplitud a ≤ 0,45 % de la teoría, máximo a ≤ 0,049 px de la fila 250, pendiente ≤ 2,0e-5). ℓ₁₀%: 12 de 12 coherentes con la teoría (≤ 2,3 %; Star 3 y 4 con la referencia, fuera del rango). σ_v 0,0056–0,0075 px; σ_ε 109–529 µε. Errores a propósito (orden del polinomio, sentido del cruce, origen de λ, ruido de la deformada, exponente del MEI, εxx, tolerancia del 10 %): todos detectados. pytest: 752 pasados, 0 omitidos | Comparación con los códigos publicados (T-24) |
| 11-12-2026 | D-057 (tras T-22) | — (corrección de `correlate` con `initial`) | Windows, Python 3.11.9, NumPy 2.4.6, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`; 8 procesos | `dic2d/correlation.py` (`_radio_convergencia`, `_semillas_initial` y el respaldo en `correlate`); 16 tests nuevos en `test_dic2d_api.py`; D-057; `validacion_etapa2.md` §7.6. Antes del código: saltos sintéticos de 6 y 12 px (fallaban: POI falso a 8 px y 0,3 % frente a 84,8 %); en la serie de la muestra 13, POI iguales a los de sin `initial` en cada imagen. Resultado: imágenes 1 y 2 de 0 % a 53 %, sin POI falsos en 1 a 16; con el respaldo, 2,8–0,9 % en 21 a 26 (0 % sin `initial`). C-7 y el resto del Challenge 1.0 sin cambios (campaña con `9514880`, 638 s). Desviación aprobada por el usuario tras la campaña con `cf09e49`: el respaldo (sin él, la regla de mayoría dejaba la soldadura en 0 % desde la imagen 21). Errores a propósito (sin radio, sin mayoría, umbral al revés, mitad exacta, sin respaldo, respaldo siempre): todos detectados. pytest: 726 pasados, 0 omitidos. CI #46 y #47 en verde (702 pasados, 23 omitidos, 1 deseleccionado por job) | Correlación incremental de la serie (etapa 6) |
| 11-12-2026 | T-22 | C-7 (parte de T-22) | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, OpenCV 5.1.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H, 8 procesos | `validacion/challenge_1.py` (E-7), `src/tests/test_challenge_1.py` (22; 4 con el marcador `data`), `validacion/datos.py` (ROI fija de la Sample16), `validacion/linea_base_etapa2.json` (E-7); D-056; `validacion_etapa2.md` §7. Campaña con el commit `881306e` sin cambios, 586 s (583 de ellos en la serie de la muestra 13): todo el Challenge 1.0 con la configuración de referencia, sin opciones por conjunto; 14 y 15 también con la de las pautas (paso 5); 2 y 4 también con subsets de 41 y 61. C-7: R-U1 (σ̂ + 2u) 0,0052, 0,0028 y 0,0032 px; R-U3 (máx. \|b\| + 2u) 0,0047, 0,0041 y 0,0087 px; 100 % de válidos sobre los observables (muestras 3, 6 y 16). Todos los conjuntos con verdad que cumplen R-S5 dan 100 % de válidos; las muestras 2 y 4 (MIG/σ 0,95 y 0,34) dan 0,03 % y 24 %. Desviaciones aprobadas por el usuario: la ROI y el ruido del primer paso en la 16 y las muestras 2 y 4 como defecto propio (antes del plan); u(b) con la σ de ruido del conjunto (tras la campaña de prueba, en la que la 16 daba 0,0102). Errores a propósito (exponente de N_ind, signo de la verdad, ROI desplazada, umbral de validez, ddof de la 14, primer paso de la 16, filas cada 10 px y σ propia en u(b)): todos hacen fallar algún test. pytest completo: 710 pasados, 0 omitidos; `ruff` sin avisos. CI #44 (`881306e`): 686 pasados, 23 omitidos (datos) y 1 deseleccionado por job. El mensaje del primer commit dice «16 sin datos; 6 con data»: son 18 y 4 | `correlate` con `initial` y saltos de más de 4,5 px (Sample13, §7.6; afecta a la API); C-7, parte de T-24 (comparación con los códigos publicados) |
| 11-12-2026 | T-21 | C-8 (primera parte) | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H, 8 procesos | `validacion/resolucion.py` (E-6), `src/tests/test_resolucion.py` (30), `validacion/movimiento_rigido.py` (`observables` con `holgura` opcional), `validacion/linea_base_etapa2.json` (E-6); D-055; `validacion_etapa2.md` §6. Campaña con el commit `caa237b` sin cambios, 408 s: 10 patrones sin ruido de 512 × 160 px, `Sinusoidal` transversal de 0,1 px, λ = 10–150 px, subsets 15, 21, 25, 31 y 41, órdenes 1 y 2, paso 4. Criterio: \|Δ\| + 2u ≤ 0,0168 (L 15, orden 1, λ 25) frente a 0,03 en los 56 casos con λ ≥ 1,5·L; desfase ≤ 0,0034; válidos observables ≥ 99,97 %. Teoría (proyección sobre la forma) comprobada con la fórmula cerrada y con Savitzky-Golay a 1e-12. Información: con ruido (subset 25) 0,0115 y 0,0082; longitudinal 0,0185 y 0,0034; ℓ₁₀% ≈ 4·L (orden 1) y ≈ 1,29·L (orden 2); ganancia de +0,002 a +0,003 en λ = 150 sin ruido. Desviación aprobada por el usuario: la primera campaña (commit `b74daa8`) daba «no cumple» con subset 21 solo por la fracción de POI válidos sobre todos (96 %), por POI de la rejilla con holgura nula en el margen; se cuentan sobre los observables (D-055). Errores a propósito (normalización de la teoría, fase del ajuste, umbral 1,5·L, signo de la desviación y fracción sobre todos los POI): todos hacen fallar algún test (26 la normalización y 1 la fracción sobre todos; los otros tres, detenidos en el primer fallo con `-x`). pytest completo: 688 pasados, 0 omitidos; `ruff` sin avisos | Holgura nula de la rejilla en el margen (`make_grid`, afecta a la API); C-8, segunda parte (T-23, T-24) |
| 11-12-2026 | T-17 | C-6 (provisional) | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/quality.py` (`mig`, `mig_12bit`), `validacion/mig_umbral.py`; `src/tests/test_quality.py` (27) y `test_mig_umbral.py` (8, uno `data`); D-052; `validacion_etapa2.md` §12. Criterio 1: rampas de 0,7, 3, 25,5 (oblicua) y −3 DN/px, con y sin ROI: `MIG = |g|` a ≤ 1e-9. Criterio 2: igual al doble bucle de la ec. 5 a ≤ 1e-12 (7 × 9 px y ROI irregular de 20 × 24); ROI rectangular = recorte; escalón en el borde de la ROI y fuera: mismo valor bit a bit. Criterio 3: `mig(a·f + b) = |a|·mig(f)` a 1e-12; cuatro tipos con los mismos valores, iguales; `mig_12bit` 4095/255. Criterio 4: 10 casos de `mig` y 5 de `mig_12bit` → `TypeError` o `ValueError`. Criterio 5: campaña rápida (192 px, patrón de referencia, 3 ruidos): `k` 0,062–0,074, reproducible, JSON y tabla; Sample6 con datos: `k` 0,051. Criterio 6 (E-9 completa, 324 pares, 100 s): `k` de los 54 conformes 0,070 (P5–P95 0,063–0,077), `k₀ = 0,057`; 7 px hasta 0,20; umbral provisional `MIG/σ_ruido ≥ 3,9` (110 DN/px, cámara por defecto) y 7,7 (219 DN/px) para 0,01 px; Challenge: 6 de 7 pares estáticos en la banda (Sample6 por debajo), Sample16 no comparable (σ_u sistemático, crece con el desplazamiento). Criterio 7: sin el `/2`, `|f_x| + |f_y|`, borde envuelto con `np.roll`, ROI sin erosionar y `mig_12bit` con 4096/256: fallan 7, 3, 7, 4 y 2 tests. pytest completo: 613 pasados, 0 omitidos; `ruff` sin avisos | Umbral definitivo con imágenes reales (T-26); `k` con otros subsets (T-19); CI vista en T-18 (run #30 en verde) |
| 11-12-2026 | T-18 | C-10 (parcial) | Windows, Python 3.11.9, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; CI de GitHub Actions vista en el navegador | `src/tests/test_dic2d_regression.py` (7); `ci.yml` con `actions/checkout@v5` y `actions/setup-python@v6` (Node.js 24). Criterio 1, traslación (0,37; −0,62) sin ruido, 128 px: todos con estado 0, media (+0,0003; +0,0003) px, máx. 0,0008. Criterio 2, afín con rotación de 3°, 160 px: RMS 0,0075 px, máx. 0,017; `p[2:6]` − H ≤ 9e-5. Criterio 3, cuadrática de orden 2, 160 px: RMS 0,0135 px, máx. 0,036. Criterio 4, estático, 128 px: σ (0,0057; 0,0046) px, media ≤ 0,0005. Criterio 5, corona de radios 30 y 85 px, 192 px: 280 POI con estado 0, 81 con estado 6, RMS 0,0070 px, semillas en la corona. Criterio 6: 2,7 s en local; en la CI, paso «Tests» de 3 min 4 s en Windows con 3.10 frente a 2 min 53 s en Windows con 3.11 del run #30 (≈ +11 s; ninguno `slow`). Criterio 7: run #31 (`62e54fe`) en verde en los 11 jobs, 600 pasan, 19 omitidos (datos) y 1 deseleccionado por job, sin el aviso de Node.js 20; los runs #14 a #30 (T-09 a T-17), también en verde. Criterio 8: `Δp` con el signo invertido en `cpp/src/icgn.cpp` y recompilado: fallan 5 de 7 (pasan los dos de reproducibilidad); ROI ignorada en la rejilla: falla 1; `uint16` reescalado: no lo ve la regresión (sí `test_dic2d_api.py`, 1 fallo). pytest completo: 620 pasados, 0 omitidos; `ruff` sin avisos | Job aparte para `slow` no hace falta |
| 11-12-2026 | T-29 | C-4 y C-5 (requisito previo, A-8) | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H | `validacion/error_generador.py` (E-14), `src/tests/test_error_generador.py` (11); `validacion_etapa2.md` §4.1. Desviación aprobada por el usuario antes del código: 4504 px extrapolado, no renderizado (pico ≈ 7,7 GiB frente a ≈ 6,7 GB libres). Criterio 1 (E-14, 3 patrones, 256 px, 42 traslaciones y 2 afines, 750 s): ss 5 − ss 15 ≤ 1,5e-6 px en las medias de `u` y `v`, ≤ 0,14 µε con `p[2:6]` y ≤ 0,007 µε con el ajuste de plano; por POI ≤ 1,5e-5 px y 3,2 µε; ss 9 − ss 15, unas 5 veces menos. Cumple. Criterio 2: cuantización a 12 bit sin ruido, sesgo ≤ 1,7e-5 px; σ entre POI 2,3e-4 → 2,4e-4 px. Criterio 3: `test_render.py` (D-014) pasa. Criterio 4: `render_image` con 512, 1024 y 2048 px en 1,2, 5,0 y 21,5 s y 0,10, 0,40 y 1,59 GiB; lineal (R² 0,9998 y 1,0000); 4504 px extrapolado ≈ 105 s y ≈ 7,7 GiB. Criterio 5: 11 tests (antisimetría de la curva ≤ 5e-5 px, `b(0)` y `b(1)` ≤ 1e-6, afín dentro de 50 µε, diferencias fabricadas, `uint16`, ajuste exacto, reproducible bit a bit, sin NaN). Criterio 6: comparar ss base consigo mismo, `+s` en el sesgo, no restar `H` y no cuantizar: fallan 1, 2, 1 y 2 tests. pytest completo: 631 pasados, 0 omitidos; `ruff` sin avisos | Render real de 4504 px (por bandas o en producción, si T-27 lo necesita); sesgo de `p[2:6]` de hasta 15 µε con 5 % y 10° (información para T-20) |
| 11-12-2026 | T-20 | C-5 | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H, 8 procesos | `validacion/deformacion.py`, `src/tests/test_deformacion.py` (13), `validacion/linea_base_etapa2.json` (E-3 a E-5); D-054 (decidida por el usuario antes del código); `validacion_etapa2.md` §5. Campaña con el commit `965419b` sin cambios, 312 s. Criterio 1 (E-3, 20 pares de E-1): σ̂ + 2u = 102 µε con VSG 73 (≤ 200) y 414 µε con VSG 37 (≤ 500) en εxx, εyy y εxy; γ 139 y 569 µε; objetivos (100 y 300) no alcanzados; 2,2 y 1,9 veces la fórmula de la Etapa 0. Criterio 2 (E-4, 35 casos × 2 órdenes, 10 patrones de 512 px): máx. |b̂| + 2u = 4,7 µε en H y 0,00049 px en u, v; POI observables válidos ≥ 99,86 %. Criterio 3 (E-5, k = 1e-5 a 1e-3, 256 px): el orden 2 cumple (≤ 0,00071 px, ≤ 16,9 µε) con ruido y sin él; segundas derivadas a ≤ 0,5 % sin ruido. Criterio 4: VSG 73 y 37 en cada fila. Criterio 5: convergencia del 100 % hasta el 20 % (isótropo y anisótropo, órdenes 1 y 2); el orden 1 con k = 1e-3 da 0,0124 px (teoría 0,0130) y no cumple; σ de H por POI 99 µε (orden 1) y 134 (orden 2). Criterio 6: línea base con E-3 a E-5; E-1 y E-2 sin cambios (comprobado). Criterio 7: 13 tests (componentes, fórmula, umbral de convergencia, teoría, criterio tensorial, regla de D-035, pares de E-1 bit a bit, afín sin ruido, E-5, convergencia, campaña rápida, 1 y 2 procesos, línea base). Criterio 8: γ en el criterio, sin restar la H verdadera, signo de la verdad en E-5, umbral de 90 % y línea base sobrescrita: falla 1 test en cada caso. pytest completo: 658 pasados, 0 omitidos; `ruff` sin avisos | Imágenes reales (T-26); aviso de `nanmean` con k = 1e-3 (POI fuera de la imagen; cosmético) |
| 11-12-2026 | T-19 | C-4 | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H, 8 procesos | `validacion/ruido_sesgo.py`, `src/tests/test_ruido_sesgo.py` (14), `validacion/linea_base_etapa2.json`; D-053; `validacion_etapa2.md` §4.2 y §4.3. Campaña con el commit `fc401ea` sin cambios, 1038 s. Criterio 1 (E-1, 20 pares de 512 px): σ̂_u 0,00503 y σ̂_v 0,00500 px, u(σ̂) 3,1e-5, σ̂ + 2u = 0,0051 ≤ 0,02 (y ≤ 0,01). Criterio 2 (E-2, 10 patrones de 512 px, x e y, con ruido y sin él): máx. |b̂| + 2u = 0,00069 px ≤ 0,01 (y ≤ 0,005), cruzada ≤ 0,00036; 100 % de POI válidos. Criterio 3: σ_u 0,005 < 0,011, sin aviso A-7. Criterio 4: la cúbica cumple R-U3 con motas de 3, 4 y 5 px (sin ruido 0,00096, 0,00040 y 0,00019 px; con ruido ≤ 0,0014); subset 25 cumple; D-053 sin cambios de API. Criterio 5: ruido ×0,5 y ×2 → σ 0,0025 y 0,0102; motas de 3 y 5 px → 0,0040 y 0,0064; subsets 21, 31 y 41 → 0,0062, 0,0039 y 0,0029 (≈ 1/N); `sigma_formal`/σ 0,96–1,01; matriz de 66 configuraciones, todas ≤ 0,0021 px; σ > 0,02 px en 7 (subset 15 con motas de 5 px u orden 2; subset 21 con orden 2 y motas de 5 px). Subset 21: 3,1 % de POI con estado 3 en el borde de la rejilla (justo en el margen de D-041). Criterio 6: línea base con E-1 y E-2, semilla 2019 y commit `fc401ea`; un test comprueba que conserva otras claves. Criterio 7: 14 tests (D-035 con números fabricados y en la frontera, par estático, traslación sin ruido, signo de s, agregación, elección, campaña rápida, 1 y 2 procesos bit a bit, tabla, línea base). Criterio 8: media aritmética, u sin √N, `+s`, la misma semilla en el par y la línea base sobrescrita: fallan 1, 1, 3, 3 y 1 tests. pytest completo: 645 pasados, 0 omitidos; `ruff` sin avisos | Imágenes reales (T-26); margen de la rejilla con subset 21 (observación, sin cambio) |
| 11-12-2026 | T-16 | C-5 (gradiente) | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/strain.py`; `src/tests/test_strain2d.py` (33 tests); D-051. Criterio 1: campos afines con órdenes 1 y 2, pasos 8 y 4, ventanas 3, 5 y 7 y origen (30, 41): `H` y los tres tensores iguales a los verdaderos a ≤ 1e-12; componentes no traspuestas; con un campo cuadrático la pendiente es la derivada en el POI central (1e-12). Criterio 2: ruido blanco de 0,01 px, 10⁴ ventanas independientes: σ 88,4–89,7 µε (teoría 89,3) con paso 8 y ventana 7, y 345,8–357,8 µε (353,6) con paso 4 y ventana 5, todas a ±3 %; media ≤ 4σ/√N. Criterio 3: VSG 73 y 37 px; 5,475 mm con 0,075 mm/px; `None` sin escala. Criterio 4: un POI con `status` 5 (con `p` `NaN` y finito) anula exactamente sus 25 ventanas; bordes `NaN`; `valid` = `isfinite(H)`. Criterio 5: `correlate` en 256 × 256 px, afín de 1 % y −0,33 %, ventana 7: sesgo −26,4, 5,4, 5,0 y 10,9 µε; σ 89,2, 93,6, 101,6 y 96,1 µε (≤ 100 y ≤ 200). Criterio 6: 7 `n_w`, 4 `scale`, `result` de otro tipo y 4 rejillas irregulares → `ValueError` o `TypeError`. Criterio 7: `H` traspuesto, ventana desplazada un POI, sin enmascarar por `status`, denominador sin el paso y VSG sin el `− 1`: fallan 9, 4, 1, 13 y 3 tests. pytest completo: 578 pasados, 0 omitidos; `ruff` sin avisos | Ruido y sesgo de deformación en campaña (E-3 a E-5, T-20); CI sin ver |
| 11-12-2026 | T-15 | C-3, C-9 (API) | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, OpenCV 5.1.0, h5py 3.16.0, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/correlation.py` (`correlate`, `Dic2DResult`, `vsg`); `src/tests/test_dic2d_api.py` (46 tests); D-050. Criterio 1 (192 × 192 px, ruido por defecto, 361 POI): traslación (2,3; −1,7) px y afín (1 %, −0,4 %, 0,2 % más la traslación), órdenes 1 y 2: 100 % estado 0; RMS de `(u, v)` 0,0070 y 0,0072 px con orden 1 (máximo 0,0201 y 0,0177) y 0,0135 y 0,0141 px con orden 2 (máximo 0,0337 y 0,0360). Criterio 2: serie de 5 estados afines crecientes (hasta 5 % y 7,5 px): con `initial` = resultado anterior, mismo `status` y ‖s·Δp‖ ≤ 1e-4; con un tercio de los POI del `initial` no convergidos y uno de cada 7 desplazado 11 px, todos se alcanzan y el resultado es el mismo. Criterio 3: `vsg` 73 y 37. Criterio 4: `uint8`, `uint16`, `float32` y `float64` con los mismos valores: idénticos bit a bit. Criterio 5: ROI de dos bandas con una semilla dada en cada una (al POI más cercano, empate al menor índice) → sin semillas automáticas; con una sola, la otra banda recibe una automática. Criterio 6: `to_project`/`from_project` de orden 2, con y sin ROI: arrays iguales, `parameters` e `inputs` iguales, y el leído sirve de `initial`. Criterio 7: dos llamadas idénticas bit a bit; con `HAVE_CORE = False` (referencia NumPy), también con `initial`, mismo `status` y ‖s·Δp‖ ≤ 1e-3. Criterio 8: 24 argumentos inválidos de `correlate` y 6 de `vsg` (`TypeError` o `ValueError`) y `SeedError` en una semilla sin textura. Criterio 9: `initial` sin filtrar los aceptados, semilla al POI más lejano, `uint8` reescalado, `grid_origin` = ancla, `vsg` sin el `− 1`: fallan 1, 3, 1, 3 y 1 tests. 0,07 s por par de 192 × 192 px. pytest completo: 545 pasados, 0 omitidos; `ruff` sin avisos | Valores por defecto definitivos (T-19); imágenes grandes y ROI no rectangulares con movimiento grande; CI sin ver |
| 11-12-2026 | T-14 | C-9 (formato 0.2) | Windows, Python 3.11.9, NumPy 2.4.6, h5py 3.16.0 (HDF5 2.0.0), pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `io/project.py`, `io/images.py` (`image_sha256`); `src/tests/test_io_dic2d.py` (47 tests); `formato_proyecto.md` 0.2; D-049. Criterio 1: ida y vuelta de orden 1 y 2, con y sin `roi`, con `NaN` donde `status ≠ 0`: arrays iguales (`np.array_equal`) y con su tipo (`float64`, `int16`, `uint8`, `bool`), tras cerrar y reabrir; `parameters` (también con claves extra), `inputs` y `grid_shape` iguales; datasets con gzip y shuffle. Patrón: arrays iguales e imagen con ruido renderizada desde el patrón leído idéntica; 10⁵ motas, iguales. Criterio 2: un fichero `"0.1"` admite un resultado y un patrón y conserva `"0.1"`, sus imágenes y su verdad; los nuevos son `"0.2"`; `"1.0"` se rechaza. Criterios 3 y 4: 29 entradas inválidas (cada clave obligatoria ausente, `None`, `order`, ancho de `p`, no serializable, formas, rejilla, origen, `grid_shape`, `iterations` negativa, no entera o > int16, `status` 8, `roi`, `inputs` incompletos, huella mal formada, índice inexistente, huella distinta) → `ValueError` y el fichero igual, también tras reabrir; fallo simulado de HDF5 en el cuarto dataset → sin grupo; fallo al sobrescribir el patrón → se conserva el anterior; `new_result` no serializable → sin grupo. Criterio 5: la huella distingue forma y tipo y `frame_sha256` coincide. Criterio 6: `test_io.py`, `test_project_synthetic.py` (versión esperada `"0.2"`) y `test_reproducibility.py` pasan. Criterio 7: `status` como `int8`, sin comprobar las huellas, grupo parcial sin borrar, `overwrite` que borra antes de escribir y `format_version` sobrescrito: fallan 4, 1, 1, 1 y 1 tests. Encontrados y corregidos dos fallos previos (grupo vacío en `new_result`, `KeyError` en `open` con versión mayor distinta). pytest completo: 499 pasados, 0 omitidos; `ruff` sin avisos | `Dic2DResult.to_project` (T-15); imagen de 4504 × 4504 px (T-16, opcional); otras versiones de h5py; CI sin ver |
| 11-12-2026 | T-13 | C-5, C-9 (generador) | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `synthetic/deformation.py` (`Quadratic`, `max_stretch(domain)`), `speckle.py` (`from_dict`), `render.py`; `src/tests/test_quadratic.py` (42 tests); D-048. Criterio 1: `grad` y `hess` = diferencias centrales (h = 1e-5) a < 1e-7, sola, sumada a una sinusoide y solo de primer orden; `hess` simétrica. Criterio 2: `inverse ∘ forward` = identidad a ≤ 1e-10 px en 300 × 300 px. Criterio 3: `describe` ida y vuelta, también por JSON: mismo `describe` y desplazamiento bit a bit. Criterio 4: `params_from_deformation(q, *center, order=2)` = `p` con `np.array_equal`; en otros puntos = `transfer_params` (T-12) a 1e-12 y `displacement_ref` reproduce el campo a 1e-12. Criterio 5: `from_dict(to_dict(p))` por listas, arrays y JSON: arrays `float64` iguales e imagen con ruido idéntica (`np.array_equal`); `float32` pasa a `float64`; no comparte memoria. Criterio 6: render de una cuadrática solo de primer orden = la `Affine` equivalente a ≤ 1e-9; con segundo orden, = el patrón evaluado en la posición de referencia a 1e-12 (sin desenfoque); `max_stretch(domain)` = máximo en una malla de 301 × 301 (en una esquina). Criterio 7: 5 casos de `Quadratic` y 9 de `from_dict` → `ValueError`. Criterio 8: sin el ½ en `uxx`, `uxy` en la componente equivocada de `hess`, `max_stretch` en el centro, `from_dict` sin copiar `amplitudes`, `sigmas` en `float32`: fallan 6, 8, 1, 1 y 4 tests. pytest completo: 452 pasados, 0 omitidos; `ruff` sin avisos | Lectura del patrón desde `.rdic.h5` (T-14); cuadráticas en campañas (T-20); CI sin ver |
| 10-12-2026 | T-12 | C-3 (propagación y E-13) | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, OpenCV 5.1.0, núcleo C++ 0.2.0 (MSVC 19.52 y g++ 8.3), pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/propagation.py`, `rdic/propagation.hpp`, `_core.propagate`; `src/tests/test_propagation.py` (26 tests), `cpp/tests/test_propagation.cpp`, `validacion/movimiento_rigido.py` y `src/tests/test_movimiento_rigido.py` (7 tests); D-047. Criterio 1: C++ = referencia en tres escenas de 192 × 192 px (afín orden 1, afín + sinusoide orden 2, ROI con dos componentes y agujero): mismos estados e iteraciones, ‖s·Δp‖ ≤ 9e-15, ZNSSD rel ≤ 1e-12. Criterio 2: ROI conexa afín, órdenes 1 y 2, referencia y C++: 100 % estado 0 a ≤ 0,1 px. Criterio 3: U y barra con agujero: con una semilla, estado 0 en la U entera y 6 con `NaN` en lo demás; con `auto_seeds`, todo. Criterio 4 (384 × 384 px): +10°, −10° y −10° con (40; −30) px: 1713/1713, 1713/1713 y 1502/1502 POI observables válidos, 0 falsos. Criterio 5: salto de 5 px: los POI lejanos, 100 % a ≤ 0,1 px; los 57 que cruzan, 52 con estado 0 y 5 con estado 1, error hasta 2,84 px y ZNSSD 0,029–0,25 (mediana lejos 0,0017). Criterio 6: doble ejecución, semillas permutadas y dos procesos, idénticos bit a bit. Criterio 7: límites de la rejilla (cúbica 18, quíntica 22 con subset 25), `grid_origin`, ROI por el centro, argumentos; `transfer_params` = `displacement_ref` a 1e-12 y C++ = Python. Criterio 8: `ctest` 4/4, 0 avisos con MSVC `/W4` y g++ 8.3. Criterio 9 (E-13, 512 × 512 px, 50 realizaciones al azar + 14 extremos): **64/64 semillas correctas** (59 FFT, 5 características) y **172 856 / 172 857 POI observables válidos (99,9994 %)**, mínimo por realización 99,946 %, 0 falsos; 3,4 min. Criterio 10: montículo de máximos, transferencia sin derivadas, Δ con el signo cambiado, sin comprobar la ROI y umbral de ZNCC ignorado, en Python (fallan 3, 6, 3, 2 y 1 tests) y en C++ (3, 6, 5, 2 y 1 de pytest; `ctest` detecta tres de los cinco). pytest completo: 410 pasados, 0 omitidos; `ruff` sin avisos | API de la correlación completa (T-15); `max_tries` provisional; ROI no rectangulares con movimiento grande; CI sin ver |
| 10-12-2026 | T-11 | C-3 (estimación inicial) | Windows, Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, OpenCV 5.1.0 (`opencv-python-headless`), núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/initial.py` y `src/tests/test_initial.py` (37 tests); D-046. Criterio 1: ZNCC por FFT = búsqueda exhaustiva con `zncc_ref` (plantilla 21 × 21 y ±5 px; también 15 × 21 en 27 × 29, `uint16` y +60 000 de nivel medio): mismo máximo, |Δ| ≤ 1e-10 (prototipo: 9e-16). Criterio 2 (512 × 512 px, speckle de 4 px, cámara por defecto): traslaciones (3,4; −2,7), (35,5; 12,2) y (120,3; −80,1) px con órdenes 1 y 2, por `estimate_seed` (elige FFT) y por cada método: error de la estimación ≤ 0,032 px (FFT) y ≤ 0,0063 px (características), frente a 2,25 / 1,75 px; IC-GN a ≤ 0,1 px de la verdad. Criterio 3: rotaciones de 2°, 5°, 10° y −10°, solas y con 50 px de traslación, semilla fuera del centro: características ≤ 0,066 px y derivadas ≤ 6e-5; IC-GN convergido. Elección automática con búsqueda FFT de 30 px y traslación de (45; −20) px: pasa a características y converge. Criterio 4: 50 realizaciones de 256 × 256 px (traslación de hasta ¼ del campo por eje, rotación en ±10°, solas y combinadas): **50/50 correctas** (todas por FFT; razón de máximos ≥ 1,27), 31 s. Criterio 5: imagen constante, ruido sin textura, ruido frente a speckle y speckle sin relación → `SeedError`. Criterio 6: misma afín y misma semilla en dos llamadas, en dos procesos y con 1 hilo o todos. Errores introducidos (signo de `u` en la FFT, medio píxel en el recorte de SIFT, afín traspuesta, sin normalización local, signo del refinamiento parabólico): fallan 14, 14, 10, 5 y 6 tests; los dos que no detectaban los criterios del plan (cotas de 2,25 px) se detectan con las cotas de diagnóstico añadidas. Razón de máximos de 1,21 a 1,58 en los casos válidos (mínimo con 10°) y 1,07 sin relación: margen estrecho sobre el umbral 1,2, cubierto por la comprobación con el IC-GN (D-046). pytest completo: 377 pasados, 0 omitidos; `ruff` sin avisos | E-13 con propagación (T-12); umbrales provisionales (T-19/T-22); CI con OpenCV sin ver |
| 10-12-2026 | T-10 | C-2 (parada y radio) | Windows, Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0 (MSVC 19.52); Intel Core i7-11800H (PC de desarrollo) | `validacion/convergencia.py` (commit `d7ec54c`), `--tol 1e-4`, 797 s; 512 × 512 px con ruido, speckle de 4 px, 2 patrones, 64 condiciones de `tol` (subsets 15–31, órdenes 1–2, B-spline 3 y 5, dos estados) y radio con la cúbica. Regla escrita → `tol = 1e-2` (efecto 2,2e-4 px), pero el RMS de las derivadas (1,6e-4) supera el aviso de 1e-5 → **`tol = 1e-4`** (efecto 2,2e-6 px; derivadas RMS 1,6e-6; aceptado por el usuario). p99,9 de iteraciones 17 → **`max_iter = 35`** (antes 20). Radio en traslación (≥ 99 %): 3,5 / 4,0 / 4,5 / 5,0 px (orden 1) y 2,0 / 3,0 / 3,5 / 4,0 px (orden 2) para subsets 15 / 21 / 25 / 31; rotación ≥ 10° en todos. Convergencias falsas dentro del radio ≤ 0,6 %; a 8 px, hasta 34 %. Reproducibilidad: `--rapido` dos veces → JSON idéntico. D-045. pytest completo: 340 pasados, 0 omitidos; `ctest` 3/3 y 0 avisos con MSVC y g++ 8.3 | Precisión de T-11: ≤ 2,25 px (subset 25, orden 1); motas de 3 y 5 px en T-19 |
| 10-12-2026 | T-09 | C-2 (C++), C-9 (independencia del lote) | Windows: MSVC 19.52 (VS 2026) con CMake 4.3.1, `/W4 /fp:precise`; g++ 8.3 (MinGW) con `-Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off`; Python 3.11.9, NumPy 2.4.6, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `rdic/shape.hpp`, `rdic/icgn.hpp` (`icgn`, `icgn_batch`, `icgn_check`), `_core.icgn_batch` y `_core.shape_*` (commit `ff44daf`); en la referencia, `tol ≥ 0` y `nan_on_failure` para poder comparar con iteraciones fijas (con estado 1, `p` era `NaN`). Criterio 1 (`tol = 0`, `max_iter = 5`; 200 POI de speckle de 4 px con ruido, afín + traslación, y 4 POI de la imagen analítica; órdenes 1 y 2, grados 3 y 5): estados e iteraciones iguales, ‖s·Δp‖∞ ≤ 1,3e-14 (pedido 1e-10), ZNSSD con rel ≤ 2,6e-14 con ruido; sin ruido, la ZNSSD casi nula pierde dígitos por cancelación (rel hasta 1,6e-8, abs ≤ 1,2e-18) → D-044. Criterio 2: estados e iteraciones iguales (diferencia 0) y ‖s·Δp‖ ≤ 1,3e-14. Criterio 3: lote permutado y partido idéntico bit a bit (pytest y `ctest`). Criterio 4: dos hilos = secuencial, bit a bit. Criterio 5: `ctest` 3/3, 0 avisos con MSVC y g++. Shape C++ = referencia (≤ 1e-14·M en px en el borde del subset). Errores introducidos en C++ (signo de `Δp`, sin proyección, umbral del pivote, ½ de `warp_matrix`): fallan 26/10, 1/9, 2/1 (ctest/pytest) y 1/6; el del pivote no lo detectaba ningún test hasta añadir franjas con una perturbación de 1e-5 DN (con franjas puras el pivote es 0 o negativo y lo detecta el NaN). Tiempo por POI (un hilo, subset 25, valores por defecto, ≈ 4 iteraciones): C++ 0,21 / 0,30 ms (cúbica, órdenes 1 / 2) y 0,31 / 0,42 ms (quíntica); referencia 14–25 veces más lenta. pytest completo: 325 pasados, 0 omitidos | Valores por defecto y radio de convergencia (T-10); Linux/GCC 15 en la CI |
| 10-12-2026 | T-08 | C-2 (referencia NumPy); casilla «Criterio ZNSSD» | Windows: Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/icgn.py` (`icgn_ref`, `IcgnResult`, `fagn_ref` como oráculo; commit `f90a8f9`) y `src/tests/test_icgn.py` (57 tests). Prototipo previo: el jacobiano de A.3 converge de forma lineal y el escalado de Jacobi no detecta franjas verticales → D-043. Imagen analítica (6 cosenos, periodos 16–40 px), cúbica, valores por defecto, inicio a 0,5 px: orden 1, error ≤ 7,1e-6 px y ≤ 5,2e-6 px/px; orden 2 con cuadrática, ≤ 3,0e-5 px, ≤ 6,0e-6 px/px y ≤ 8,7e-7 px/px² (quíntica: ≤ 1,1e-7 px); igual con el POI (100,5; 80,25); 3–4 iteraciones, ≤ 6 hasta 1e-8 px. IC-GN − FA-GN ≤ 8,5e-8 px y ≤ 4,9e-9 px/px. Invarianza `2,5·g + 300` ≤ 1e-9. ZNSSD = `core.znssd_ref` (1e-12). Estados 2, 3, 4, 1 y 7 (este, con `p0` no finito y con cosenos de 60–110 px trasladados 30 px; con 20 px converge a la verdad). Simetría (speckle de 4 px, sin ruido, 169 POI, traslación (0,37; −0,21)): media de `u(A→B) + u(B→A)` −5,3e-5 px (cúbica) y −8,3e-6 px (quíntica). Errores introducidos a propósito (signo de `Δp`, `Δx`↔`Δy` en `J`, +0,5 px en el subset, sin proyección): fallan 34, 33, 2 y 10 tests. pytest completo: 301 pasados, 0 omitidos | C++ (T-09); valores por defecto (T-10); ruido real |
| 10-12-2026 | T-07 | C-2 (referencia NumPy) | Windows: Python 3.11.9, NumPy 2.4.6, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `dic2d/shape.py` (`n_params`, `displacement_ref`, `warp_matrix_ref`, `params_from_matrix_ref`, `compose_inverse_update_ref`, `params_from_deformation`) y `Deformation.hess` en el generador (commit `7a31a5d`). `src/tests/test_shape.py`: 35 tests. Criterios 1–3 y 5 como estaban: identidad; `Affine.from_strain` con `ground_truth` (1e-12); primer orden exacto (≤ 1e-12 px, 41 × 41 px); `uxx = a` da `½ a Δx²`. Criterio 4 afinado con D-042 (el escrito era imposible): exacta con `dp` de primer orden; ×100 al dividir `p` y `dp`; ×9,9 al dividir solo `dp`; 2,6e-5 px con valores típicos. Errores introducidos a propósito (sin ½, signo en la 6 × 6, composición invertida, `H` traspuesta): fallan 5, 1, 9 y 5 tests. pytest completo: 244 pasados, 0 omitidos | Uso en el IC-GN (T-08) y versión C++ (T-09) |
| 10-12-2026 | T-06 | C-1 (diagnóstico) | Windows: Python 3.11.9, NumPy 2.4.6, núcleo C++ 0.2.0, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (PC de desarrollo) | `validacion/error_interpolacion.py` (commit `eb79ab0`) y `src/tests/test_error_interpolacion.py` (18 tests; con el signo de la traslación cambiado fallan 5). Campaña completa en 702 s, semilla 2026, 256 × 256 px, 5 patrones por diámetro, sin ruido; dos ejecuciones con la misma semilla dan resultados idénticos. RMS relativo al rango con s = 0,5 px: cúbica 1,17e-3 / 4,4e-4 / 1,9e-4 y quíntica 5,5e-4 / 1,4e-4 / 3,8e-5 con motas de 3 / 4 / 5 px; con s = 0 y 1, ≈ 1e-16. Con `supersample` 15 las curvas cambian ≤ 1,3 %. Borde en espejo: exceso ≤ 10 % del error interior a 4–6 px (cúbica) y 8–10 px (quíntica); 40 veces el interior en el píxel del borde. Tabla y figuras en `validacion_etapa2.md` §2. pytest completo: 209 pasados, 0 omitidos | D-041 aceptada (margen al borde: 6 px cúbica, 10 px quíntica); aplicarla en T-08/T-09 y T-12. Interpolante por defecto: T-19 |
| 10-12-2026 | T-05 (CI) | C-1, C-9 | GitHub Actions: Ubuntu 26.04 (GCC 15.2) y Windows, Python 3.10–3.13 | CI #13 (`88d21ee`) en rojo solo en Linux: `value()` y `value_grad()` diferían en 1 ulp por la contracción en FMA de GCC (D-040); la comparación con la referencia pasaba. Corrección: `-ffp-contract=off` en GCC y Clang (`8d8e636`) y diagnóstico de la arquitectura de destino en la CI. CI #14 (commit `8d8e636`) en verde: el diagnóstico confirma que el GCC 15.2 de Ubuntu 26.04 apunta por defecto a `-march=x86-64-v3` (define `__FMA__` y `__AVX2__`); con `-ffp-contract=off`, `ctest` 2/2 en Ubuntu y Windows y pytest con 172 pasados, 18 omitidos (marcador `data`, sin datos en la CI) y 1 deseleccionado (`slow`) en los 8 jobs (Python 3.10–3.13). En local, g++ 8.3 con `-mfma` genera 87 FMA en `bspline.cpp` y ninguna con `-ffp-contract=off`. | — |
| 10-12-2026 | T-05 | C-1 (C++) | Windows: MSVC 19.52 (VS 2026) con CMake 4.3.1, `/W4 /fp:precise`; g++ 8.3 (Strawberry/MinGW) con `-Wall -Wextra -Wpedantic -fno-fast-math`; Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1; Intel Core i7-11800H | `cpp/include/rdic/bspline.hpp`, `cpp/src/bspline.cpp` (`bspline_prefilter`, `BSplineImage`), `_core.BSplineImage` en `module.cpp` (GIL liberado), `cpp/tests/check.hpp` (macros comunes, DE-4) y `cpp/tests/test_bspline.cpp` (constantes de la referencia NumPy en dos imágenes deterministas que cubren las dos ramas de la inicialización). Criterio afinado antes del código (D-039, punto 6): `max|C++ − ref| ≤ 1e-12·max|ref|` por array. pytest: 40 tests nuevos en `test_interpolation.py` (10⁴ puntos con franja de 2 px, bordes y esquinas; 4 tamaños × 2 grados × `float64`/`float32`/`uint8`/`uint16`; errores; NaN fuera; formas; 8 hilos = secuencial; vista de coeficientes; 4504 × 4504 px marcado `slow`). Medido: C++ − referencia ≤ 7e-15 del rango. `ctest` 2/2 con MSVC y con g++; 0 avisos en ambos (también al compilar la extensión). Suite: `191 passed`, 0 omitidos. Error introducido a propósito (β⁽⁵⁾ + 1e-9) hace fallar `test_bspline` y 16 tests de pytest. Tiempos (`validacion/tiempos_bspline.py`, semilla 0, un hilo): prefiltro de 4504 × 4504 px en 0,19 s (cúbica) y 0,32 s (quíntica) (NumPy 0,54 y 0,58 s; SciPy 0,55 y 0,74 s); 10⁶ evaluaciones, solo valor, 0,19 y 0,24 s; con gradiente, 0,20 y 0,32 s (512 × 512 px: 0,06 y 0,11 s). La primera versión recorría las columnas con paso de una fila y tardaba 0,54 y 0,86 s; se reorganizó fila a fila con las mismas operaciones por elemento. CI: `-m "not slow"` | Linux/GCC reciente y Python 3.10–3.13: CI en el próximo push |
| 09-12-2026 | T-04 | C-1 (referencia NumPy) | Windows: Python 3.11.9, NumPy 2.4.6, SciPy 1.17.1, pytest con `RDIC_REQUIRE_CORE=1`, ruff 0.17.6; Intel Core i7-11800H (Family 6 Model 141) | `src/richelieu_dic/dic2d/` (`__init__.py`, `interpolation.py`): `bspline_prefilter_ref`, `bspline_value_ref` y `bspline_value_grad_ref`, grados 3 y 5. `src/tests/test_interpolation.py`: 51 tests. Criterio: (1) muestras enteras ≤ 1e-11 del rango, con lados ≤ K y > K y con `uint8`/`uint16`; (2) afinado por D-039 (rampa a ≥ 20 px en la cúbica y ≥ 30 px en la quíntica; constante en todo el dominio); (3) frente a SciPy (`mode="mirror"`) en 5000 puntos con bordes y esquinas: ≤ 1e-9 del rango; medido con 4504 × 4504 px: valor 1,3e-15 (cúbica) y 1,2e-14 (quíntica) del rango, coeficientes 3,1e-15 y 4,2e-13; (4) gradiente frente a diferencias centrales ≤ 1e-6; (5) `ValueError` con NaN/inf, lado < n + 1, imagen no 2D y grado distinto de 3 y 5. Dos errores introducidos a propósito (polos quínticos + 1e-7; x↔y en la evaluación) hacen fallar 9 y 23 tests. Prefiltro (`validacion/tiempos_bspline.py`, semilla 0): 512 × 512 px, 0,011 s (cúbica) y 0,016 s (quíntica); 4504 × 4504 px, 0,84 s y 1,00 s (SciPy: 0,85 s y 1,19 s). Suite completa: `151 passed`, 0 omitidos (82 + 18 de datos + 51); se instaló `openpyxl` en el `.venv`, que faltaba, y los 18 tests de datos del Challenge pasan por primera vez en Windows. `ruff check src examples validacion`: sin avisos. Hallazgo: efecto del borde en espejo (D-039, punto 5) | C++ (T-05). CI sin ejecutar (próximo push). Error de interpolación frente a la distancia al borde: T-06 (D-039) |
| 09-12-2026 | T-03 | C-2, C-9, C-10 (preparación) | — | Decisiones DE-1 a DE-8 aceptadas por el usuario y registradas como D-030 a D-037; diseño del núcleo 2D como D-038 (módulos, códigos de estado, rejilla anclada, ROI, valores por defecto provisionales). P-4 y P-7 resueltos. `convenciones.md` §6 (funciones de forma, estados, rejilla) y §9; `api.md` §9 con la API propuesta, marcada «no implementada». Sin cambios de código del paquete | Valores por defecto definitivos en T-10 y T-19 |
| 09-12-2026 | T-02 | C-7, C-8 (preparación) | Linux (contenedor): Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1, tifffile 2026.9.20, openpyxl 3.1.5, pytest 9.1.1, ruff 0.16.9; PC del usuario: lectura con PIL 12.3 | `validacion/datos.py` (lector y catálogo con verdad en la convención propia), `validacion/inventario_datasets.json` (267 TIFF), `src/tests/test_validation_data.py` (18 tests, marcador `data`) y `docs/validacion_etapa2.md` §1. Con los datos completos: `18 passed`; sin datos: `18 skipped`. Toda la suite en el contenedor (sin extensión ni h5py): `77 passed, 23 skipped`, sin errores por `--strict-markers`. `ruff check src examples validacion`: sin avisos. Dos errores introducidos a propósito (signo de v en la muestra 1, centro de rotación 255,5) hacen fallar sus tests. Inventario con tifffile = inventario con PIL en las 267 imágenes. Hallazgos: todas las imágenes de 8 bit; signos (TexGen con y hacia arriba, muestra 16 hacia −x), escalón de la 3b en y, rotaciones de −k° alrededor de (256, 256), muestra 14 con 2049 columnas, muestra 12 de paleta, carpetas Star5 y Star6 intercambiadas en `Results/`, verdad del 2.0 sin fase documentada. Lista cerrada para R-U: 3, 6 y 16 (D-031). `pyproject.toml`: marcadores `data` y `slow`, `--strict-markers`, `openpyxl` en `dev`; `ci.yml`: `ruff` también en `validacion` | Windows y CI no probados (`RDIC_REQUIRE_CORE=1 pytest -ra` con los datos en el PC; el próximo push ejecuta la CI). Verdad del 2.0 provisional (T-23) |
| 09-12-2026 | T-01 | C-10 | — | `api.md` §0 (tests, extensión en Linux, `.rdic.h5`, CI y Windows al día), §6 (CMake ≥ 4.2, D-022; extra `dev`) y §7 (pendientes de la etapa 1 resueltos); `convenciones.md` §8 (CI 3.10–3.13); `instrucciones_proyecto.md` (radianes en el generador, D-026; etapa 2 en curso); `CLAUDE.md` (estructura con `validacion/`, `datasets/`, `plan_etapa2.md` y `validacion_etapa2.md`; datos y marcador `data`; estado). `grep -rn "excepción abierta" docs CLAUDE.md` solo la encuentra citada en `plan_etapa1.md` y en este plan | **[usuario]** El panel de instrucciones del Proyecto en claude.ai sigue diciendo «excepción abierta: el generador sintético usa grados» y «Siguiente: etapa 2»; copiar la línea de `instrucciones_proyecto.md` |
| 09-12-2026 | — | — | — | Revisión del plan tras leer `render.py` y `speckle.py`. Añadidos: T-29 y E-14 (error del propio generador, A-8); avisos A-7 (R-E1 exige en la práctica σ_u ≈ 0,01 px) y A-9 (límite de 64 KB de los atributos HDF5); correspondencia entre las casillas del Plan y las tareas; rejilla anclada y tratamiento de la ROI (A.6); convención lagrangiana o euleriana de la verdad del Challenge (T-02); test de simetría A→B / B→A (T-08); series con `initial` = resultado anterior (T-15); línea base para R-T3 (T-19); estiramientos de 10–20 % como información (T-20); MIG con la definición de la literatura (T-17); `ruff` también en `validacion/`; marcadores de pytest registrados; tests C++ sin framework externo (DE-4). Corregidos: candidatos de C-7 (3 y 6; fuera la 5, la 3b y la 16), norma de parada con los términos cruzados, P-7 (`to_dict` ya guarda los arrays) y esfuerzo (≈ 10–13 semanas). Ninguna tarea ejecutada | Todo; primero DE-1 a DE-8 |
| 09-12-2026 | — | — | — | Creado este documento a partir del Plan, `decisiones.md` (D-001 a D-029, P-1 a P-11), la Etapa 0, `api.md`, `convenciones.md`, `formato_proyecto.md`, el código 0.2.0 y la Guía de iDICs. Ninguna tarea ejecutada | Todo; primero DE-1 a DE-8 |

---

## Anexo A — Especificación técnica de referencia

Orientativa: T-03 la confirma o la corrige antes de escribir código, y los cambios se registran aquí y en
`decisiones.md`.

### A.1 Coordenadas y cinemática
- Imagen: `x` = columna, `y` = fila; el centro del píxel `(r, c)` está en `(x = c, y = r)` (D-016).
- Lagrangiana: el POI de referencia `X_c` (entero en la rejilla; no entero admitido) y el desplazamiento de un punto del subset `X_c + Δ` es `d(Δ; p)`, con `x = X_c + Δ + d(Δ; p)` en la imagen deformada.
- `d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy`; `d_y` igual con `v`. Primer orden: los seis primeros términos.
- Orden de `p`: `(u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)` (DE-3).

### A.2 B-spline con prefiltrado
- Coeficientes por prefiltrado recursivo separable (causal y anticausal) en filas y en columnas. Polos: cúbica `z = √3 − 2`; quíntica `z₁ ≈ −0,430575347099973` y `z₂ ≈ −0,0430962882032647`. Ganancia `Π (1 − z)(1 − 1/z)`.
- Borde en espejo de muestra entera (`d c b | a b c d | c b a`), como `mode="mirror"` de SciPy.
- Inicialización causal truncada en `K = ⌈ln(1e-16)/ln|z|⌉` términos si la señal tiene más de K muestras; si no, fórmula exacta del espejo (D-039, que corrige «o la longitud de la señal, si es menor»). Igual en NumPy y en C++, para que coincidan.
- Dominio de evaluación `[0, W − 1] × [0, H − 1]`; fuera, `NaN`. Lado mínimo `n + 1` (D-039).
- Evaluación: `f(x, y) = Σ c[i, j] β⁽ⁿ⁾(x − j) β⁽ⁿ⁾(y − i)` con soporte de `n + 1` muestras por eje; gradiente con la derivada de `β⁽ⁿ⁾`.
- El espejo es solo un recurso del prefiltro: un POI con alguna posición de su huella deformada a menos de `m` px de un borde de la imagen se marca con `status = 3`; no se extrapola. `m` = 6 px con la cúbica y 10 px con la quíntica (D-041, medido en E-11); se comprueba en cada iteración y se guarda en `parameters`.

### A.3 IC-GN con ZNSSD
- Una vez por POI: muestras `f_i` y gradientes `∇f_i` de la referencia en `X_c + Δ_i` (B-spline); `J_i = ∇f_iᵀ·∂W/∂p` en `p = 0`. Primer orden: `(fx, fy, fx·Δx, fx·Δy, fy·Δx, fy·Δy)`. El segundo orden añade `(½fx·Δx², ½fx·Δy², ½fy·Δx², ½fy·Δy², fx·Δx·Δy, fy·Δx·Δy)`. Hessiana `H = Σ J_iᵀ J_i`.
- En cada iteración: `g_i = G(X_c + W(Δ_i; p))`; medias y normas `f̄, Δf, ḡ, Δg`; residuo `r_i = (f_i − f̄) − (Δf/Δg)·(g_i − ḡ)`; `Δp = −H⁻¹ Σ J_iᵀ r_i`; actualización `W(p) ← W(p) ∘ W(Δp)⁻¹` (A.4). El signo se comprueba con los tests de convergencia de T-08.
- ZNSSD final = `Σ (f̃_i − g̃_i)²` con `f̃`, `g̃` centradas y normalizadas: en [0, 4], igual a `2(1 − ZNCC)`, coherente con `core.znssd`.
- Sumas con compensación (D-015). Cholesky propio; Hessiana singular si un pivote es ≤ 1e-12 veces el mayor (provisional).
- **D-043 (afina lo anterior):** `J` se centra y se proyecta ortogonalmente a `f̂ = (f − f̄)/Δf` (Gauss-Newton exacto de la ZNSSD; con el `J` de arriba, el de Pan et al. 2013, la convergencia es lineal) y la singularidad se mide en los parámetros escalados con los factores de A.5.

### A.4 Composición del warp
- Primer orden, exacta: matriz `[[1 + ux, uy, u]; [vx, 1 + vy, v]; [0, 0, 1]]`; `W(p)·W(Δp)⁻¹`.
- Segundo orden: representación matricial de 6 × 6 sobre `(Δx², Δx·Δy, Δy², Δx, Δy, 1)`, que **trunca** en segundo orden: la composición exacta de dos polinomios de segundo grado es de cuarto grado. Es la aproximación habitual del IC-GN de segundo orden; T-07 mide su error y T-08 comprueba, con el oráculo FA-GN, que no desplaza la solución. Medido (D-042): proporcional al producto de las partes cuadráticas de `p` y `dp`, exacta con `dp` de primer orden o nulo; ≈ 2,6e-5 px en el borde de un subset de 25 px con valores típicos.

### A.5 Convergencia
- Norma de parada: `‖Δp‖ = √(Δu² + Δv² + Σ(M·Δ∂₁)² + Σ(M²/2·Δ∂₂)² + Σ(M²·Δ∂ₓᵧ)²)`, con `M = (L − 1)/2`, `∂₁` las cuatro primeras derivadas, `∂₂` las cuatro segundas puras (con el ½ de DE-3) y `∂ₓᵧ` las dos cruzadas. Es el cambio de desplazamiento en el borde del subset, en px. Los mismos factores escalan los parámetros para la comparación C++–NumPy de T-09.
- Por defecto (D-045, T-10): `tol = 1e-4` px, `max_iter = 35` (provisionalmente era 20). Divergencia: `‖p − p₀‖` mayor que `L` px o valores no finitos.
- D-043: `iterations` = número de actualizaciones; convergido cuando ‖Δp‖ < `tol` tras actualizar; la ZNSSD y `sigma_formal` se evalúan con la `p` final. La norma de `p − p₀` es la misma de arriba; también es divergencia un `W(Δp)` no invertible.

### A.6 Estimación inicial y propagación
- **FFT:** plantilla de `t × t` px alrededor de la semilla y ventana de búsqueda `(t + 2R) × (t + 2R)`; numerador por correlación cruzada con `scipy.fft` de la plantilla centrada; normalización local con imágenes integrales de la ventana (suma y suma de cuadrados); máximo entero, refinamiento parabólico opcional y razón entre el primer y el segundo máximo como medida de calidad.
- **Características:** si la razón de máximos no basta o el IC-GN de la semilla no converge, SIFT con prueba de razón, `estimateAffine2D` con RANSAC y semilla fija; la afín se traduce a `p` en el centro de la semilla.
- **Semillas:** por defecto, la del POI con mayor `Σ|∇f|²` del subset (SSSIG) en la componente conexa mayor de la ROI; una por componente conexa no alcanzada.
- **Rejilla:** POI en `x = x₀ + i·s`, `y = y₀ + j·s`, con `(x₀, y₀)` parámetro y, por defecto, múltiplos del paso desde el píxel (0, 0). Así dos correlaciones con el mismo paso comparten puntos, y lo mismo las dos cámaras en la etapa 4. `(x₀, y₀)` se guarda en `parameters`.
- **ROI y subsets:** la máscara decide qué POI se calculan (el centro dentro de la máscara y todo el subset dentro de la imagen). En esta etapa el subset usa **todos** sus píxeles, aunque alguno quede fuera de la máscara; recortar subsets en bordes y grietas es de la etapa 6. Se documenta en `api.md` porque afecta a los puntos próximos al borde de la probeta.
- **Propagación:** montículo mínimo por ZNSSD con desempate por índice de rejilla (fila, columna); cada POI se evalúa una sola vez; vecinos a 4; valor inicial del vecino = `d(Δ_vecino; p_padre)` y sus derivadas (no una copia de `p`); umbral de aceptación por ZNCC (provisional 0,8; lo fija T-19 o T-22 con datos); los POI rechazados no propagan.

### A.7 Códigos de estado
`0` convergido · `1` sin converger en `max_iter` · `2` Hessiana singular · `3` fuera de la imagen o a menos del margen de D-041 · `4` subset
constante · `5` ZNCC por debajo del umbral · `6` no alcanzado o fuera de la ROI · `7` divergencia o valores no
finitos. Con estado distinto de 0, `p = NaN`. El IC-GN aislado (`icgn_ref`) no asigna el `5` ni el `6`, que son de la correlación completa; el `4` incluye un subset deformado constante (D-043).

### A.8 Resultados en `.rdic.h5` 0.2
`/results/dic2d_NNN/` con atributos `kind`, `parameters`, `inputs` y `provenance` (como en 0.1) y los datasets
`x`, `y` `(N,)` `float64`; `p` `(N, 6|12)` `float64`; `znssd` `(N,)` `float64`; `iterations` `(N,)` `int16`;
`status` `(N,)` `uint8`; `sigma_formal` `(N, 6|12)` `float64`; `grid_shape` (atributo) para reconstruir la
rejilla. Compresión gzip con shuffle, como las imágenes. Patrón de speckle en `/ground_truth/pattern/` (`centers`,
`sigmas`, `amplitudes` y atributos del dominio y las intensidades).

### A.9 Estructura y API propuestas
- Python: paquete `src/richelieu_dic/dic2d/` con `interpolation.py`, `shape.py`, `icgn.py`, `initial.py`, `propagation.py`, `strain.py` (sin exportar), `quality.py` y `__init__.py`. Es API lo que exporta `__init__` (D-027).
- `correlate(ref, cur, roi=None, *, subset=25, step=8, order=1, interpolant=<T-19>, seeds=None, initial=None, zncc_min=<T-19>, tol=<T-10>, max_iter=<T-10>) -> Dic2DResult`.
- `Dic2DResult`: `x`, `y`, `p`, `znssd`, `iterations`, `status`, `sigma_formal`, `grid_shape`, `parameters`, `u`/`v` como vistas de `p`, `to_project(project, inputs)`.
- `vsg(subset, step, window) = (window − 1)·step + subset`.
- C++: cabeceras `rdic/bspline.hpp`, `rdic/shape.hpp`, `rdic/icgn.hpp`, `rdic/propagation.hpp`; funciones puras sobre punteros y tamaños, como `core.hpp`; los bindings solo validan y adaptan.

### A.10 Incertidumbre formal y teoría de la resolución
- `sigma_formal = √diag(s²·H⁻¹)`, con `s² = Σ r_i² / (n − n_p)` en niveles de gris² (residuo final escalado). Incluye el ruido y el error de modelo, pero no el sesgo de interpolación: **no es la incertidumbre total** (R-E8 completo es de etapas posteriores). E-1 compara `sigma_formal` con la σ medida y registra la razón.
- Resolución: con imagen sin ruido, el IC-GN con ZNSSD devuelve aproximadamente la proyección por mínimos cuadrados del desplazamiento verdadero sobre la función de forma en el subset (Reu et al., 2022, apéndice; filtro de tipo Savitzky-Golay). La razón de amplitudes teórica se calcula numéricamente con esa proyección, con pesos uniformes.

## Anexo B — Campañas de validación

| ID | Qué mide | Datos | Parámetros | Métrica | Criterio | Tarea |
| --- | --- | --- | --- | --- | --- | --- |
| E-1 | Ruido estático (R-U1) | ≥ 20 pares independientes de 512 × 512 px sin deformación; patrón y ruido distintos en cada par | Referencia. Información: ruido ×0,5 y ×2; motas de 3 y 5 px; subsets de 21, 31 y 41 | σ_u, σ_v (espacial por par y su media cuadrática), media, `sigma_formal`/σ | σ ≤ 0,02 px (DE-6) | T-19 |
| E-2 | Sesgo subpíxel (R-U3) | Traslación `(s, 0)` y `(0, s)`, `s = 0…1` px en pasos de 0,05; ≥ 10 patrones; con y sin ruido | Referencia. Información: cúbica y quíntica × órdenes 1 y 2 × subsets 15–41 × motas 3–5 | Sesgo y σ frente a `s` | `max_s(abs(b̂) + 2·u) ≤ 0,01` px | T-19 |
| E-3 | Ruido de deformación (R-E1, R-E2, R-E6) | Pares de E-1 | 25/8/7 × 7 (VSG 73) y 21/4/5 × 5 (VSG 37) | σ de εxx = `∂u/∂X`, εyy = `∂v/∂Y` y εxy = ½(`∂u/∂Y + ∂v/∂X`) en µε (D-054; γ = 2·εxy se informa) | ≤ 200 y ≤ 500 µε | T-20 |
| E-4 | Deformación homogénea y rotación | `Affine.from_strain`: `exx ∈ {0,05; 0,1; 0,2; 0,5; 1; 2; 5} %`, `eyy = −0,33·exx`; rotación de 0, 1, 2, 5 y 10° | Órdenes 1 y 2 | Sesgo y σ de `u`, `v` y `H` frente a la verdad en cada POI | Sesgo de `H` ≤ 100 µε; de `u`, `v` ≤ 0,01 px | T-20 |
| E-5 | Campo cuadrático | `Quadratic` con segundas derivadas de 1e-5 a 1e-3 px/px² | Órdenes 1 y 2 | Sesgo de `u`, `H` y segundas derivadas | El orden 2 cumple E-4; el 1, información | T-20 |
| E-6 | Resolución espacial | `Sinusoidal`, 0,1 px, λ = 10–150 px | Órdenes 1 y 2; subsets 15–41 | Razón de amplitudes frente a la teoría (A.10) | ±0,03 para λ ≥ 1,5·L | T-21 |
| E-7 | DIC Challenge 1.0 | Conjuntos con verdad (T-02) | Referencia y la de las pautas | Sesgo, σ, mapas | C-7 y DE-1 | T-22, T-24 |
| E-8 | DIC Challenge 2.0 | Estrella y periodo creciente | Referencia y fina | Resolución espacial y MEI según el artículo | C-8 y DE-1 | T-23, T-24 |
| E-9 | MIG frente a ruido | Sintéticas de E-1 variando patrón; Challenge experimental; reales (T-26) | Referencia | `σ_u` frente a `σ_ruido/MIG` | Umbral de R-S5 | T-17 |
| E-15 | Ruido de la cámara | Reales, serie A (T-26): oscuro y superficie uniforme | — | Ganancia, lectura, negro, linealidad; E-1 con la cámara medida | P-9, R-U1 | T-26 |
| E-16 | Speckle real | Reales, serie B (T-26): hoja impresa, cinco exposiciones | Referencia | σ_u estática y `k` por zona y cámara | R-U1; umbral de R-S5 | T-26 |
| E-10 | Parada y radio de convergencia | Pares sintéticos | `tol`, error inicial, subset, orden | Efecto sobre σ y sesgo; % convergido | Valores por defecto | T-10 |
| E-11 | Error de interpolación | Traslaciones sin ruido, motas 3–5 px | Cúbica y quíntica | RMS relativo | Información | T-06 |
| E-12 | Tiempos | 4504 × 4504 px | Referencia, órdenes, interpolantes | µs por POI, s por imagen, memoria | Información | T-27 |
| E-13 | Movimiento rígido con estimación automática | Traslaciones de hasta ¼ del campo, rotaciones de hasta ±10° y combinaciones; 50 realizaciones. El margen por defecto del patrón (25 % del lado mayor + 10 px) basta; si no, el render lanza `ValueError` | Referencia | % de semillas correctas y de POI válidos, error | C-3 | T-11, T-12 |
| E-14 | Error del propio generador | Irradiancias con `supersample` 5, 9 y 15; traslación 0–1 px y una afín | Referencia | Diferencia de las curvas de sesgo y de gradiente | ≤ 0,001 px y ≤ 10 µε | T-29 |

## Anexo C — Datos y fuentes

### C.1 DIC Challenge 1.0 (2D)
Según la tabla 1 del artículo de 2018 (que coincide con el resumen SAND2018-2001C, OSTI 1498434): 19 conjuntos.
Contrastada con los ficheros en T-02: el detalle, con tamaños, verdad en la convención propia y discrepancias, está
en `validacion_etapa2.md` §1.3 y §1.9.

| Muestra | Descripción | Método | Contraste | Ruido σ (GL) | Movimiento | Imágenes |
| --- | --- | --- | --- | --- | --- | --- |
| 1, 2 | Traslación X, Y | TexGen | Variable; 0–50 | 1,5; 8 | X = Y = 0,05 px | 20 |
| 3 | Traslación X, Y | FFT | 0–200 | 1,5 | X = Y = 0,1 px | 10 |
| 3b | Escalón | FFT | 0–200 | 1,5 | 0,05 a 0,5 px | 5 |
| 4, 5 | Traslación X, Y | FFT | 0–50; variable | 8; 1,5 | X = Y = 0,1 px | 10 |
| 6, 7 | Agrupación de píxeles (cámara Prosilica) | Binning | 0–200; 0–50 | 0,26; 0,66 | X = Y = 0,1 px | 10 |
| 8, 9 | Rotación | TexGen; FFT | 0–100 | 2 | 0° a 10° en pasos de 1°, alrededor de (256, 256) | 10 |
| 10, 11 | Gradiente de deformación | TexGen | 0–200; 60–130 | 2 | Sinusoide | 10 |
| 11b | Gradiente de deformación | FFT | 0–200 | 1,5 | Triangular, 0,01 a 1 | 6 |
| 12, 13 | Placa con agujero; soldadura | Experimental | Bueno; malo | Bajo | Sin verdad de referencia | 12; 52 |
| 14 | Deformación variable | FFT | 0–200 | 5 | Desplazamiento y gradientes conocidos | 4 |
| 15 | Deformación variable | TexGen | 80–180 | 2 | Desplazamiento y gradientes conocidos | 9 |
| 16 | Movimiento rígido | Experimental | 0–254 | 0,26 | ≈ 0,1 px por paso; posiciones del encoder (±0,00084 px) | 11 |
| 17 | Interpolante | Experimental | — | — | — | — |

Las muestras 14 y 15 son las que se usaron para comparar 11 códigos (9 participantes) en Reu et al. (2018). Las
imágenes generadas por desplazamiento con FFT o por interpolación tienen su propio error, distinto del de un
render analítico como el de D-014; por eso el criterio principal de R-U1 y R-U3 son las sintéticas propias (C-4) y
el Challenge es contraste (C-7).

### C.2 DIC Challenge 2.0 (2D)
Pensado para medir la resolución espacial en una sola imagen. Seis conjuntos (Star 1 a 6, de 501 × 2000 o
501 × 4000 px, modelo booleano, 8 bit): desplazamiento vertical de ±0,5 px o deformación `ε_yy` de ±5 %, con
periodo creciente de 10 a 150 px (o a 300 px) a lo largo de x, con y sin ruido. Detalle en
`validacion_etapa2.md` §1.4. Define la resolución espacial de forma unívoca y un indicador de eficiencia metrológica
(MEI); la solución esperada de un código SSD es la proyección del desplazamiento verdadero sobre su función de
forma. Las definiciones, tomadas del artículo: resolución espacial = periodo en el que la amplitud de la fila central
se atenúa un 10 %, según un ajuste polinómico de orden 12; ruido = σ de la fila central de la imagen sin
deformar con ruido; MEI = `n·ℓ₁₀%` (desplazamiento) y `n·ℓ₁₀%²` (deformación).

### C.3 Recomendaciones de la Guía de iDICs usadas aquí
- Suelo de ruido típico en el plano, ≈ 0,01 px, en un entorno controlado con un patrón adecuado (consejo 5.8); coincide con el objetivo de R-U1.
- Subset mínimo práctico de 21 × 21 px (recomendación 5.1); paso de un tercio a la mitad del subset (§5.2.8).
- Formas de orden superior: más exactitud y más ruido (§5.2.4, consejo 5.7).
- El ruido se calcula con los mismos parámetros que el ensayo (§5.4.3.1); el sesgo puede no detectarse aunque exista (§5.4.4).

### C.4 Referencias
Comprobadas (DOI o fuente consultados al redactar este plan):
- P. L. Reu et al., «DIC Challenge: Developing Images and Guidelines for Evaluating Accuracy and Resolution of 2D Analyses», *Exp. Mech.* 58, 1067–1099 (2018), doi:10.1007/s11340-017-0349-0.
- P. L. Reu et al., «DIC Challenge 2.0: Developing Images and Guidelines for Evaluating Accuracy and Resolution of 2D Analyses», *Exp. Mech.* 62, 639–654 (2022), doi:10.1007/s11340-021-00806-6.
- iDICs, *A Good Practices Guide for Digital Image Correlation*, 2.ª ed. (`GPG_Ed2_251104.pdf`), con sus referencias [77] (ruido y sesgo de interpolación), [78] (prefiltrado gaussiano), [86] y [87] (sesgo inducido por el patrón).
- Resumen SAND2018-2001C, tabla de conjuntos del Challenge 1.0 (OSTI 1498434).

De memoria, para comprobar antes de citarlas en el código o en la documentación:
- S. Baker, I. Matthews, «Lucas-Kanade 20 Years On: A Unifying Framework», *IJCV* 56 (2004): formulación compuesta inversa.
- B. Pan, K. Li, W. Tong, «Fast, robust and accurate digital image correlation calculation without redundant computations», *Exp. Mech.* 53 (2013): IC-GN con ZNSSD.
- B. Pan, «Reliability-guided digital image correlation for image deformation measurement», *Appl. Opt.* 48 (2009): propagación.
- Y. Gao et al., *Opt. Lasers Eng.* 65 (2015): IC-GN con función de forma de segundo orden.
- M. Unser, «Splines: A perfect fit for signal and image processing», *IEEE Signal Process. Mag.* 16 (1999): prefiltrado B-spline.
- H. W. Schreier, M. A. Sutton, «Systematic errors in digital image correlation due to undermatched subset shape functions», *Exp. Mech.* 42 (2002).
- B. Pan, Z. Lu, H. Xie, «Mean intensity gradient: An effective global parameter for quality assessment of the speckle patterns used in digital image correlation», *Opt. Lasers Eng.* 48 (2010): definición del MIG (T-17).
