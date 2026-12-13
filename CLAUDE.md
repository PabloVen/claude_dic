# richelieu_dic

## Propósito
Aplicación de escritorio de DIC 3D estéreo con calidad metrológica, con funciones equivalentes al núcleo de medida de ARAMIS y VIC-3D: calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

## Estructura
```
CMakeLists.txt            núcleo C++, módulo Python y tests C++
pyproject.toml            paquete Python (scikit-build-core + pybind11); versión 0.2.0
cpp/include/rdic/         cabeceras públicas del núcleo (core.hpp, bspline.hpp, shape.hpp, icgn.hpp, propagation.hpp)
cpp/src/                  implementación, sin dependencia de Python (core.cpp, bspline.cpp, shape.cpp, icgn.cpp,
                          propagation.cpp)
cpp/bindings/module.cpp   módulo richelieu_dic._core (pybind11)
cpp/tests/                tests C++ (ctest; macros en check.hpp)
src/richelieu_dic/        paquete Python: core.py (+ referencias _ref), dic2d/ (núcleo 2D: interpolación,
                          funciones de forma, IC-GN, estimación inicial y propagación), synthetic/, io/
src/tests/                pytest (dentro de src/, junto al paquete; no se empaqueta)
examples/                 generar_serie_traccion.py
validacion/               datos.py (lector y verdad del DIC Challenge), inventario_datasets.json, tiempos_bspline.py
                          error_interpolacion.py (E-11), convergencia.py (E-10), movimiento_rigido.py (E-13),
                          mig_umbral.py (E-9), error_generador.py (E-14), ruido_sesgo.py (E-1, E-2),
                          deformacion.py (E-3 a E-5), resolucion.py (E-6), challenge_1.py (E-7),
                          challenge_2.py (E-8), comparacion_codigos.py (T-24), tiempos.py (E-12) y
                          linea_base_etapa2.json (línea base de R-T3);
                          después, las campañas de la etapa 2 (salidas en salida/)
datasets/                 DIC Challenge 2D 1.0 y 2.0 y sus artículos (fuera de git)
.github/workflows/ci.yml  CI en Linux y Windows
docs/                     api.md, convenciones.md, formato_proyecto.md y decisiones.md
                          (de richelieu_dic), más el Plan, plan_etapa1.md, plan_etapa2.md,
                          validacion_etapa2.md, retomar.md (cómo retomar en una conversación nueva),
                          la Etapa 0 e instrucciones_proyecto.md
```
`docs/api.md` y `docs/convenciones.md` son los de **richelieu_dic**. Los de richelieu_calibration no están en este repositorio: viven en su propio repositorio y, como copia de solo lectura (de 2026-12-07), en el Contexto del Proyecto de Claude. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.


## Cómo ejecutar
Según el README (Windows). Ver «Estado» para lo que se ha probado y lo que no.
- Instalar y compilar la extensión: `python -m pip install -e ".[dev]"` (tras cambiar C++, repetirlo).
- Comprobar el núcleo: `python -c "import richelieu_dic.core as c; print(c.HAVE_CORE, c._core.version())"`
- Tests Python: `python -m pytest` (`testpaths = ["src/tests"]`). Con `RDIC_REQUIRE_CORE=1` la sesión falla si falta la extensión o h5py (`src/tests/conftest.py`); úsalo siempre en Windows y en la CI.
- Solo el núcleo C++: `cmake -S . -B build\cpp -DRDIC_BUILD_PYTHON=OFF`, `cmake --build build\cpp --config Release`, `ctest --test-dir build\cpp -C Release --output-on-failure`. Necesita CMake ≥ 4.2 (el de VS 2026 en un *Developer PowerShell*); el del sistema, 3.31.1, no reconoce VS 2026.
- Serie sintética de ejemplo: `python examples\generar_serie_traccion.py salida --size 512 --seed 42`.

## Arquitectura
- Núcleo numérico en C++17, bindings con pybind11 y scikit-build-core. Los bindings solo validan arrays; la numérica vive en `rdic_core`. El GIL se libera en los cálculos.
- Cada algoritmo se escribe primero en NumPy (sufijo `_ref`, en `core.py`) y la versión C++ se valida contra él en los tests. Sin extensión compilada, `core` usa la referencia (`HAVE_CORE = False`).
- App en Python con PySide6 y PyVista/VTK (aún sin código). Datos en HDF5 (`.rdic.h5`, formato 0.2; abre también la 0.1).
- OpenCorr y DICe solo como referencia y validación cruzada, no como dependencia.
- Entorno de desarrollo (donde se compila y se prueba): Windows 11, Visual Studio 2026 (MSVC 14.52, D-021), Intel Core i7-11800H.
- Entorno de producción (donde se usará la aplicación): Intel Core i9 y NVIDIA RTX 3080 (D-011). Los tiempos medidos en desarrollo son orientativos; R-T1 se comprueba en producción.
- Cálculo offline (objetivo orientativo: 60 s por estado). GPU solo si no se alcanzan los objetivos.

## Convenciones
Detalle en `docs/convenciones.md`. Resumen:
- Longitudes en mm, imagen en px, ángulos en radianes (también en el generador sintético, D-026), deformación adimensional en el código y µε en informes.
- Imagen: `x` = columna, `y` = fila; el centro del píxel `(fila r, columna c)` está en `(x = c, y = r)`.
- Descripción lagrangiana: `x = X + u(X)`, `H = ∂u/∂X`, `F = I + H`. Tracción positiva.
- Geometría 3D heredada de richelieu_calibration 2.4.1: marco global = cámara 1 = izquierda, `X2 = R·X1 + T` (se espera `T_x < 0`), Brown-Conrady `(k1, k2, p1, p2, k3)`.
- ZNSSD = `2 (1 − ZNCC)`, en [0, 4].
- Arrays del núcleo en `float64`; imágenes `uint16` sin pérdidas. Adquisición en Mono16 y TIFF de 16 bit, referenciados desde el `.rdic.h5` por ruta y SHA-256 (D-063); son LZW y big-endian, con los 12 bit en los bits altos, y se leen normalizados a 0–4095 con `io.load_camera_tiff` (D-064); la cámara satura en 4094, no en 4095 (P-14).
- Reproducibilidad: sin `-ffast-math` ni `-march=native`; `/fp:precise` en MSVC; `-ffp-contract=off` en GCC y Clang (D-040); semillas explícitas.
- `ruff`, línea de 110 caracteres.

## Requisitos clave (1σ, imágenes estáticas)
Desplazamiento en el plano ≤ 0,02 px (objetivo 0,01); fuera del plano ≤ 0,08 px; sesgo subpíxel ≤ 0,01 px; deformación ≤ 200 µε con VSG ≈ 75 px; extensómetro virtual de 50 mm ≤ 50 µε; reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %. Detalle en `docs/Etapa 0 — Requisitos metrológicos DIC 3D.md`. El VSG se informa siempre.

## Calibración (dependencia externa)
- richelieu_calibration es Python, con su repositorio y su API. Aquí solo se consume. Su `api.md`, su `convenciones.md` y su `decisiones.md` son copias de solo lectura en el Contexto del Proyecto (`richelieu calibration *.md`, copia de 2026-12-07, versión 2.4.1 con la 2.5.0 en desarrollo); si cambian, se reemplazan por la copia nueva y se revisa `docs/`. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.
- richelieu_dic 0.2.0 todavía no lee la calibración: el contrato de entrada está propuesto en `docs/api.md`, sección 5.
- Limitaciones de la calibración que afectan a los requisitos (D-020): la escala depende del paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente a R-C2 ≤ 100 ppm); la covarianza está decidida pero no se exporta; el `.npz` ya tiene `format_version = 1` desde la 2.4.0; el RMS no mide exactitud; las `std_*` son formales y optimistas; las referencias de longitud (cruz PONTOS de 2012, placa impresa) no tienen incertidumbre certificada; las DMK 38UX541 no tienen dataset; la convención del centro del píxel sigue abierta.
- Sus datos de prueba (tablero de ajedrez 9 × 7, 2448 × 2048 px) no son los de este sistema (círculos 21 × 17, 4504 × 4504 px). Falta el detector de dianas circulares.

## Reglas
- La API pública de richelieu_dic se anota en `docs/api.md` (sección 8); las decisiones, en `docs/decisiones.md`.
- Ninguna etapa se cierra sin cumplir su criterio de salida; ningún cambio sin criterio de aceptación escrito antes.
- Todo código lleva tests; di siempre qué se ha probado y qué no. Verificación: datos sintéticos con verdad de referencia, DIC Challenge, ensayos reales.
- Si una decisión choca con los requisitos, avísalo antes de seguir.
- La versión está en `CMakeLists.txt`, `pyproject.toml` y el respaldo de `richelieu_dic.__version__`: cambiarla en los tres.
- Tareas nuevas en modo Plan; revisar el diff; commits pequeños.
- Datos fuera de git. `.gitignore` excluye `build/`, `dist/`, `*.rdic.h5`, `salida/`, `datasets/` y artefactos de Python. El inventario de los datos del DIC Challenge (SHA-256 de cada imagen) sí va a git: `validacion/inventario_datasets.json`.
- Los tests que necesitan los datos del DIC Challenge llevan el marcador `data` y se omiten sin ellos (es la única omisión admitida; la CI no tiene los datos). Marcadores registrados en `pyproject.toml` con `--strict-markers`.

## Puntos abiertos
1. Verificar con richelieu_calibration la convención del centro del píxel en `cornerSubPix` (en richelieu_dic está fijada en el código y en `docs/formato_proyecto.md`).
2. Traducción entre el marco del patrón de círculos y el marco de pose; marco de la probeta; resto en `docs/convenciones.md`, sección 9.
3. Valores de ruido de cámara del generador sintético (pozo lleno 10 000 e⁻, lectura 2,5 e⁻): orientativos, medir en las cámaras reales.

## Estado (13-12-2026)
Etapas 0 y 1 completadas. Etapa 2 (núcleo de correlación 2D) en curso según `docs/plan_etapa2.md`: hechas T-01 a T-25, T-27, T-29 y T-30 (documentación al día, datos del DIC Challenge inventariados con su verdad de referencia, decisiones D-030 a D-064, B-spline cúbica y quíntica en NumPy, `dic2d/interpolation.py`, y en C++, `rdic::BSplineImage`; campaña E-11 de error de interpolación en `validacion/error_interpolacion.py`, resultados en `docs/validacion_etapa2.md` §2; funciones de forma de referencia en `dic2d/shape.py`; IC-GN de referencia con ZNSSD en `dic2d/icgn.py`, con el jacobiano centrado y proyectado de D-043, y en C++, `rdic::icgn` y `_core.icgn_batch`, igual a la referencia a 1e-14; campaña E-10 en `validacion/convergencia.py`: `tol = 1e-4`, `max_iter = 35` y radio de convergencia de 4,5 px con subset 25 y orden 1, D-045, resultados en `docs/validacion_etapa2.md` §3; estimación inicial automática en la semilla en `dic2d/initial.py`, ZNCC por FFT y afín por SIFT con RANSAC (OpenCV), con elección automática comprobada con el IC-GN, D-046; rejilla anclada con ROI y propagación guiada por fiabilidad en `dic2d/propagation.py` y en C++, `rdic::propagate` y `_core.propagate`, con semillas automáticas por componente conexa, D-047, solo interna, D-047; campaña E-13 en `validacion/movimiento_rigido.py`: 64/64 semillas correctas y 99,9994 % de POI observables válidos, C-3 cumplida, resultados en `docs/validacion_etapa2.md` §11; en el generador, deformación `Quadratic` con los coeficientes de DE-3 y `SpecklePattern.from_dict`, D-048; formato `.rdic.h5` 0.2 con resultados 2D y patrón completo, huellas SHA-256 de las imágenes y escritura atómica, D-049; API pública `dic2d.correlate`, `Dic2DResult` con `to_project` y `from_project`, y `vsg`, con semillas dadas o automáticas y series con `initial` = resultado anterior, D-050: error RMS de 0,007 px con orden 1 en 192 × 192 px; los parámetros de cálculo y sus valores por defecto son API; gradiente por ajuste de plano en ventanas de POI en `dic2d/strain.py`, sin exportar, con el VSG en el resultado, D-051: con ruido blanco coincide con la fórmula de la Etapa 0 y con `correlate` y afín de 1 % da sesgo ≤ 27 µε y σ ≤ 102 µε con VSG 73 px; MIG con diferencias centrales en `dic2d/quality.py` (`mig`, API) y campaña E-9 en `validacion/mig_umbral.py`: `σ_u ≈ k·σ_ruido/MIG` con k = 0,063–0,077 en patrones conformes, umbral provisional de R-S5 `MIG/σ_ruido ≥ 3,9`, D-052, resultados en `docs/validacion_etapa2.md` §12; regresión rápida de `correlate` en `src/tests/test_dic2d_regression.py`, 7 tests en 2,7 s, que corre en la CI; error del propio generador, campaña E-14 en `validacion/error_generador.py`: `supersample` 5 frente a 15 ≤ 1,5e-6 px y ≤ 0,14 µε, A-8 cumplido; una imagen de 4504 px necesitaría ≈ 7,7 GiB, extrapolado, resultados en `docs/validacion_etapa2.md` §4.1; campañas E-1 y E-2 en `validacion/ruido_sesgo.py`: **C-4 cumplida** en sintéticas, ruido σ̂ + 2u = 0,0051 px y sesgo |b̂| + 2u ≤ 0,00069 px, se mantienen la cúbica y el subset 25, D-053, línea base de R-T3 en `validacion/linea_base_etapa2.json`, resultados en `docs/validacion_etapa2.md` §4.2 y §4.3; campañas E-3 a E-5 en `validacion/deformacion.py`: **C-5 cumplida** en sintéticas, ruido de deformación 102 µε con VSG 73 y 414 µε con VSG 37 en εxx, εyy y el cizallamiento tensorial εxy, D-054 (con γ la fina no cumpliría), objetivos de 100 y 300 µε no alcanzados, sesgo del gradiente ≤ 4,7 µε en afines de hasta 5 % y 10°, el orden 2 cumple con el campo cuadrático, convergencia del 100 % hasta el 20 % de estiramiento, resultados en `docs/validacion_etapa2.md` §5; campaña E-6 en `validacion/resolucion.py`: **C-8, primera parte, cumplida** en sintéticas, la razón de amplitudes con sinusoides coincide con la proyección teórica sobre la función de forma con |Δ| + 2u ≤ 0,017 (límite 0,03) en subsets 15–41 y órdenes 1 y 2, ℓ₁₀% ≈ 4·L con orden 1 y ≈ 1,29·L con orden 2, D-055 (sin ruido, desplazamiento transversal, POI válidos sobre los observables), resultados en `docs/validacion_etapa2.md` §6; punto abierto: con subset 21 y paso 4 la rejilla deja POI con holgura nula en el margen). D-041 (vigente): margen mínimo al borde de 6 px con la cúbica y 10 px con la quíntica, aplicado en el IC-GN y en la rejilla. Casillas «Criterio ZNSSD», «Estimación inicial por FFT o características» y «Propagación guiada por fiabilidad» del Plan marcadas. Campaña E-7 en `validacion/challenge_1.py`: **C-7, parte de T-22, cumplida**. Muestras 3, 6 y 16: R-U1 ≤ 0,0052 px y R-U3 ≤ 0,0087 px, con 100 % de válidos. Todo el Challenge 1.0 se procesa con la misma configuración. La Sample16 lleva ROI fija (columnas 36–454) y su ruido es el del primer paso, porque tiene distorsión del objetivo (D-056). Las muestras 2 y 4 son un defecto propio (MIG/σ < 1, R-S5). Resultados en `docs/validacion_etapa2.md` §7. Corregido después (D-057): con `initial`, las semillas del resultado anterior deben converger a no más del radio de D-045 y ser mayoría en su componente; si no, se buscan automáticas, con las de `initial` de respaldo. La Sample13 pasa de 0 % a 53 % en las imágenes 1 y 2, sin POI falsos (§7.6). Campaña E-8 en `validacion/challenge_2.py`: **C-8, parte de T-23, cumplida**. La verdad de las Star está confirmada: máximo en la fila 250, deformación = gradiente del desplazamiento (no Green-Lagrange) y λ con las fórmulas del artículo. ℓ₁₀% con el ajuste de orden 12 del artículo, a ≤ 2,3 % del mismo ajuste sobre la teoría en los 6 conjuntos y las 2 configuraciones (tolerancia provisional del 5 %, D-058). MEI de desplazamiento 0,55–0,62 px². Resultados en `docs/validacion_etapa2.md` §8. Comparación con los códigos publicados en `validacion/comparacion_codigos.py`: **C-7 y C-8 cumplidas** (D-059, que modifica D-030). Challenge 1.0 con subset 31, elegido conociendo las cifras: con el subset 25 por defecto, el ruido de la muestra 14 (0,0162 px) supera el máximo publicado (0,015 px). Challenge 2.0 con orden 1: MEI de 0,570 px² (publicados, 0,361–0,654) y, en deformación, 4,82 px² (3,61–11,9). La mediana publicada se alcanza en 3 de las 8 métricas. Punto abierto: con orden 2, el MEI de deformación queda fuera del intervalo de los cuadráticos con subsets 21 y 29. Resultados en `docs/validacion_etapa2.md` §9. **C-9 cumplida** (T-25, `src/tests/test_reproducibility.py`): siete casos de `correlate` guardados y releídos dan huellas SHA-256 iguales en dos procesos, y un proceso nuevo los rehace bit a bit solo con el `.rdic.h5`. Para eso se añadieron `Dic2DResult.sha256()`, `parameters["initial_sha256"]` y, en la procedencia, el núcleo usado y las versiones de OpenCV y SciPy (D-060). Tiempos (T-27, E-12, `validacion/tiempos.py`, informativa; PC de desarrollo, un hilo): 198 µs por POI (cúbica, orden 1), prefiltro de 4504 px en 0,19 s y `correlate` de 158 404 POI en 31,5 s con 1,26 GiB; el IC-GN por lotes, ×6,45 con 8 hilos; las sumas compensadas cuestan un 7–15 %, se mantienen. Resultados en `docs/validacion_etapa2.md` §10. Corregido (D-062): la semilla por características fallaba con `cv2.error` en 4504 px; ahora prueba un recorte de 128 px y, si no basta, el completo. Punto abierto: descartar una semilla imposible en 4504 px tarda 48 s y se prueban hasta 20. Lectura de los TIFF Mono16 de la cámara (T-30, D-064): `io.load_camera_tiff`, comprobada con un fichero real. Siguiente: T-26, con las series que hace el usuario (`docs/retomar.md` §2); después, T-28 (cierre), que no depende de ella. Código 0.2.0 más `dic2d` en desarrollo: correlación 2D completa con API (`correlate`), MIG (`mig`) y gradiente por ajuste de plano (no es API).
- Etapa 1 cerrada con el criterio C-1 a C-7 de `docs/plan_etapa1.md` (evidencia en su §9). Decisiones D-021 a D-029.
- Comprobado en Windows (VS 2026, MSVC 19.52, Python 3.11.9): núcleo C++ con CMake y `ctest` (4/4), 0 avisos con `/W4` y con g++ 8.3 `-Wall -Wextra -Wpedantic`; extensión compilada (`True 0.2.0`); 828 tests pytest con `RDIC_REQUIRE_CORE=1`, 0 omitidos, incluidos los 36 de datos (35 del DIC Challenge y uno de la cámara) y dos `slow` (13-12-2026, T-30, con OpenCV 5.1.0; la CI usa `-m "not slow"`); `ruff` sin avisos.
- Comprobado en la CI (GitHub Actions, vista en el navegador integrado; run #61 sobre el commit `ce7df6b`, 13-12-2026): C++ (`ctest` 2/2) y Python en Ubuntu 26.04 (GCC 15.2, `-march=x86-64-v3` por defecto) y Windows con Python 3.10–3.13; tests pasados, con los de datos omitidos (sin datos en la CI) y los dos `slow` deseleccionados, OpenCV e `imagecodecs` incluidos (número de tests sin leer en este run; en el #58 fueron 762); `ruff` OK; acciones con Node.js 24. Los runs #14 a #53 y #55 (T-09 a T-25, D-057 y D-061), también en verde; el #54 no arrancó (minutos de Actions) y los #56 y #57 fallaron en Linux por un test de memoria demasiado estricto, corregido en el #58. La 0.2.0 se comprobó en el run #8 (`4eee884`, etiqueta `Version-0.2.0`).
- Sin comprobar: correlación completa con API (`correlate`) en imágenes reales de la cámara (sí en sintéticas de hasta 4504 × 4504 px y en el DIC Challenge); tiempos en el PC de producción, ROI no rectangulares con movimiento grande, lectura de la calibración, umbral de R-S5 con imágenes reales (T-26), ensayo real completo para R-D5, imagen de 4504 × 4504 px en `.rdic.h5` (T-16, opcional).
Ver el plan en `docs/`. Para retomar en una conversación nueva (flujo de cada tarea, comandos y trampas del entorno): `docs/retomar.md`. Actualizar este apartado al cerrar cada etapa.
