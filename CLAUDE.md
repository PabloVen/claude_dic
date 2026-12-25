# richelieu_dic

## Propósito
Aplicación de escritorio de DIC 3D estéreo con calidad metrológica, con funciones equivalentes al núcleo de medida de ARAMIS y VIC-3D: calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

## Estructura
```
CMakeLists.txt            núcleo C++, módulo Python y tests C++
pyproject.toml            paquete Python (scikit-build-core + pybind11); versión 0.3.0
cpp/include/rdic/         cabeceras públicas del núcleo (core.hpp, bspline.hpp, shape.hpp, icgn.hpp, propagation.hpp)
cpp/src/                  implementación, sin dependencia de Python (core.cpp, bspline.cpp, shape.cpp, icgn.cpp,
                          propagation.cpp)
cpp/bindings/module.cpp   módulo richelieu_dic._core (pybind11)
cpp/tests/                tests C++ (ctest; macros en check.hpp)
src/richelieu_dic/        paquete Python: core.py (+ referencias _ref), dic2d/ (núcleo 2D: interpolación,
                          funciones de forma, IC-GN, estimación inicial y propagación), stereo/ (geometría del par,
                          lectura de la calibración, placa de círculos y corrección de extrínsecos),
                          synthetic/, io/
src/tests/                pytest (dentro de src/, junto al paquete; no se empaqueta)
examples/                 generar_serie_traccion.py
validacion/               datos.py (lector y verdad del DIC Challenge), inventario_datasets.json, tiempos_bspline.py
                          error_interpolacion.py (E-11), convergencia.py (E-10), movimiento_rigido.py (E-13),
                          mig_umbral.py (E-9), error_generador.py (E-14), ruido_sesgo.py (E-1, E-2),
                          deformacion.py (E-3 a E-5), resolucion.py (E-6), challenge_1.py (E-7),
                          challenge_2.py (E-8), comparacion_codigos.py (T-24), tiempos.py (E-12),
                          camara_real.py (E-15 y E-16), hoja_speckle.py, inventario_dmk38ux541.json y
                          linea_base_etapa2.json (línea base de R-T3), error_generador_placa.py (E-17, etapa 3),
                          aceptacion_calibracion.py e inventario_aceptacion_calibracion.json (T-08, etapa 3),
                          correspondencias_estereo.py (T-14, etapa 3), correccion_extrinsecos.py (E-20, etapa 3);
                          después, las campañas de la etapa 2 (salidas en salida/)
datasets/                 DIC Challenge 2D 1.0 y 2.0 y sus artículos; series de las DMK 38UX541 (fuera de git)
.github/workflows/ci.yml  CI en Linux y Windows
docs/                     api.md, convenciones.md, formato_proyecto.md y decisiones.md
                          (de richelieu_dic), más el Plan, plan_etapa1.md, plan_etapa2.md, plan_etapa3.md,
                          requisitos_calibracion.md (lo que se pide a richelieu_calibration), adquisicion_calibracion.md (protocolo de la T-03),
                          patron/ (SVG de producción de la placa de círculos),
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
- App en Python con PySide6 y PyVista/VTK (aún sin código). Datos en HDF5 (`.rdic.h5`, formato 0.3; abre también la 0.1 y la 0.2).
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
- Arrays del núcleo en `float64`; imágenes `uint16` sin pérdidas. Adquisición en Mono16 y TIFF de 16 bit, referenciados desde el `.rdic.h5` por ruta y SHA-256 (D-063); son LZW y big-endian, con los 12 bit en los bits altos, y se leen normalizados a 0–4095 con `io.load_camera_tiff` (D-064); la cámara satura en 4094, no en 4095, y no es lineal por encima de ≈ 2700 DN (D-065).
- Reproducibilidad: sin `-ffast-math` ni `-march=native`; `/fp:precise` en MSVC; `-ffp-contract=off` en GCC y Clang (D-040); semillas explícitas.
- `ruff`, línea de 110 caracteres.

## Requisitos clave (1σ, imágenes estáticas)
Desplazamiento en el plano ≤ 0,02 px (objetivo 0,01); fuera del plano ≤ 0,08 px; sesgo subpíxel ≤ 0,01 px; deformación ≤ 200 µε con VSG ≈ 75 px; extensómetro virtual de 50 mm ≤ 50 µε; reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %. Detalle en `docs/Etapa 0 — Requisitos metrológicos DIC 3D.md`. El VSG se informa siempre.

## Calibración (dependencia externa)
- richelieu_calibration es Python, con su repositorio y su API. Aquí solo se consume. Su `api.md`, su `convenciones.md` y su `decisiones.md` son copias de solo lectura en el Contexto del Proyecto (`richelieu calibration *.md`, copia de 2026-12-07, versión 2.4.1 con la 2.5.0 en desarrollo); si cambian, se reemplazan por la copia nueva y se revisa `docs/`. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.
- La calibración se lee con `stereo.load_calibration` y se guarda en `/calibration/stereo` del `.rdic.h5` (T-05, D-076). El contrato (formatos 1 y 2 del `.npz`, D-071) está en `docs/api.md`, sección 5; el formato 2, con covarianza, no lo exporta todavía la calibración. Lo que se pide a la calibración, en `docs/requisitos_calibracion.md`. La escala la fijará un centro de mecanizado (D-068) y la placa impresa se estima en el ajuste (D-069).
- Limitaciones de la calibración que afectan a los requisitos (D-020): la escala depende del paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente a R-C2 ≤ 100 ppm); la covarianza está decidida pero no se exporta; el `.npz` ya tiene `format_version = 1` desde la 2.4.0; el RMS no mide exactitud; las `std_*` son formales y optimistas; las referencias de longitud no bastan (cruz PONTOS con 0,01 mm sin factor k y calibrada en 2006; placa impresa sin certificar); las DMK 38UX541 no tienen dataset; allí sigue sin fijar la convención del centro del píxel (aquí, comprobada en la T-06).
- Sus datos de prueba (tablero de ajedrez 9 × 7, 2448 × 2048 px) no son los de este sistema (círculos 21 × 17, 4504 × 4504 px). Falta el detector de dianas circulares.

## Reglas
- La API pública de richelieu_dic se anota en `docs/api.md` (sección 8); las decisiones, en `docs/decisiones.md`.
- Ninguna etapa se cierra sin cumplir su criterio de salida; ningún cambio sin criterio de aceptación escrito antes.
- Todo código lleva tests; di siempre qué se ha probado y qué no. Verificación: datos sintéticos con verdad de referencia, DIC Challenge, ensayos reales.
- Si una decisión choca con los requisitos, avísalo antes de seguir.
- La versión está en `CMakeLists.txt`, `pyproject.toml` y el respaldo de `richelieu_dic.__version__`: cambiarla en los tres (lo comprueba `test_version.py`) y reinstalar.
- Tareas nuevas en modo Plan; revisar el diff; commits pequeños.
- Datos fuera de git. `.gitignore` excluye `build/`, `dist/`, `*.rdic.h5`, `salida/`, `datasets/` y artefactos de Python. Los inventarios (SHA-256 de cada imagen) sí van a git: `validacion/inventario_datasets.json` (DIC Challenge), `inventario_dmk38ux541.json` (cámaras) e `inventario_aceptacion_calibracion.json` (sintéticas de la T-08).
- Los tests que necesitan los datos de `datasets/` llevan el marcador `data` y se omiten sin ellos (es la única omisión admitida; la CI no tiene los datos). Marcadores registrados en `pyproject.toml` con `--strict-markers`.

## Puntos abiertos
1. Centro del píxel: `cornerSubPix` sigue la convención (T-06, OpenCV 5.0.0 y 5.1.0); falta comprobarlo con el detector de círculos (T-13) y que richelieu_calibration lo cierre en su registro.
2. Marco de la probeta (el del patrón de círculos está en `stereo.CirclePattern`, D-069 y D-075); resto en `docs/convenciones.md`, sección 9.
3. No linealidad de las cámaras por encima de ≈ 2700 DN: efecto con cambios de luz sin concluir (D-065, etapa 8). El ruido de las cámaras ya está medido (≈ 0,415 DN/e⁻, 2,1 e⁻, negro 240); `Camera()` conserva sus valores por defecto (10 000 e⁻ y 2,5 e⁻), que dan casi lo mismo.

## Estado (25-12-2026)
**Etapas 0, 1 y 2 completadas; versión 0.3.0.** Etapa 3 (calibración metrológica) en curso, con el plan en `docs/plan_etapa3.md`: hechas la T-01 (D-067 a D-073 y `docs/requisitos_calibracion.md`), la T-04 (`richelieu_dic.stereo`: proyección, distorsión, triangulación y residuo epipolar en NumPy, D-074), la T-05 (lectura de la calibración y formato 0.3, D-076), la T-06 (placa de círculos, D-075), la T-07 (generador de la placa vista por las dos cámaras, `synthetic/plate.py`, con error ≤ 1,4e-5 px, D-077), la T-08 (conjuntos de aceptación y evaluador de la calibración, D-078), la T-14 (`correlate` empareja izquierda y derecha a 25° sin cambios; `synthetic/surface.py`, D-079) y la T-15 (corrección del giro de las cámaras con el speckle, `stereo.correct_extrinsics`, solo en sintéticas, D-080); 1257 tests en total; pendientes del usuario, la T-02 (incertidumbre de la máquina) y la T-03 (toma de prueba; protocolo en `docs/adquisicion_calibracion.md`). El detalle de la etapa 2 está en `docs/plan_etapa2.md` §10 (registro por tarea), `docs/validacion_etapa2.md` (cifras de cada campaña) y `docs/decisiones.md` (hasta D-066 la etapa 2; siguiente libre, D-081).

**Qué hay en la 0.3.0**
- `dic2d.correlate` (API, D-050): IC-GN con ZNSSD en C++, B-spline cúbica (por defecto) o quíntica, funciones de forma de orden 1 y 2, semillas automáticas (FFT o características, D-046, D-062), propagación por fiabilidad con ROI (D-047) y series con `initial` (D-057). Por defecto: subset 25, paso 8, orden 1, `tol = 1e-4`, `max_iter = 35` (D-045); margen al borde de 6 px con la cúbica y 10 px con la quíntica (D-041).
- `mig` y `mig_12bit` (API, D-052); gradiente por ajuste de plano en `dic2d/strain.py` (no es API, D-051).
- `synthetic`: `Quadratic` y `SpecklePattern.from_dict` (D-048). `io`: formato 0.2 con resultados 2D (D-049) y `load_camera_tiff` (D-064).

**Criterio de salida de la etapa 2 (C-1 a C-10), cumplido**
- R-U1 y R-U3 en sintéticas: ruido 0,0051 px y sesgo ≤ 0,00069 px (D-053). Con speckle real en pares estáticos, ruido ≤ 0,0089 px (T-26).
- R-E1 y R-E2: 102 µε con VSG 73 px y 414 µε con VSG 37 px (D-054). Los objetivos de 100 y 300 µε no se alcanzan.
- R-S5: `MIG/σ_ruido ≥ 3,9`, confirmado con imágenes reales (D-066). Ruido de las cámaras medido (D-065).
- DIC Challenge 1.0 y 2.0: dentro del intervalo de los códigos publicados con subset 31 en las muestras 14 y 15 y orden 1 en el 2.0; la mediana publicada se alcanza en 3 de 8 métricas (D-059).
- Resolución espacial: ℓ₁₀% ≈ 4·L con orden 1 y ≈ 1,29·L con orden 2 (D-055, D-058).
- Reproducibilidad bit a bit entre procesos y desde el `.rdic.h5` (D-060).
- Línea base de R-T3 en `validacion/linea_base_etapa2.json`, repetida con el código 0.3.0 (`docs/validacion_etapa2.md` §15).

**Comprobado (23-12-2026, 0.3.0)**
- Windows (VS 2026, MSVC 19.52, Python 3.11.9): `ctest` 4/4; 0 avisos con `/W4` y con g++ 8.3 `-Wall -Wextra -Wpedantic`; extensión compilada (`True 0.3.0`); 848 tests con `RDIC_REQUIRE_CORE=1`, 0 omitidos, incluidos los 39 con datos y los 2 `slow`; `ruff` sin avisos.
- CI (GitHub Actions, run #66 sobre `9b436fc`, etiqueta `Version-0.3.0`): en verde en Ubuntu y Windows con Python 3.10–3.13, con los tests de datos omitidos y los `slow` deseleccionados.

**Puntos abiertos que pasan a otras etapas**
- Etapa 5: con orden 2, el MEI de deformación del Challenge 2.0 queda fuera del intervalo de los códigos cuadráticos (D-059).
- Etapa 6: POI con holgura nula en el margen con subset 21 y paso 4 (T-21); correlación incremental, porque con la referencia fija la muestra 13 se pierde (D-057).
- Etapa 7: tiempos en el PC de producción (`python validacion/tiempos.py`; en desarrollo, 198 µs por POI y 31,5 s para 158 404 POI en un hilo) y hasta 48 s por cada semilla imposible en 4504 px (D-062).
- Etapa 8: no linealidad de las cámaras por encima de ≈ 2700 DN (D-065).

**Sin comprobar:** `correlate` en imágenes reales con desplazamiento o deformación (sí en pares estáticos); ROI no rectangulares con movimiento grande; lectura de una calibración real de formato 2 o de las DMK; ensayo real completo para R-D5; imagen de 4504 × 4504 px en `.rdic.h5` (T-16 de la etapa 1, opcional).

Para retomar en una conversación nueva (flujo de cada tarea, comandos y trampas del entorno): `docs/retomar.md`. Actualizar este apartado al cerrar cada etapa.
