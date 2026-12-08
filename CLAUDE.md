# richelieu_dic

## Propósito
Aplicación de escritorio de DIC 3D estéreo con calidad metrológica, con funciones equivalentes al núcleo de medida de ARAMIS y VIC-3D: calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

## Estructura
```
CMakeLists.txt            núcleo C++, módulo Python y tests C++
pyproject.toml            paquete Python (scikit-build-core + pybind11); versión 0.1.0
cpp/include/rdic/         cabeceras públicas del núcleo (core.hpp)
cpp/src/                  implementación, sin dependencia de Python (core.cpp)
cpp/bindings/module.cpp   módulo richelieu_dic._core (pybind11)
cpp/tests/                tests C++ (ctest)
src/richelieu_dic/        paquete Python: core.py (+ referencias _ref), synthetic/, io/
src/tests/                pytest (dentro de src/, junto al paquete; no se empaqueta)
examples/                 generar_serie_traccion.py
.github/workflows/ci.yml  CI en Linux y Windows
docs/                     api.md, convenciones.md y formato_proyecto.md (de richelieu_dic),
                          más el Plan, la Etapa 0 e instrucciones_proyecto.md
```
`docs/api.md` y `docs/convenciones.md` son los de **richelieu_dic**. Los de richelieu_calibration no están en este repositorio: viven en su propio repositorio y, como copia de solo lectura (de 2026-12-07), en el Contexto del Proyecto de Claude. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.

Aún por crear: `docs/decisiones.md` (registro de decisiones con fecha y motivo).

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
- App en Python con PySide6 y PyVista/VTK (aún sin código). Datos en HDF5 (`.rdic.h5`, formato 0.1).
- OpenCorr y DICe solo como referencia y validación cruzada, no como dependencia.
- Entorno: Windows, Visual Studio 2026 (MSVC 14.52, D-021), Intel i9, RTX 3080. Cálculo offline (objetivo orientativo: 60 s por estado). GPU solo si no se alcanzan los objetivos.

## Convenciones
Detalle en `docs/convenciones.md`. Resumen:
- Longitudes en mm, imagen en px, ángulos en radianes (también en el generador sintético, D-026), deformación adimensional en el código y µε en informes.
- Imagen: `x` = columna, `y` = fila; el centro del píxel `(fila r, columna c)` está en `(x = c, y = r)`.
- Descripción lagrangiana: `x = X + u(X)`, `H = ∂u/∂X`, `F = I + H`. Tracción positiva.
- Geometría 3D heredada de richelieu_calibration 2.4.1: marco global = cámara 1 = izquierda, `X2 = R·X1 + T` (se espera `T_x < 0`), Brown-Conrady `(k1, k2, p1, p2, k3)`.
- ZNSSD = `2 (1 − ZNCC)`, en [0, 4].
- Arrays del núcleo en `float64`; imágenes `uint16` sin pérdidas.
- Reproducibilidad: sin `-ffast-math` ni `-march=native`; `/fp:precise` en MSVC; semillas explícitas.
- `ruff`, línea de 110 caracteres.

## Requisitos clave (1σ, imágenes estáticas)
Desplazamiento en el plano ≤ 0,02 px (objetivo 0,01); fuera del plano ≤ 0,08 px; sesgo subpíxel ≤ 0,01 px; deformación ≤ 200 µε con VSG ≈ 75 px; extensómetro virtual de 50 mm ≤ 50 µε; reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %. Detalle en `docs/Etapa 0 — Requisitos metrológicos DIC 3D.md`. El VSG se informa siempre.

## Calibración (dependencia externa)
- richelieu_calibration es Python, con su repositorio y su API. Aquí solo se consume. Su `api.md`, su `convenciones.md` y su `decisiones.md` son copias de solo lectura en el Contexto del Proyecto (`richelieu calibration *.md`, copia de 2026-12-07, versión 2.4.1 con la 2.5.0 en desarrollo); si cambian, se reemplazan por la copia nueva y se revisa `docs/`. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.
- richelieu_dic 0.1.0 todavía no lee la calibración: el contrato de entrada está propuesto en `docs/api.md`, sección 5.
- Limitaciones de la calibración que afectan a los requisitos (D-020): la escala depende del paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente a R-C2 ≤ 100 ppm); la covarianza está decidida pero no se exporta; el `.npz` ya tiene `format_version = 1` desde la 2.4.0; el RMS no mide exactitud; las `std_*` son formales y optimistas; las referencias de longitud (cruz PONTOS de 2012, placa impresa) no tienen incertidumbre certificada; las DMK 38UX541 no tienen dataset; la convención del centro del píxel sigue abierta.
- Sus datos de prueba (tablero de ajedrez 9 × 7, 2448 × 2048 px) no son los de este sistema (círculos 21 × 17, 4504 × 4504 px). Falta el detector de dianas circulares.

## Reglas
- La API pública de richelieu_dic se anota en `docs/api.md` (sección 8); las decisiones, en `docs/decisiones.md`.
- Ninguna etapa se cierra sin cumplir su criterio de salida; ningún cambio sin criterio de aceptación escrito antes.
- Todo código lleva tests; di siempre qué se ha probado y qué no. Verificación: datos sintéticos con verdad de referencia, DIC Challenge, ensayos reales.
- Si una decisión choca con los requisitos, avísalo antes de seguir.
- La versión está en `CMakeLists.txt`, `pyproject.toml` y el respaldo de `richelieu_dic.__version__`: cambiarla en los tres.
- Tareas nuevas en modo Plan; revisar el diff; commits pequeños.
- Datos fuera de git. `.gitignore` ya excluye `build/`, `dist/`, `*.rdic.h5`, `salida/` y artefactos de Python, pero no imágenes ni los datos de los DIC Challenge: añadir su carpeta cuando exista.

## Puntos abiertos
1. Verificar con richelieu_calibration la convención del centro del píxel en `cornerSubPix` (en richelieu_dic está fijada en el código y en `docs/formato_proyecto.md`).
2. Traducción entre el marco del patrón de círculos y el marco de pose; marco de la probeta; resto en `docs/convenciones.md`, sección 9.
3. Valores de ruido de cámara del generador sintético (pozo lleno 10 000 e⁻, lectura 2,5 e⁻): orientativos, medir en las cámaras reales.

## Estado (23-11-2026)
Fase actual: 1, infraestructura y generador sintético. El plan marca también la 2 en curso, aunque solo existe ZNSSD. Etapa 0 completada.
- Código 0.1.0 en el repositorio. Los tests Python están en `src/tests/` (D-019); la CI aún no se ha ejecutado con esa ruta.
- Comprobado: test C++ compilado a mano con g++ (OK) y 36 tests pytest en Linux con Python 3.13; 4 omitidos por falta de la extensión compilada y de h5py.
- Windows (08-12-2026): T-01 a T-14 de `docs/plan_etapa1.md` hechas (núcleo con MSVC de VS 2026, D-021; extensión compilada, D-022; formas de entrada, D-023; `append_frames` atómico, D-024; `new_result` sin colisiones; serie sintética en `.rdic.h5`; R-D5 con doble ejecución; 82 tests pytest con `RDIC_REQUIRE_CORE=1` (79 en la CI), 0 omitidos; CI en verde en Ubuntu y Windows con Python 3.10–3.13, D-025). Generador en radianes (D-026); API pública definida (D-027). Pendiente: T-15 (cierre).
Ver el plan en `docs/`. Actualizar este apartado al cerrar cada etapa.
