# Plan de la etapa 1 — Infraestructura y generador sintético

**Fecha:** 2026-12-07 · **Etapa:** 1 · **Estado:** completada (2026-12-08, versión 0.2.0) · **Código de partida:** 0.1.0 (commit `9d23fc1`; desde entonces solo cambian documentos)

Documento de trabajo para ejecutar y cerrar la etapa 1 con Claude Code. Concreta la fila de la etapa 1 del
`Plan de desarrollo — Aplicación DIC 3D.md`, cuyo criterio de salida es «Compilación, tests y CI funcionando».

- Requisitos: `Etapa 0 — Requisitos metrológicos DIC 3D.md` (R-D5 se verifica por primera vez en esta etapa).
- Decisiones: `decisiones.md` (D-001 a D-029; pendientes P-1 a P-11).
- API: `api.md` (§0 «Qué está comprobado», §4.2 `Project`, §8 registro de cambios).
- Formato: `formato_proyecto.md`.

## 1. Cómo usar este documento

- Cada tarea tiene un identificador `T-NN`, las condiciones de salida que cubre (`C-N`), sus dependencias, los
  ficheros que toca, el criterio de aceptación y cómo se verifica. El criterio de aceptación se escribe **antes**
  del cambio (regla de `CLAUDE.md`).
- Una tarea = una sesión de Claude Code en modo Plan = uno o varios commits pequeños.
- Al terminar una tarea: marcar su casilla, rellenar una fila en §9 (registro de ejecución) y decir qué se ha
  probado y qué no, con la salida de los comandos.
- Las tareas marcadas **[usuario]** necesitan una acción o decisión del usuario (cuenta de GitHub, decisión de
  diseño). Las marcadas **[Windows]** se ejecutan en el PC con Windows y Visual Studio 2026 (D-021).
- Si una tarea choca con un requisito o una decisión vigente, se para y se avisa antes de seguir.

## 2. Estado de partida (07-12-2026)

| Elemento | Estado | Evidencia |
| --- | --- | --- |
| Estructura del repositorio y CMake | Hecho | D-013, D-019 |
| Generador sintético | Hecho y probado en Linux | D-014; 36 tests pytest |
| Núcleo C++ (ZNSSD, ZNCC) | Compilado a mano con g++ en Linux; **nunca con CMake, ctest ni MSVC** | `api.md` §0 |
| Extensión pybind11 (`richelieu_dic._core`) | **Nunca compilada**; `HAVE_CORE` nunca ha valido `True` | `api.md` §0 |
| Tests Python | 36 pasan, **4 omitidos** (2 por falta de extensión, 2 por falta de h5py) | Registro de avance, 23-11-2026 |
| Formato `.rdic.h5` 0.1 | **Nunca ejecutado** con h5py | `api.md` §0 y §4.2 |
| CI (`.github/workflows/ci.yml`) | **Nunca ejecutada**: el repositorio local no tiene remoto | `git remote -v` vacío |
| Windows / VS 2022 / `/fp:precise` | **Nada probado** | `api.md` §0 |
| R-D5 (reproducibilidad bit a bit) | Solo test de series reproducibles; sin doble ejecución con hash | D-015 |

## 3. Criterio de salida

La etapa 1 se cierra cuando se cumplen **todas** estas condiciones, con la evidencia registrada en §9.

| ID | Condición | Cómo se verifica | Tareas |
| --- | --- | --- | --- |
| C-1 | El núcleo C++ compila con CMake y MSVC de VS 2026 (D-021) en Release, sin avisos de `/W4` en código propio, y `ctest` pasa | `cmake -S . -B build\cpp -DRDIC_BUILD_PYTHON=OFF`, `cmake --build build\cpp --config Release`, `ctest --test-dir build\cpp -C Release --output-on-failure` | T-01 |
| C-2 | La extensión se compila e importa en Windows | `python -m pip install -e ".[dev]"` y `python -c "import richelieu_dic.core as c; print(c.HAVE_CORE, c._core.version())"` imprime `True` y la versión de `pyproject.toml` | T-02 |
| C-3 | Todos los tests Python pasan con **0 omitidos** en Windows (local) y en Linux; C++ coincide con la referencia NumPy con tolerancia relativa 1e-12 | `RDIC_REQUIRE_CORE=1 python -m pytest -ra` | T-03, T-04 |
| C-4 | `Project` funciona con h5py, incluida una serie sintética completa con verdad de referencia, y no deja el fichero incoherente ante errores de entrada | Tests de `test_io.py` y `test_project_synthetic.py` | T-05 a T-08 |
| C-5 | La CI de GitHub Actions está en verde en Ubuntu y Windows (job C++ y job Python con toda la matriz), sin tests omitidos | Enlace al run en §9 | T-10 a T-12 |
| C-6 | R-D5: dos ejecuciones con la misma semilla dan imágenes, datasets HDF5 y resultados del núcleo idénticos bit a bit | `test_reproducibility.py`, ejecutado también por la CI | T-09 |
| C-7 | Documentación al día: Plan, `api.md`, `decisiones.md`, `CLAUDE.md` y este documento reflejan lo verificado | Revisión del diff de cierre | T-15 |

Las decisiones P-1 y P-6 (T-13, T-14) no son condición de salida, pero se recomienda cerrarlas en esta etapa
porque la etapa 2 amplía la API de `synthetic` y de `core`.

## 4. Decisiones previas del usuario

Bloquean las tareas indicadas. Cada una, al decidirse, se registra como entrada nueva en `decisiones.md`
(la siguiente libre es D-030).

| ID | Cuestión | Recomendación | Bloquea |
| --- | --- | --- | --- |
| DE-1 | Plataforma y repositorio remoto para la CI (**decidida: D-028**, GitHub privado, rama `main`) | Repositorio **privado** en GitHub (la CI ya está escrita para GitHub Actions). Los minutos de Windows cuentan doble en la cuota gratuita; con esta matriz cabe sin problema | T-10 a T-12 |
| DE-2 | Versión mínima de Python: `requires-python = ">=3.10"`, pero la matriz de la CI empieza en 3.11 (**decidida: D-025**, añadir 3.10) | Añadir 3.10 a la matriz (coincide con las instrucciones del proyecto: Python ≥ 3.10) | T-11 |
| DE-3 | Modo de instalación editable con C++ (**decidida: D-022**, repetir `pip install -e`) | Repetir `pip install -e ".[dev]"` tras cada cambio C++ (lo que ya dice `CLAUDE.md`). Alternativa: `editable.rebuild = true` con `--no-build-isolation`, más rápido pero exige tener las dependencias de compilación en el entorno | T-02 |
| DE-4 | Forma de las entradas de `_core.znssd`/`zncc`: hoy solo se comprueba el número de elementos (**decidida: D-023**, aceptar formas distintas) | Aceptar formas distintas con igual número de elementos (como la referencia NumPy, que aplana) y fijarlo con un test y en `api.md` | T-04 |
| DE-5 | P-1: grados o radianes en el generador sintético (**decidida: D-026**, radianes) | Radianes (D-018): `Affine.from_strain(..., rotation=...)` y `Affine.rotation(angle, ...)`, sin alias en grados (no hay usuarios externos) | T-13 |
| DE-6 | P-6: qué cuenta como API pública (**decidida: D-027**, se confirma con dos precisiones) | Confirmar la propuesta de `api.md` §1 | T-14 |
| DE-7 | Versión al cerrar la etapa (**decidida: D-029**, 0.2.0) | 0.2.0 si entran cambios de API (T-06, T-07, T-13); 0.1.1 si no | T-15 |

## 5. Tareas

### Bloque A — Núcleo C++ y extensión en Windows

#### [x] T-01 · Núcleo C++ con CMake, MSVC y ctest **[Windows]**
- **Cubre:** C-1 · **Depende de:** nada.
- **Ficheros:** `CMakeLists.txt`, `cpp/src/core.cpp`, `cpp/include/rdic/core.hpp`, `cpp/tests/test_core.cpp` (solo si hay avisos que corregir).
- **Pasos:**
  1. En un *Developer PowerShell for VS 2026* (CMake ≥ 4.2, D-021), configurar, compilar y ejecutar `ctest` con los comandos de C-1.
  2. Comprobar que `/W4 /permissive- /fp:precise` llegan a la línea de compilación (`cmake --build build\cpp --config Release -- /v:n` o el `.vcxproj`).
  3. Corregir los avisos de código propio (probables: conversiones `size_t`/`double`). No desactivar avisos globalmente.
- **Aceptación:** `ctest` 100 % OK; cero avisos en `cpp/src` y `cpp/tests`; `/fp:precise` presente; sin `/arch` ni opciones de *fast math*.
- **Registro:** versión de MSVC, de CMake y salida de `ctest`.

#### [x] T-02 · Extensión pybind11 con scikit-build-core **[Windows]**
- **Cubre:** C-2 · **Depende de:** T-01, DE-3.
- **Ficheros:** `pyproject.toml`, `CMakeLists.txt`, `cpp/bindings/module.cpp` (solo si falla), `README.md` y `CLAUDE.md` (modo editable elegido).
- **Pasos:**
  1. Entorno virtual limpio con Python ≥ 3.10.
  2. `python -m pip install -e ".[dev]"`; si CMake no encuentra MSVC, ejecutar desde el Developer PowerShell.
  3. Comprobar que el `.pyd` queda en `richelieu_dic/` y que `HAVE_CORE` es `True`.
  4. Comprobar que `_core.version()`, `pyproject.toml`, `CMakeLists.txt` y `richelieu_dic.__version__` coinciden (D-013).
- **Aceptación:** el comando de C-2 imprime `True 0.1.0`; `richelieu_dic.__version__ == "0.1.0"` (no `0.1.0+src`).
- **Registro:** versiones de Python, pybind11, scikit-build-core y salida del comando.

### Bloque B — Tests sin omisiones

#### [x] T-03 · Ejecución completa y modo estricto `RDIC_REQUIRE_CORE`
- **Cubre:** C-3 · **Depende de:** T-02.
- **Ficheros:** `src/tests/conftest.py` (nuevo), `src/tests/test_core.py`, `README.md`.
- **Problema:** si la extensión no compila, los tests de C++ se omiten y la ejecución sale en verde.
- **Cambio:** con la variable de entorno `RDIC_REQUIRE_CORE=1`, un `conftest.py` hace fallar la sesión si `core.HAVE_CORE` es `False` o si `h5py` no se puede importar. Sin la variable, el comportamiento actual no cambia (útil en Linux sin compilar).
- **Aceptación:**
  - Con `RDIC_REQUIRE_CORE=1` y la extensión compilada: todos los tests pasan, **0 omitidos**.
  - Test del propio mecanismo: con `RDIC_REQUIRE_CORE=1` y `HAVE_CORE` forzado a `False` (monkeypatch o subproceso), la sesión falla.
  - `test_cpp_matches_reference` pasa con `rel=1e-12`.
- **Registro:** salida de `pytest -ra` (número de tests, 0 omitidos).

#### [x] T-04 · Forma de las entradas en los bindings **[usuario: DE-4]**
- **Cubre:** C-3 · **Depende de:** T-02, DE-4.
- **Ficheros:** `src/tests/test_core.py`, `cpp/bindings/module.cpp` (solo si se decide rechazar formas distintas), `docs/api.md` §2 y §8.
- **Aceptación (con la recomendación de DE-4):** test que comprueba que `(4, 4)` frente a `(16,)` da el mismo valor en C++ y en la referencia; test de que tamaños distintos lanzan `ValueError` en ambos; comportamiento descrito en `api.md` §2.

### Bloque C — Formato HDF5

#### [x] T-05 · `Project` con h5py
- **Cubre:** C-4 · **Depende de:** T-02 (entorno con h5py).
- **Ficheros:** ninguno si pasa; `src/richelieu_dic/io/project.py` si falla.
- **Aceptación:** `test_project_roundtrip` y `test_project_rejects_non_uint16` pasan en Windows y Linux.

#### [x] T-06 · `append_frames` atómico ante `timestamps` erróneos (resuelve P-10)
- **Cubre:** C-4 · **Depende de:** T-05.
- **Ficheros:** `src/richelieu_dic/io/project.py`, `src/tests/test_io.py`, `docs/api.md` §4.2 y §8, `docs/decisiones.md` (P-10 pasa a entrada D-NNN).
- **Problema:** `append_frames` amplía y escribe `/images/<cam>` antes de comprobar `timestamps`; si su longitud no es `N`, el fichero queda con más imágenes que marcas de tiempo.
- **Cambio:** validar `timestamps` (forma `(N,)`, convertible a `float64`) antes de tocar ningún dataset; `ValueError` si no cuadra.
- **Aceptación:** test que añade 2 imágenes, intenta añadir 2 más con 1 marca de tiempo, recibe `ValueError` y comprueba que `n_frames == 2` y que `cam0_timestamps` tiene longitud 2. Los tests existentes siguen pasando.

#### [x] T-07 · Numeración de `new_result` sin colisiones
- **Cubre:** C-4 · **Depende de:** T-05.
- **Ficheros:** `src/richelieu_dic/io/project.py`, `src/tests/test_io.py`, `docs/api.md` §4.2 y §8.
- **Problema:** el índice se calcula contando grupos `<kind>_*`. Si se borra `dic2d_001` de tres resultados, el siguiente intenta crear `dic2d_002`, que ya existe, y h5py lanza error.
- **Cambio:** índice = máximo índice existente + 1 (ignorando nombres que no sigan `<kind>_<nnn>`).
- **Aceptación:** test con tres resultados, borrado del intermedio y creación de uno nuevo, que debe llamarse `dic2d_003`.

#### [x] T-08 · Serie sintética completa en `.rdic.h5`
- **Cubre:** C-4 · **Depende de:** T-05.
- **Ficheros:** `src/tests/test_project_synthetic.py` (nuevo).
- **Contenido:** generar una serie pequeña (p. ej. 128 × 128 px, referencia + 3 estados de tracción con `Affine.from_strain`) con `generate_series` y semilla fija; guardarla con `append_frames`, `set_ground_truth` (deformación con `describe()` y generador con semilla y parámetros) y `set_signal`; cerrar, reabrir con `Project.open` y comprobar:
  - imágenes idénticas a las generadas (`np.array_equal`);
  - `deformation_from_dict(...)` reconstruye la deformación y `ground_truth()` da `u`, `v` y `grad` iguales a la original con tolerancia 1e-12 en una rejilla de puntos;
  - atributos de raíz `format = "richelieu_dic"`, `format_version = "0.1"` y procedencia presente.
- **Aceptación:** el test pasa en Windows y Linux.

### Bloque D — Reproducibilidad (R-D5)

#### [x] T-09 · Doble ejecución bit a bit
- **Cubre:** C-6 · **Depende de:** T-02, T-05.
- **Ficheros:** `src/tests/test_reproducibility.py` (nuevo); `docs/decisiones.md` (verificación de D-015).
- **Contenido:**
  1. `generate_series` dos veces con la misma semilla: SHA-256 de cada imagen idéntico.
  2. Guardar la serie en dos `.rdic.h5` distintos: SHA-256 de cada dataset de imágenes y de verdad de referencia idéntico. **No** se compara el fichero completo: la procedencia lleva la fecha UTC y HDF5 guarda metadatos internos.
  3. `_core.znssd` y `_core.zncc` dos veces sobre los mismos arrays: igualdad exacta (`==`, no `approx`).
  4. Imagen k de una serie de longitud 3 idéntica a la imagen k de una serie de longitud 5 con la misma semilla (D-015).
- **Aceptación:** el test pasa en local y en la CI (Linux y Windows). R-D5 solo exige la misma máquina; la igualdad entre sistemas no se exige.

### Bloque E — Integración continua

#### [x] T-10 · Repositorio remoto y primer push **[usuario: DE-1]**
- **Cubre:** C-5 · **Depende de:** DE-1.
- **Pasos:** crear el repositorio privado en GitHub; `git remote add origin ...`; `git push -u origin master` (o renombrar la rama a `main` antes, si se prefiere; anotarlo). Comprobar antes que `.gitignore` excluye `build/`, `salida/` y cualquier dato de los DIC Challenge.
- **Aceptación:** el repositorio remoto contiene los commits locales; Actions arranca solo.

#### [x] T-11 · Ajustes de `ci.yml`
- **Cubre:** C-5, C-6 · **Depende de:** T-03, DE-2.
- **Ficheros:** `.github/workflows/ci.yml`.
- **Cambios:**
  1. Matriz de Python según DE-2 (recomendado: 3.10, 3.11, 3.12 y 3.13).
  2. `RDIC_REQUIRE_CORE: "1"` como variable de entorno del paso de tests.
  3. Paso `ruff check src examples` en un job ligero (solo Ubuntu, una versión de Python). Corregir lo que salga en un commit aparte.
  4. `test_reproducibility.py` ya entra con `pytest`; no hace falta paso propio.
- **Aceptación:** el YAML es válido y los cambios están en un commit propio.

#### [x] T-12 · CI en verde
- **Cubre:** C-5 · **Depende de:** T-10, T-11 y todas las tareas de código anteriores.
- **Aceptación:** run en verde en `ubuntu-latest` y `windows-latest`, job C++ y job Python con toda la matriz, 0 tests omitidos, `ruff` sin errores. Enlace del run en §9.

### Bloque F — Decisiones pendientes que conviene cerrar ahora

#### [x] T-13 · Ángulos en radianes en el generador (resuelve P-1) **[usuario: DE-5]**
- **Cubre:** coherencia con D-018 (no es condición de salida) · **Depende de:** DE-5, T-03.
- **Ficheros:** `src/richelieu_dic/synthetic/deformation.py` (`Affine.from_strain(rotation_deg=...)`, `Affine.rotation(angle_deg)`), `src/tests/test_deformation.py`, `src/tests/test_render.py`, `examples/generar_serie_traccion.py` (si los usa), `docs/api.md` §3.3 y §8, `docs/convenciones.md` §1, `docs/decisiones.md` (D-018 sin excepción abierta; nueva entrada), `CLAUDE.md` (Convenciones).
- **Aceptación:** no queda ningún parámetro `*_deg` en `src/` ni `examples/` (`grep -rn "_deg" src examples` vacío); test de equivalencia: `Affine.rotation(np.pi / 2)` gira `(1, 0)` a `(0, 1)` respecto al centro; `describe()` y `deformation_from_dict` siguen haciendo el viaje de ida y vuelta.

#### [x] T-14 · Definición de API pública (resuelve P-6) **[usuario: DE-6]**
- **Depende de:** DE-6.
- **Ficheros:** `docs/api.md` §1, `docs/decisiones.md`.
- **Aceptación:** §1 deja de decir «propuesta, por confirmar»; nueva entrada D-NNN; P-6 marcado como resuelto.

### Bloque G — Cierre

#### [x] T-15 · Documentación y cierre de la etapa
- **Cubre:** C-7 · **Depende de:** todas las anteriores que entren en la etapa.
- **Ficheros y cambios:**
  - `Plan de desarrollo — Aplicación DIC 3D.md`: marcar las tareas de la etapa 1, pasar la etapa 1 a «Completada», fila en el registro de avance. Revisar el estado de la etapa 2, que figura «En curso» sin ninguna tarea hecha: pasarla a «Pendiente» o marcar «Criterio ZNSSD» si se da por validado con C-3.
  - `api.md`: §0 «Qué está comprobado» con lo verificado (Windows, MSVC, extensión, h5py, CI) y §8 con los cambios de API.
  - `decisiones.md`: verificaciones de D-002, D-003, D-015 y D-019 actualizadas; entradas nuevas de DE-1 a DE-7 que se hayan decidido; P-1, P-6 y P-10 resueltos si procede.
  - `CLAUDE.md`: quitar «Aún por crear: `docs/decisiones.md`» (ya existe), añadir `plan_etapa1.md` a la estructura, actualizar «Estado» y, si cambia, el modo editable.
  - Versión según DE-7 en los tres sitios (`CMakeLists.txt`, `pyproject.toml`, respaldo de `__version__`).
  - Este documento: estado «Completada» y §9 completo.
- **Aceptación:** todas las condiciones C-1 a C-7 con evidencia en §9; diff revisado por el usuario.

### Opcional (no es condición de salida)

#### [ ] T-16 · Coste de una imagen de tamaño real en `.rdic.h5`
- Escribir y leer una imagen sintética de 4504 × 4504 px en `uint16` (12 bit) con la compresión actual (gzip 4 + shuffle) y medir tamaño y tiempo. Sirve para dimensionar R-D2 (≈ 81 MB por par sin comprimir) y la etapa 8. Se registra en §9; no es un test de la suite.

## 6. Orden recomendado

```
DE-1..DE-7 (decisiones, en paralelo con todo)
T-01 → T-02 → T-03 → T-04
              ├──→ T-05 → T-06, T-07, T-08
              └──→ T-09
T-10 (en cuanto exista DE-1; puede ir al principio)
T-11 → T-12 (tras el código de los bloques B, C y D)
T-13, T-14 (tras T-03)
T-15 (al final)
```

T-01 y T-02 son las de más riesgo (primera combinación Python + C++ en Windows) y van primero. T-10 puede
adelantarse: tener la CI corriendo desde el principio detecta pronto los fallos de Linux frente a Windows.

## 7. Fuera de alcance

No entran en la etapa 1, aunque aparezcan en documentos relacionados:

- IC-GN, interpolación, estimación inicial y cualquier función de correlación (etapa 2).
- Guardar el patrón de speckle completo con la verdad de referencia (P-7, etapa 2).
- Valores reales de ruido de las DMK 38UX541 (P-9, etapa 2).
- Verificación del centro del píxel frente a la calibración (D-016, etapas 2–3).
- Lector del `.npz` de calibración, D-020 y P-11 (etapa 3).
- Esquema definitivo de `.rdic.h5` (P-5, etapas 3 y 4).

## 8. Reglas para la ejecución con Claude Code

- Leer antes `CLAUDE.md`, este documento y la tarea concreta; empezar en modo Plan.
- Escribir el criterio de aceptación (el de la tarea o uno más preciso) antes de cambiar código.
- Código como ficheros completos y con tests; los tests Python en `src/tests/`, los C++ en `cpp/tests/`.
- Todo algoritmo nuevo del núcleo, primero en NumPy (`_ref`) y la versión C++ validada contra él (D-002). En esta etapa no se añade ninguno.
- Sin `-ffast-math`, `-march=native` ni `/arch` adicionales; `/fp:precise` en MSVC (D-015).
- Commits pequeños, uno por tarea o subtarea, con mensajes que citen el `T-NN`.
- Cambios de API en `api.md` §8; decisiones en `decisiones.md` como entradas nuevas (nunca se borra una entrada).
- richelieu_calibration no se edita desde este repositorio (D-017).
- Al terminar cada tarea, informar con claridad de qué se ha probado (con la salida de los comandos) y qué no.

## 9. Registro de ejecución

Una fila por tarea terminada o por evidencia de una condición de salida, la más reciente arriba.

| Fecha | Tarea | Condición | Entorno | Resultado y evidencia | Pendiente |
| --- | --- | --- | --- | --- | --- |
| 08-12-2026 | T-15 (CI final) | C-5, C-6 con 0.2.0 | GitHub Actions, run #8, commit `4eee884`: https://github.com/PabloVen/claude_dic/actions/runs/48082110398 | **Success** en 2 min 12 s, 11 jobs. Comprobado en el registro: `82 passed` con Ubuntu y Python 3.10.22 y con Windows y Python 3.13.17 (los demás jobs en verde, sin abrir su registro). Etiqueta `Version-0.2.0` (ligera, como `Version-0.1.0`) sobre `4eee884`, subida a `origin`. Diff de cierre revisado por el usuario | — |
| 08-12-2026 | T-15 | C-7 y resumen C-1 a C-7 | Windows 11 y GitHub Actions | Versión 0.2.0 en `CMakeLists.txt`, `pyproject.toml` y respaldo de `__version__` (D-029). Tras reinstalar: `True 0.2.0` y `__version__` = `0.2.0`; `82 passed` con `RDIC_REQUIRE_CORE=1`; `ruff` sin avisos; `ctest` 1/1 y 0 avisos. Documentación al día: Plan de desarrollo (etapa 1 completada, etapa 2 pendiente, registro), `api.md` (§0, §1, §8 con versión 0.2.0), `decisiones.md` (D-028, D-029; verificaciones de D-002, D-003, D-015 y D-019), `convenciones.md`, `CLAUDE.md` e `instrucciones_proyecto.md`. **Resumen:** C-1 T-01; C-2 T-02 (y T-15 con 0.2.0); C-3 T-03, T-04 y CI; C-4 T-05 a T-08 y CI; C-5 T-10 a T-12 (https://github.com/PabloVen/claude_dic/actions/runs/48004981388); C-6 T-09 y CI; C-7 este cierre | CI del commit de cierre (tras el push) y revisión del diff por el usuario. T-16 opcional no hecha |
| 08-12-2026 | T-14 | — | — | DE-6 → D-027: se confirma `api.md` §1 con dos precisiones (`core` es un módulo: cuentan sus nombres sin `_` inicial; `FORMAT_NAME`/`FORMAT_VERSION` de `io.project` no son API). §1 deja de decir «propuesta, por confirmar»; P-6 resuelto; fila en `api.md` §8 | — |
| 08-12-2026 | T-13 | — (coherencia con D-018) | Windows 11, Python 3.11.9 | DE-5 → D-026. `Affine.from_strain(rotation=...)` y `Affine.rotation(angle)` en radianes, sin alias. 3 tests nuevos escritos antes (fallaban); los existentes pasan los mismos ángulos con `np.deg2rad`. `grep -rn "_deg" src examples` vacío. `RDIC_REQUIRE_CORE=1 pytest -ra`: `82 passed`, 0 omitidos; `ruff` sin avisos; `examples/generar_serie_traccion.py --size 128` funciona. `api.md` §3.3 y §8, `convenciones.md` §1 y §9, D-018 y P-1, `CLAUDE.md` | CI con este cambio (próximo push) |
| 08-12-2026 | T-12 | C-5, C-6 (Linux y Windows) | GitHub Actions, run #7, commit `77e0da1`: https://github.com/PabloVen/claude_dic/actions/runs/48004981388 | **Success** en 2 min 34 s, 11 jobs. Python (`RDIC_REQUIRE_CORE=1`): `79 passed`, 0 omitidos en los 8 jobs: Ubuntu con 3.10.22, 3.11.18, 3.12.16 y 3.13.18; Windows con 3.10.11, 3.11.9, 3.12.10 y 3.13.17 (incluye `test_reproducibility.py`). C++ Windows: `Visual Studio 18 2026`, MSVC 19.52.37029 (el mismo que en local, D-021), sin avisos C4xxx, `ctest` 1/1. C++ Ubuntu: compila y `ctest` 1/1. `ruff`: `All checks passed!`. Avisos no bloqueantes: Node.js 20 obsoleto en `actions/checkout@v4` y `actions/setup-python@v5`; `CMAKE_BUILD_TYPE` sin usar con el generador multiconfiguración de VS | Subir de versión mayor `checkout`/`setup-python` cuando haga falta. Los avisos de Ubuntu (g++) no se han revisado línea a línea |
| 08-12-2026 | T-10 | C-5 | GitHub, `origin` = `github.com/PabloVen/claude_dic` (privado), rama `main` | El remoto ya existía y el usuario había subido hasta `1f2661d`; `git push origin main` sube `1f2661d..77e0da1`. Actions arranca solo con cada push: runs #1 a #7, todos en verde (los #1 a #6 con el `ci.yml` anterior). `.gitignore` excluye `build/`, `salida/` y `datasets/` | — |
| 08-12-2026 | T-11 | C-5, C-6 (preparación) | Windows 11, ruff 0.17.6, PyYAML | DE-2 → D-025. Commit aparte con las correcciones de `ruff check src examples` (9 avisos: 6 UP037, 1 UP035, 1 RUF022 corregidos; RUF046 con `noqa` justificado); 79 tests siguen pasando. `ci.yml`: matriz 3.10–3.13, `RDIC_REQUIRE_CORE: "1"` en el paso de tests, job `lint` con `ruff==0.17.6`. YAML válido (PyYAML) | Python 3.10 sin probar en local. T-10: el remoto ya existe, pero los commits de la etapa no están subidos; la CI no se ha visto ejecutarse (sin `gh`) |
| 08-12-2026 | T-09 | C-6 (Windows) | Windows 11, MSVC 19.52, Python 3.11.9, NumPy 2.4.6, h5py 3.16.0 | `src/tests/test_reproducibility.py` (6 tests): (1) dos `generate_series` con la misma semilla dan SHA-256 iguales y con otra semilla, distintos; (2) dos `.rdic.h5`: SHA-256 de `images/cam0`, `cam0_timestamps` y de los atributos de verdad de referencia iguales, e iguales a lo generado; (3) `_core.znssd`/`zncc` repetidos y sobre copias: `==`; (4) imagen k de una serie de 3 = la de una de 5. Además, dos procesos Python distintos ejecutan todo (generar, guardar, releer, correlacionar) y dan los mismos 25 resultados. `RDIC_REQUIRE_CORE=1 pytest -ra`: `79 passed`, 0 omitidos (≈ 9 s). D-015 y `convenciones.md` §8 actualizados | C-6 en la CI (T-11/T-12) |
| 08-12-2026 | T-08 | C-4 | Windows 11, Python 3.11.9, h5py 3.16.0, HDF5 2.0.0 | `src/tests/test_project_synthetic.py`: serie 128 × 128 (referencia + 3 estados de tracción, exx = 0,001–0,003, ν = 0,33, semilla 20261208) guardada con `append_frames`, `set_ground_truth` y `set_signal`, reabierta con `Project.open`: imágenes `uint16` idénticas (`np.array_equal`), `u`, `v` y `grad` reconstruidos con `deformation_from_dict` iguales con `rtol = atol = 1e-12` en una rejilla de 15 × 15 puntos, diccionario del generador igual, atributos `format`, `format_version` y procedencia presentes. Sin cambios en `project.py`. `RDIC_REQUIRE_CORE=1 pytest -ra`: `73 passed`, 0 omitidos | C-4 en Linux en la CI. `FORMAT_NAME`/`FORMAT_VERSION` no se exportan desde `richelieu_dic.io` (el test los importa de `io.project`) |
| 08-12-2026 | T-07 | C-4 | Windows 11, Python 3.11.9, h5py 3.16.0 | Tests escritos antes del cambio (2, fallaban): tras borrar `dic2d_001` de tres, el siguiente es `dic2d_003`; los nombres que no siguen `<kind>_<nnn>` (`dic2d_extra`, `dic2d_7b`) y los de otro `kind` (`dic2d_x_005`) no cuentan. `new_result` usa máximo índice + 1 con `re.fullmatch` | Linux en la CI |
| 08-12-2026 | T-06 | C-4 | Windows 11, Python 3.11.9, h5py 3.16.0, HDF5 2.0.0 | Tests escritos antes del cambio: 6 de 8 fallaban (`DID NOT RAISE` incluido: un escalar o una lista de longitud 1 se repetía en las N imágenes). `append_frames` valida `frames` y `timestamps` (forma `(N,)`, `float64`) antes de escribir (D-024, resuelve P-10). `RDIC_REQUIRE_CORE=1 pytest -ra`: `70 passed`, 0 omitidos. `ruff` en `project.py`: 2 avisos UP037 previos (comillas en `-> "Project"`), para T-11 | Linux en la CI |
| 08-12-2026 | T-05 | C-4 (Windows) | Windows 11, h5py 3.16.0, HDF5 2.0.0, NumPy 2.4.6 | Sin cambios: `test_project_roundtrip` y `test_project_rejects_non_uint16` pasan (`test_io.py`: 4 passed, con `RDIC_REQUIRE_CORE=1`) | Linux en la CI |
| 08-12-2026 | T-04 | C-3 (Windows) | Windows 11, Python 3.11.9, extensión de T-02 | DE-4 → D-023: se aceptan formas distintas con igual número de elementos; sin cambios de código. Tests nuevos en `test_core.py` (18): referencia y C++ dan con `(4, 4)` frente a `(16,)` (y otros dos pares) exactamente el mismo valor que con los arrays aplanados, C++ igual a la referencia con `rel=1e-12`; tamaños distintos lanzan `ValueError` en la referencia, en `core.znssd`/`zncc` y en `_core`. `RDIC_REQUIRE_CORE=1 pytest -ra`: `63 passed`, 0 omitidos. `ruff` sin errores. `api.md` §2 y §8 | Linux en la CI |
| 08-12-2026 | T-03 | C-3 (Windows) | Windows 11, Python 3.11.9, NumPy 2.4.6, h5py 3.16.0, pytest 9.2.0, extensión de T-02 | `src/tests/conftest.py`: con `RDIC_REQUIRE_CORE=1` la sesión termina con `pytest.exit` (código 4) si `HAVE_CORE` es `False` o falta h5py. `src/tests/test_require_core.py` (5 tests, en subproceso): falla con extensión, h5py o ambos ausentes; sin la variable o con `0`, pasa. `RDIC_REQUIRE_CORE=1 pytest -ra`: `45 passed`, 0 omitidos; `test_cpp_matches_reference` pasa con `rel=1e-12`. Prueba manual con `HAVE_CORE=False`: salida 4, `RDIC_REQUIRE_CORE=1 y falta: extensión C++ richelieu_dic._core (HAVE_CORE = False)`. `ruff` sin errores en los dos ficheros nuevos | C-3 en Linux pendiente (CI, T-11/T-12). La CI aún no define la variable (T-11) |
| 08-12-2026 | T-02 | C-2 | Windows 11, venv limpio con Python 3.11.9, scikit-build-core 1.1.2, pybind11 3.1.0, CMake 4.5.1 (PyPI), MSVC 19.52.37029 | Primer intento fallido: scikit-build-core usó el CMake 3.31.1 del sistema (`Building for: NMake Makefiles`, `CMAKE_CXX_COMPILER not set`). Con `cmake.version = ">=4.2"` (D-022): `module.cpp` con `/fp:precise`, `0 Advertencia(s)`. Comando de C-2: `True 0.1.0`; `__version__` = `0.1.0`; `.pyd` en `.venv\Lib\site-packages
ichelieu_dic\_core.cp311-win_amd64.pyd`. Además `pytest`: `40 passed` (sin omitidos, aún sin `RDIC_REQUIRE_CORE`) | C-2 cumplida. La versión de `CMakeLists.txt` (0.1.0) coincide. El `.pyd` no queda en `src/richelieu_dic/` sino en `site-packages` (modo editable) |
| 08-12-2026 | T-01 | C-1 | Windows 11, VS Community 2026 18.12, MSVC 19.52.37029 (14.52), SDK 10.0.26100, CMake 4.3.1-msvc1 (el de VS) | Compilación Release desde cero: `0 Advertencia(s), 0 Errores`. `CL.exe` con `/W4 /permissive- /fp:precise`, sin `/arch` ni *fast math*. `ctest`: `100% tests passed, 0 tests failed out of 1` (`test_core: OK`). El CMake del sistema (3.31.1) no sirve con VS 2026: D-021. `ctest` tarda ≈ 10 s y el ejecutable 0,02 s (arranque del proceso, no el test) | C-1 cumplida. T-02 debe resolver qué CMake usa scikit-build-core |
| 07-12-2026 | — | — | — | Creado este documento. Ninguna tarea ejecutada | Todo |
