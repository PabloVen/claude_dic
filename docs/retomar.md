# Cómo retomar la etapa 2 en una conversación nueva

Estado al 11-12-2026, tras la T-15 (subida a `origin/main`). Este documento
complementa a `CLAUDE.md` (que se carga solo) con lo que no está en él: el flujo de trabajo de cada tarea y los
detalles prácticos del entorno. Las reglas generales están en `docs/plan_etapa2.md` §9.

## 1. Dónde está cada cosa

| Qué | Dónde |
| --- | --- |
| Plan de la etapa, tareas y criterios | `docs/plan_etapa2.md` (§6 tareas, §7 orden, §10 registro, Anexo A especificación, Anexo B campañas) |
| Resultados de las campañas | `docs/validacion_etapa2.md` (§2 E-11, §3 E-10, §11 E-13) |
| Decisiones | `docs/decisiones.md`; las de la etapa 2 son D-030 a D-050. **Siguiente libre: D-051** |
| API | `docs/api.md` (§2 núcleo 2D, §2.6 `correlate`, §8 historial de cambios, §9 API propuesta) |
| Estado resumido | `CLAUDE.md`, apartado «Estado» |

## 2. Siguiente tarea: T-16 (gradiente por ajuste de plano)

- Especificación en `plan_etapa2.md` §6: `plane_fit_gradient_ref(result, n_w)` en `dic2d/strain.py` (nuevo),
  ajuste por mínimos cuadrados de `u` y `v` en ventanas de `n_w × n_w` POI; `NaN` si falta algún POI de la
  ventana; tensores con `synthetic.strain_tensors`. **No se exporta** desde `dic2d` (no es API; la API de
  deformaciones es de la etapa 5).
- Entrada: un `Dic2DResult` (T-15, `api.md` §2.6): `x`, `y` en orden de filas, `grid_shape = (ny, nx)`,
  `status` y `p` (`NaN` donde `status ≠ 0`). VSG con `dic2d.vsg(subset, step, n_w)`.
- Aceptación: exacta (1e-12) con campos afines; σ del gradiente = `σ/(s·√(n²(n²−1)/12))` ≈ 89 µε a ±3 % con
  σ = 0,01 px, paso 8 y ventana 7 (Monte Carlo con 10⁴ ventanas); VSG informado en px (y en mm si hay escala).
- Independiente y posible en cualquier momento: T-29 (error del generador, antes de las campañas E-1 a E-5).
  Después de T-16: T-17, T-18, T-21, T-25 (dependen de T-15).

## 3. Estado del código relevante

- `src/richelieu_dic/dic2d/`:
  - `interpolation.py` (B-spline, T-04);
  - `shape.py` (funciones de forma, T-07);
  - `icgn.py`, con `icgn_ref` e `IcgnResult` (T-08 y T-09);
  - `initial.py`, con `estimate_seed`, `SeedResult` y `SeedError` (T-11, D-046; usa OpenCV);
  - `propagation.py`, con `make_grid`, `propagate`, `auto_seeds` y `transfer_params` (T-12, D-047; sin exportar);
  - `correlation.py`, con `correlate`, `Dic2DResult` y `vsg` (T-15, D-050; **API pública**, exportada en `dic2d`;
    los parámetros de cálculo y sus valores por defecto son API: cambiarlos se anota en `api.md` §8).
- `src/richelieu_dic/synthetic/`: `Quadratic` (coeficientes de DE-3 alrededor de `center`) y
  `SpecklePattern.from_dict` (T-13, D-048); `max_stretch(domain)`.
- `src/richelieu_dic/io/`: formato `.rdic.h5` 0.2 (T-14, D-049): `add_dic2d_result`, `dic2d_result`,
  `set_pattern`, `pattern` e `image_sha256`; esquema en `docs/formato_proyecto.md`.
- **C++** en `cpp/`:
  - `rdic::BSplineImage`, `rdic/shape.hpp`, `rdic/icgn.hpp` y `rdic/propagation.hpp`;
  - en Python, `_core.BSplineImage`, `_core.icgn_batch`, `_core.propagate`, `_core.transfer_params` y
    `_core.shape_*`, que no son API (D-027).
- **Valores por defecto del IC-GN** (D-045):
  - `subset = 25`, `order = 1`, `tol = 1e-4` px, `max_iter = 35`;
  - margen al borde de 6 px con la cúbica y 10 px con la quíntica (D-041).
- **Estados** (A.7):
  - 0 convergido, 1 `max_iter`, 2 singular;
  - 3 fuera o dentro del margen, 4 constante, 5 ZNCC < `zncc_min` (conserva ZNSSD), 6 no alcanzado o fuera
    de la ROI, 7 divergido.
- **Tiempo:** 0,2–0,4 ms por POI en un hilo (i7-11800H).
- **Comprobado:**
  - 545 tests pytest con `RDIC_REQUIRE_CORE=1`, 0 omitidos (≈ 115 s);
  - `ctest` 4/4, 0 avisos con MSVC `/W4` y g++ 8.3;
  - `ruff` sin avisos.
  - La CI de los commits de T-09 a T-15 no se ha podido ver (no hay `gh`). La T-11 añade OpenCV a las
    dependencias: comprobar que la CI la instala en Linux y Windows.
- La versión sigue en 0.2.0 hasta T-28 (D-036). Los cambios de `api.md` §8 se anotan como «0.3.0 (en desarrollo)».

## 4. Flujo de trabajo de cada tarea (el que se ha seguido de T-01 a T-15)

1. Leer la tarea en el plan, con los anexos y las decisiones que cite. Si hace falta, un prototipo rápido en el
   scratchpad para ver órdenes de magnitud.
2. **Modo Plan:** contexto, criterios de aceptación escritos antes del código (sin relajar cifras sin una entrada
   D-NNN), ficheros, verificación y commits. Esperar la aprobación.
3. Código y tests. Para cada test importante, **introducir un error a propósito** y comprobar que falla. Restaurar
   después con `git diff` limpio.
4. Si un criterio no se cumple o hay que desviarse del plan: avisar y preguntar antes de fijarlo. Después, registrar
   la decisión en `decisiones.md`.
5. Las campañas largas, en segundo plano; resultados en `salida/` (fuera de git).
6. Documentación:
   - `decisiones.md`: la entrada nueva y su fila en el índice;
   - `plan_etapa2.md`:
     - la casilla `[x]` con una línea «Hecho»;
     - una fila en §10 con las cifras;
     - la cabecera de estado;
     - «siguiente libre D-NNN»;
   - `api.md`: §2, §8 y §0 (número de tests);
   - `validacion_etapa2.md`, si hay campaña;
   - `CLAUDE.md`: el apartado «Estado».
7. Dos commits que citan la `T-NN` (código y tests; documentación) y push.
8. Informe final en español:
   - qué se ha hecho;
   - desviaciones del plan;
   - qué se ha probado, con cifras;
   - qué no.

   Terminar con «¿Sigo con la T-NN?».

## 5. Detalles prácticos del entorno (Windows)

- **Python:**
  - Usar siempre `.venv\Scripts\python.exe`.
  - Tras cambiar C++, recompilar con `.venv\Scripts\python.exe -m pip install -e ".[dev]" -q`.
  - Ejecutar los tests con `RDIC_REQUIRE_CORE=1`.
- **CMake (MSVC):** el del sistema (3.31) no reconoce VS 2026. Usar el de VS:
  `"C:\Program Files\Microsoft Visual Studio\18\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"`
  (4.3.1). El `ctest.exe` está en la misma carpeta.
  - Compilar: `cmake --build build\cpp --config Release`.
  - Ejecutar: `ctest --test-dir build\cpp -C Release`.
  - La primera ejecución de un `.exe` nuevo tarda ≈ 10 s; parece el análisis del antivirus.
- **Compilación rápida con g++ 8.3** (Strawberry), para comprobar avisos:
  `g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -DRDIC_VERSION='"0.2.0"' -Icpp/include cpp/src/*.cpp cpp/tests/test_icgn.cpp -o <scratch>/t.exe`
- **`ruff format`:** pasarlo solo a los ficheros nuevos o cambiados, nunca a carpetas enteras, porque reformatea
  ficheros ajenos a la tarea. `ruff check src validacion examples` sí, entero.
- **Edición de ficheros:** con la herramienta Edit o con scripts de Python en UTF-8, nunca con `Set-Content` de
  PowerShell (cambia la codificación).
- **Commits:** mensaje con heredoc (`git commit -F -`), terminado en
  `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- **Sin `gh`:** el resultado de la CI hay que mirarlo en GitHub Actions o pedírselo al usuario.
- **Tolerancias C++ frente a referencia:**
  - parámetros en unidades escaladas de A.5 (‖s·Δp‖ en px en el borde del subset);
  - ZNSSD casi nula según D-044.
