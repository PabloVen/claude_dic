# Cómo retomar la etapa 2 en una conversación nueva

Estado al 11-12-2026, tras la T-22 (último commit en `origin/main`; CI en verde, ver §3). Este
documento complementa a `CLAUDE.md` (que se carga solo) con lo que no está en él: el flujo de trabajo de cada tarea y
los detalles prácticos del entorno. Las reglas generales están en `docs/plan_etapa2.md` §9.

## 0. Cómo empezar en una conversación nueva

Basta con escribir: «Lee docs/retomar.md y sigue con la T-23». Claude debe:
1. leer este documento entero y, de `plan_etapa2.md`, la tarea, sus anexos y las decisiones que cite;
2. seguir el flujo del §4 (empieza en modo Plan: nada de código antes de que el usuario apruebe los criterios);
3. no repetir el trabajo ya hecho: el registro de §10 del plan y `validacion_etapa2.md` tienen las cifras.

Tareas hechas: T-01 a T-22 y T-29. Pendientes de la etapa 2: T-23 a T-28 (orden en `plan_etapa2.md` §7).

## 1. Dónde está cada cosa

| Qué | Dónde |
| --- | --- |
| Plan de la etapa, tareas y criterios | `docs/plan_etapa2.md` (§6 tareas, §7 orden, §10 registro, Anexo A especificación, Anexo B campañas) |
| Resultados de las campañas | `docs/validacion_etapa2.md` (§2 E-11, §3 E-10, §4.1 E-14, §4.2 E-1, §4.3 E-2, §5 E-3 a E-5, §6 E-6, §7 E-7, §11 E-13, §12 E-9) |
| Decisiones | `docs/decisiones.md`; las de la etapa 2 son D-030 a D-057. **Siguiente libre: D-058** |
| API | `docs/api.md` (§2 núcleo 2D, §2.6 `correlate`, §2.7 gradiente, §2.8 MIG, §8 historial de cambios, §9 API propuesta) |
| Estado resumido | `CLAUDE.md`, apartado «Estado» |
| Línea base de R-T3 | `validacion/linea_base_etapa2.json` (en git): E-1 a E-7, con semilla (las sintéticas) y commit |
| Criterios de salida cumplidos | C-4 (T-19), C-5 (T-20), C-8, primera parte (T-21) y C-7, parte de T-22 (T-22); quedan C-7 en T-24 y C-8 en T-23 y T-24 |

## 2. Siguiente tarea: T-23 (DIC Challenge 2.0, E-8)

- **Especificación:** `plan_etapa2.md` (T-23), Anexo B (E-8) y Anexo C.2. Cubre C-8, segunda parte (con T-24).
  - Resolución espacial y MEI de desplazamiento y deformación, con la configuración de referencia y con la fina,
    calculados **con las definiciones del artículo** (Reu et al., 2022, en `datasets/dic_challenge_2.0.pdf`):
    - fila central;
    - periodo con 10 % de atenuación, según un polinomio de orden 12;
    - MEI = `n·ℓ₁₀%` (desplazamiento) y `n·ℓ₁₀%²` (deformación).
  - Antes hay que confirmar la verdad provisional `datos.Estrella` (fase, fila del máximo, origen de `λ(x)` y campo
    de deformación; `validacion_etapa2.md` §1.4 y §1.9, punto 7). Con las imágenes sin ruido (Star 1 y 3) y un
    subset grande, el resultado debe coincidir con la proyección teórica del Anexo A.10.
  - Aceptación: coherencia con T-21.
- **Datos:** `validacion/datos.py`.
  - `catalogo_challenge_2()`: Star1 a Star6, cada una con su imagen de referencia, la deformada y `imagen_ruido`
    (la sin deformar con ruido independiente, para el ruido).
  - `resultados_challenge_2(ruta)`: los CSV de `Results/`. Las carpetas Star5 y Star6 están intercambiadas.
- **Ficheros:** `validacion/challenge_2.py` (nuevo) y `docs/validacion_etapa2.md` §8.
- **Lo útil de T-21 y T-22:**
  - `resolucion.razon_teorica` y `resolucion.lambda_10`: proyección teórica y ℓ₁₀% por subset y orden.
  - `challenge_1.py` es el modelo más reciente con datos: tareas por imagen, `limpio` para JSON estricto, tests sin
    datos con arrays sintéticos y tests `data` con `--rapido`.
  - Las Star miden 501 × 2000 o 501 × 4000 px: con paso 8, ≈ 15 000–31 000 POI por imagen, unos 5–10 s.
  - `correlate` con `initial` se corrigió en D-057 (semillas del resultado anterior con radio, mayoría y respaldo).
    No afecta a las Star, que son pares sueltos.
- T-25 depende solo de T-15; T-24 depende de T-22 y T-23.

## 3. Estado del código relevante

- `src/richelieu_dic/dic2d/`:
  - `interpolation.py` (B-spline, T-04);
  - `shape.py` (funciones de forma, T-07);
  - `icgn.py`, con `icgn_ref` e `IcgnResult` (T-08 y T-09);
  - `initial.py`, con `estimate_seed`, `SeedResult` y `SeedError` (T-11, D-046; usa OpenCV);
  - `propagation.py`, con `make_grid`, `propagate`, `auto_seeds` y `transfer_params` (T-12, D-047; sin exportar);
  - `correlation.py`, con `correlate`, `Dic2DResult` y `vsg` (T-15, D-050; **API pública**, exportada en `dic2d`;
    los parámetros de cálculo y sus valores por defecto son API: cambiarlos se anota en `api.md` §8);
  - `strain.py`, con `plane_fit_gradient_ref` y `PlaneFitGradient` (T-16, D-051; sin exportar);
  - `quality.py`, con `mig` y `mig_12bit` (T-17, D-052; API). Campaña E-9 en `validacion/mig_umbral.py`.
- `validacion/` (scripts de campaña, no se empaquetan; sus tests en `src/tests/test_<script>.py`):
  - `ruido_sesgo.py` (E-1, E-2, T-19) tiene las piezas que reutilizan las campañas nuevas: `SEMILLA = 2019`,
    `ruido` y `sesgo` (regla de D-035), `_patron`, `_imagen`, `_mapa` (`ProcessPoolExecutor`), `_git` y
    `escribir_linea_base` (actualiza solo las claves dadas, escritura atómica);
  - `deformacion.py` (E-3 a E-5, T-20) es el modelo más reciente: tareas por realización con semillas explícitas,
    `RAPIDA`/`COMPLETA`, `campana`, `linea_base`, `tabla` y `main` con `--rapido`, `--procesos`, `--out` y
    `--linea-base`;
  - `resolucion.py` (E-6, T-21): teoría de la resolución (`razon_teorica`, `lambda_10`) y ajuste de sinusoides; misma
    estructura que `deformacion.py`;
  - `challenge_1.py` (E-7, T-22): DIC Challenge 1.0, criterio de C-7 (D-056), cortes de las muestras 14 y 15 como
    los scripts de MATLAB de los autores y mapas; `datos.Conjunto.roi_columnas` (ROI fija de la Sample16);
  - `movimiento_rigido.observables` (POI cuyo subset deformado queda dentro del margen; `holgura` opcional, D-055);
  - importación entre scripts: `try: from validacion import x` / `except ImportError: import x`.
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
  - 726 tests pytest con `RDIC_REQUIRE_CORE=1`, 0 omitidos (≈ 170 s);
  - `ctest` 4/4, 0 avisos con MSVC `/W4` y g++ 8.3;
  - `ruff` sin avisos.
  - CI vista en el navegador integrado: runs #14 a #47 en verde (OpenCV se instala en Linux y Windows); el #47
    (D-057) da 702 pasados, 23 omitidos (datos) y 1 deseleccionado por job (los 10 avisos son de `fork` en las
    campañas con procesos, ya existían).
  - El navegador integrado puede perder la sesión de GitHub (el repositorio privado da 404): pedir al usuario que
    inicie sesión en el panel.
- La versión sigue en 0.2.0 hasta T-28 (D-036). Los cambios de `api.md` §8 se anotan como «0.3.0 (en desarrollo)».

## 4. Flujo de trabajo de cada tarea (el que se ha seguido de T-01 a T-22 y T-29)

1. Leer la tarea en el plan, con los anexos y las decisiones que cite. Si hace falta, un prototipo rápido en el
   scratchpad para ver órdenes de magnitud.
2. **Modo Plan:** contexto, criterios de aceptación escritos antes del código (sin relajar cifras sin una entrada
   D-NNN), ficheros, verificación y commits. Esperar la aprobación.
3. Código y tests. Para cada test importante, **introducir un error a propósito** y comprobar que falla. Restaurar
   después con `git diff` limpio.
4. Si un criterio no se cumple o hay que desviarse del plan: avisar y preguntar antes de fijarlo. Después, registrar
   la decisión en `decisiones.md`.
5. Las campañas largas, en segundo plano; resultados en `salida/` (fuera de git).
   - Primero el commit del código (con push) y después la campaña con el árbol limpio, para que la línea base
     registre un commit sin «+cambios».
   - Prototipo → campaña rápida (`--rapido`, segundos) → tests → errores a propósito → commit → campaña completa.
   - Con 8 procesos: E-1/E-2 tardaron 1038 s; E-3 a E-5, 312 s; E-6, 408 s; E-7, 586 s (casi todo en la serie de la
     muestra 13).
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
7. Dos commits que citan la `T-NN` (código y tests; documentación) y push. Comprobar la CI de los dos en el
   navegador (§5) y anotar en el informe el número de tests por job.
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
- **Sin `gh`:** el resultado de la CI se mira en el navegador integrado (el usuario tiene la sesión de GitHub
  abierta): `https://github.com/PabloVen/claude_dic/actions`; los tiempos por job, en `…/runs/<id>/usage`.
- **Comprobar la CI en el navegador integrado:**
  - el identificador de la pestaña cambia entre sesiones: llamar antes a `tabs_context` y usar el que dé;
  - lista de runs: en `…/actions`, los `li` con `aria-label` «completed successfully: Run NN …»;
  - número de tests: abrir un job de Python (enlace en `…/runs/<id>/usage`), pulsar el paso «Tests», bajar al final
    del registro y buscar la línea «N passed, 19 skipped, 1 deselected»;
  - un run tarda ≈ 6 min; esperar con `sleep` en segundo plano, no consultar en bucle.
- **Trampas de `ruff` ya vistas:**
  - nada de `# fmt: skip` dentro de expresiones (RUF028);
  - concatenación implícita de cadenas en listas (ISC004) y variables desempaquetadas sin usar (RUF059):
    `ruff check <fichero> --fix --unsafe-fixes` y revisar;
  - `PLC0206`: recorrer diccionarios con `.items()`.
- **Trampas de las campañas:**
  - claves enteras en diccionarios que van a JSON se convierten en texto: usar texto desde el principio;
  - `NaN ≠ NaN`: comparar resultados con `json.dumps(…, sort_keys=True)` y comprobar que no hay «NaN»;
  - el ajuste de plano necesita una rejilla mayor que la ventana: con 96 px y ventana 7 sale vacío (usar ≥ 128 px
    en los tests);
  - `Translation` tiene `.ux` y `.uy`, no `.u`; `dark_fraction` recibe una imagen, no un patrón;
  - `pip install -e . --no-build-isolation` falla en silencio y deja la extensión vieja: usar siempre
    `pip install -e ".[dev]" -q`.
- **Avisos de Git** «LF will be replaced by CRLF»: son normales en Windows, no hay que hacer nada.
- **Tolerancias C++ frente a referencia:**
  - parámetros en unidades escaladas de A.5 (‖s·Δp‖ en px en el borde del subset);
  - ZNSSD casi nula según D-044.
