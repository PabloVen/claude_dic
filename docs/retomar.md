# Cómo retomar el proyecto en una conversación nueva

Estado al 23-12-2026, con la etapa 2 cerrada (versión 0.3.0, etiqueta `Version-0.3.0`; CI en verde en el run #66, ver §3)
y la etapa 3 en curso (`docs/plan_etapa3.md`), con las T-01, T-04 a T-08, T-14 y T-15 hechas. Este
documento complementa a `CLAUDE.md` (que se carga solo) con lo que no está en él: el flujo de trabajo de cada tarea y
los detalles prácticos del entorno. Las reglas generales están en `docs/plan_etapa2.md` §9.

## 0. Cómo empezar en una conversación nueva

Basta con escribir: «Lee docs/retomar.md y empieza la T-NN de la etapa 3». Claude debe:
1. leer este documento entero y, si ya hay plan de la etapa, la tarea, sus anexos y las decisiones que cite;
2. seguir el flujo del §4 (empieza en modo Plan: nada de código antes de que el usuario apruebe los criterios);
3. no repetir el trabajo ya hecho: el registro de §10 del plan y `validacion_etapa2.md` tienen las cifras.

Tareas hechas: todas las de la etapa 2 (T-01 a T-30). De la etapa 3, las T-01, T-04 a T-08, T-14 y T-15.

## 1. Dónde está cada cosa

| Qué | Dónde |
| --- | --- |
| Plan de la etapa 3 | `docs/plan_etapa3.md` (§3 avisos, §4 criterio de salida, §5 decisiones previas, §6 tareas, §7 orden, §10 registro, Anexo A campañas) |
| Plan de la etapa 2, tareas y criterios | `docs/plan_etapa2.md` (§6 tareas, §7 orden, §10 registro, Anexo A especificación, Anexo B campañas) |
| Resultados de las campañas | `docs/validacion_etapa2.md` (§2 E-11, §3 E-10, §4.1 E-14, §4.2 E-1, §4.3 E-2, §5 E-3 a E-5, §6 E-6, §7 E-7, §8 E-8, §9 códigos publicados, §10 E-12, §11 E-13, §12 E-9, §13 E-15, §14 E-16, §15 repetición con la 0.3.0) |
| Decisiones | `docs/decisiones.md`; las de la etapa 2 son D-030 a D-062 y D-064 a D-066; las de la 3, desde D-067. **Siguiente libre: D-081** |
| Lo que se pide a richelieu_calibration | `docs/requisitos_calibracion.md` (T-09 a T-12, formato 2 del `.npz` y marco del patrón) |
| API | `docs/api.md` (§2 núcleo 2D, §2.6 `correlate`, §2.7 gradiente, §2.8 MIG, §8 historial de cambios, §9 API propuesta) |
| Estado resumido | `CLAUDE.md`, apartado «Estado» |
| Línea base de R-T3 | `validacion/linea_base_etapa2.json` (en git): E-1 a E-8, T-24, E-15 y E-16, con semilla (las sintéticas) y commit |
| Criterios de salida de la etapa 2 | C-1 a C-10 cumplidos; resumen en la fila de la T-28 de `plan_etapa2.md` §10 |

## 2. Siguiente: etapa 3 (calibración metrológica)

- **Plan aprobado el 23-12-2026:** `docs/plan_etapa3.md`. Hecha la T-01 (D-067 a D-073 y especificación para
  richelieu_calibration). Hechas la T-04, la T-05 y la T-06 (`richelieu_dic.stereo`, D-074
  a D-076), la T-07 (generador de la placa, D-077), la T-08 (conjuntos de aceptación y evaluador, D-078), la T-14
  (emparejamiento izquierda-derecha, D-079) y la T-15 (corrección de extrínsecos, D-080). **Aquí no queda ninguna tarea de
  esta etapa que no dependa de algo pendiente:** de la toma de prueba o de la máquina (usuario) o de la calibración (T-09 a T-12).
- **En richelieu_calibration** ya pueden empezar las T-09 a T-12, con `docs/requisitos_calibracion.md` (los datos, en su §13).
- **Pendiente del usuario:** la incertidumbre del centro de mecanizado y de los LVDT (T-02), que decide si R-C2 se puede
  demostrar, y la toma de prueba con la placa (T-03; protocolo en `docs/adquisicion_calibracion.md`).
- **Numeración:** los T, C, A y DE de `plan_etapa3.md` son de esa etapa. En los commits se cita la etapa: «Etapa 3, T-04».
- **richelieu_calibration no se edita desde aquí** (D-017): lo que se le pide va en `docs/requisitos_calibracion.md` (T-01).
  Sus documentos vigentes son los de su propio repositorio, en el PC del usuario (commit `4dbd5be`, confirmado el
  23-12-2026); las copias del Proyecto de claude.ai, de 2026-12-07, están desfasadas.
- **Puntos abiertos de la etapa 2** que pasan a otras: lista en `CLAUDE.md`, «Estado».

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
  - `tiempos.py` (E-12, T-27): `imagen` genera imágenes grandes por teselas sin los 7,7 GiB del generador
    (≈ 80 s por imagen de 4504 px con 4 procesos); `pico_memoria` y `equipo`;
  - `camara_real.py` (E-15 y E-16, T-26): series reales de `datasets/dmk38ux541/` (254 imágenes, huellas en
    `inventario_dmk38ux541.json`), zonas de la hoja por cámara y `camara_medida`; ≈ 7 min con 8 procesos;
  - `hoja_speckle.py`: PDF A4 de speckle para imprimir;
  - `movimiento_rigido.observables` (POI cuyo subset deformado queda dentro del margen; `holgura` opcional, D-055);
  - importación entre scripts: `try: from validacion import x` / `except ImportError: import x`.
- `src/richelieu_dic/stereo/geometry.py` (etapa 3, T-04, D-074; API en `api.md` §5.5): proyección, distorsión,
  triangulación, sensibilidades y residuo epipolar, solo en NumPy. El par son 24 parámetros (`CAMERA_PARAM_NAMES`).
- `src/richelieu_dic/stereo/pattern.py` (etapa 3, T-06, D-069 y D-075): `CirclePattern` (placa de círculos) y
  `check_visible_side`. El SVG de producción está en `docs/patron/`.
- `src/richelieu_dic/stereo/calibration.py` (etapa 3, T-05, D-076; API en `api.md` §5.3): `load_calibration` y
  `StereoCalibration`. Hay dos `.npz` reales en `datasets/calibracion/` (formato 1 y sin versión; tablero, no círculos).
- `src/richelieu_dic/synthetic/`: `Quadratic` (coeficientes de DE-3 alrededor de `center`) y
  `SpecklePattern.from_dict` (T-13, D-048); `max_stretch(domain)`.
- `src/richelieu_dic/synthetic/plate.py` (etapa 3, T-07, D-077; API en `api.md` §3.5): placa de círculos vista por las dos
  cámaras. Su error se mide con `validacion/error_generador_placa.py` (E-17, ≈ 1,5 min con 6 procesos), que también tiene
  el montaje de D-072 (`par`, `pose`, `DMK`). **Signo del giro:** con la cámara 2 a la derecha, mira hacia la placa con
  `rvec = (0, +25°, 0)`.
- `validacion/aceptacion_calibracion.py` (etapa 3, T-08, D-078): `generar` (≈ 5 GB en `datasets/aceptacion_calibracion/`,
  312 s; `--comprobar` relee las huellas en 14 s), `evaluar` (C-4 a partir de los `.npz`) y `efectos` (A-3 y A-4, 50 s).
  `AjusteLineal` prevé la covarianza de un ajuste; no sustituye al de richelieu_calibration.
- `src/richelieu_dic/synthetic/surface.py` (etapa 3, T-14, D-079; API en `api.md` §3.6): `SurfaceView`, superficie plana o
  curva con speckle vista por una cámara; con dos vistas se tiene el par y la correspondencia exacta.
- `validacion/correspondencias_estereo.py` (etapa 3, T-14): campaña (≈ 2,5 min con 6 procesos; `--rapido`, tres casos).
  `vistas`, `patron` y `correspondencia` sirven para las escenas de la T-15; `ajustar_pose` es solo un ajuste rápido con
  intrínsecos nominales, no la corrección. **En el centro del sensor las dos ventanas tienen el mismo `origin`:** para
  comprobar que se usa bien, hay que probar en la esquina.
- `src/richelieu_dic/stereo/extrinsics.py` (etapa 3, T-15, D-080; API en `api.md` §5.6): `correct_extrinsics`. Campaña E-20 en
  `validacion/correccion_extrinsecos.py` (≈ 7 min; por partes: `puntos`, `imagenes` y `ejes`).
- `src/richelieu_dic/io/`: formato `.rdic.h5` 0.3 (D-049, D-076): `set_calibration`, `calibration`, `add_dic2d_result`, `dic2d_result`,
  `set_pattern`, `pattern` e `image_sha256`; esquema en `docs/formato_proyecto.md`. `load_camera_tiff` (T-30, D-064)
  lee los TIFF de la cámara en 0–4095; `load_tiff` los abriría sin normalizar.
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
  - 1257 tests pytest (848 en la 0.3.0) con `RDIC_REQUIRE_CORE=1`, 0 omitidos (≈ 540 s seguidos; ≈ 280 s repartidos en cuatro procesos por
    ficheros, con `test_tiempos.py` solo en uno y `-p no:cacheprovider`; en segundo plano);
  - `ctest` 4/4, 0 avisos con MSVC `/W4` y g++ 8.3;
  - `ruff` sin avisos.
  - CI vista en el navegador integrado: runs #14 a #47 en verde (OpenCV se instala en Linux y Windows); el #47
    (D-057) da 702 pasados, 23 omitidos (datos) y 1 deseleccionado por job (los 10 avisos son de `fork` en las
    campañas con procesos, ya existían).
  - Run #58 (T-27): 762 pasados, 35 omitidos (datos) y 2 deseleccionados en Ubuntu con 3.11. Run #61 (T-30): en
    verde en los 11 jobs; no se leyó el número de tests porque el panel no tenía sesión.
  - El repositorio es público desde D-061, pero los registros de los jobs piden sesión de GitHub: si se pierde, pedir al
    usuario que inicie sesión en el panel.
- La versión es la 0.3.0. Los cambios de API que vengan se anotan en `api.md` §8 como «0.4.0 (en desarrollo)».

## 4. Flujo de trabajo de cada tarea (el que se ha seguido en la etapa 2)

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
  `g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off -DRDIC_VERSION='"0.3.0"' -Icpp/include cpp/src/*.cpp cpp/tests/test_icgn.cpp -o <scratch>/t.exe`
- **`ruff format`:** pasarlo solo a los ficheros nuevos o cambiados, nunca a carpetas enteras, porque reformatea
  ficheros ajenos a la tarea. `ruff check src validacion examples` sí, entero.
- **Edición de ficheros:** con la herramienta Edit o con scripts de Python en UTF-8, nunca con `Set-Content` de
  PowerShell (cambia la codificación).
- **Commits:** mensaje con heredoc (`git commit -F -`), terminado en
  la línea `Co-Authored-By` que indique la sesión (cambia con el modelo).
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
