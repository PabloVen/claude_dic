# Registro de decisiones de richelieu_dic

**Fecha:** 2026-12-08 · **Original:** `docs/decisiones.md` del repositorio (no hay copia en el Contexto del Proyecto).

Este documento recoge **por qué** el proyecto es como es. El **qué** está en otros documentos:

- Requisitos: `Etapa 0 — Requisitos metrológicos DIC 3D`.
- Interfaces: `docs/api.md`.
- Unidades, marcos y términos: `docs/convenciones.md`.
- Estado de las etapas: el documento de plan.

Si una decisión choca con un requisito, se dice en la propia decisión.

## Cómo se usa

- **Una entrada por decisión**, numerada `D-NNN`. Los números no se reutilizan.
- **Estados:**
  - **Vigente:** aplica.
  - **Propuesta:** pendiente de confirmar por el usuario.
  - **Sustituida por D-NNN:** ya no aplica; se conserva para saber por qué cambió.
  - **Descartada.**
- **Nunca se borra una entrada.** Para cambiar una decisión se crea otra nueva que la sustituye, y en la antigua se cambia solo el estado.
- **Cada entrada tiene:** fecha, etapa, contexto, decisión, alternativas descartadas, consecuencias y cómo se verifica.
- **Las cuestiones sin decidir** van en la sección final, "Pendientes de decisión", hasta que se resuelven y pasan a ser una entrada.
- **Este documento vive solo en `docs/`.** No hay copia en el Contexto; las sesiones sin el repositorio piden el documento al usuario.

## Índice

| ID | Decisión | Etapa | Estado |
| --- | --- | --- | --- |
| D-001 | Motor de correlación propio en C++17 con bindings pybind11 | Plan | Vigente |
| D-002 | Cada algoritmo, primero como referencia NumPy (`_ref`) | Plan | Vigente |
| D-003 | Aplicación en Python + PySide6 + PyVista; datos en HDF5 `.rdic.h5` | Plan | Vigente |
| D-004 | Alcance de la v1: núcleo de medida, sin FEA ni multisensor | Plan | Vigente |
| D-005 | Valores de los requisitos metrológicos | 0 | Vigente |
| D-006 | Campo de 500 mm como configuración de referencia | 0 | Sustituida por D-007 |
| D-007 | Campo de 340 mm con óptica de 35 mm a ≈ 1 m | 0 | Vigente |
| D-008 | Ángulo estéreo de 25° y diafragma f/5,6–f/8 | 0 | Vigente |
| D-009 | Ensayos cuasiestáticos de aluminio y CFRP; R-E4 ≥ 20 % | 0 | Vigente |
| D-010 | Iluminación LED en continua; sin halógenos | 0 | Vigente |
| D-011 | Cálculo offline con objetivos de tiempo orientativos | 0 | Vigente |
| D-012 | Patrón de calibración de círculos de 300 × 250 mm con marcas O/X/Y | 0 | Vigente (compra pendiente) |
| D-013 | Nombre `richelieu_dic` y estructura del repositorio | 1 | Vigente (la ubicación de los tests la sustituye D-019) |
| D-014 | Generador sintético con speckle analítico, sin interpolación | 1 | Vigente |
| D-015 | Reproducibilidad: compilación y semillas | 1 | Vigente |
| D-016 | Centro del píxel `(fila r, columna c)` en `(x = c, y = r)` | 1 | Vigente (falta verificar con la calibración) |
| D-017 | richelieu_calibration como dependencia externa | 1 | Vigente (copias actualizadas por D-020) |
| D-018 | Unidades: mm, px y µε; radianes en el núcleo | 1 | Vigente (excepción cerrada por D-026) |
| D-019 | Tests Python en `src/tests/` | 1 | Vigente |
| D-020 | Calibración 2.4.1: contrato de entrada y conflicto con R-C2 | 3 | Propuesta |
| D-021 | Visual Studio 2026 (MSVC 14.52) como compilador de referencia en Windows | 1 | Vigente |
| D-022 | Instalación editable: repetir `pip install -e` tras cambiar C++; CMake ≥ 4.2 en `pyproject.toml` | 1 | Vigente |
| D-023 | ZNSSD y ZNCC aceptan entradas de forma distinta con igual número de elementos | 1 | Vigente |
| D-024 | `append_frames` valida todo antes de escribir; `timestamps` con forma `(N,)` | 1 | Vigente |
| D-025 | CI: Python 3.10–3.13, modo estricto y `ruff` fijado | 1 | Vigente |
| D-026 | Ángulos en radianes también en el generador sintético | 1 | Vigente |
| D-027 | Definición de la API pública | 1 | Vigente |
| D-028 | Repositorio remoto en GitHub, privado, rama `main` | 1 | Vigente |
| D-029 | Versión 0.2.0 al cerrar la etapa 1 | 1 | Vigente |

---

## D-001 · Motor de correlación propio en C++17 con bindings pybind11

- **Fecha:** 2026-11-14 · **Etapa:** plan · **Estado:** vigente
- **Contexto:** para tener calidad metrológica hay que controlar y documentar cada fuente de sesgo: interpolación, funciones de forma, calibración y propagación de incertidumbre. Las candidatas eran OpenCorr (C++, licencia MPL-2.0) y DICe, cuya línea 3.0 sigue en beta y depende de Trilinos.
- **Decisión:** núcleo numérico propio en C++17, con CMake, scikit-build-core y pybind11. OpenCorr y DICe se usan solo como referencia de lectura y como oráculos de validación cruzada, nunca como dependencia.
- **Alternativas descartadas:**
  - Envolver OpenCorr: habría que auditarlo igualmente línea a línea.
  - Usar DICe: dependencia pesada y versión beta.
  - Todo en Python con Numba: rendimiento menos predecible y peor control numérico.
- **Consecuencias:** más trabajo de implementación, a cambio de trazabilidad completa. El usuario no ha combinado antes Python y C++, así que la curva de aprendizaje se reparte en la etapa 1.
- **Verificación:** comparación con OpenCorr y DICe sobre los mismos datos (etapa 10).

## D-002 · Cada algoritmo, primero como referencia NumPy (`_ref`)

- **Fecha:** 2026-11-14 · **Etapa:** plan · **Estado:** vigente
- **Decisión:** todo algoritmo del núcleo se escribe primero en NumPy, con sufijo `_ref`. Esa versión es la especificación. La versión C++ se valida contra ella en los tests y solo existe para ganar velocidad.
- **Consecuencias:** cada función C++ tiene su gemela Python y un test que las compara. Ninguna optimización puede alterar el resultado (R-T3).
- **Verificación:** tests `test_cpp_matches_reference`. En 0.1.0, ZNSSD coincide con la referencia con tolerancia relativa de 1e-12 (pendiente de ejecutar con la extensión compilada).
  - 2026-12-08 (etapa 1): ejecutado con la extensión en Windows (T-03) y en la CI con Ubuntu y Windows, Python 3.10–3.13 (T-12): ZNSSD y ZNCC coinciden con `rel = 1e-12`, también con entradas de forma distinta (D-023).

## D-003 · Aplicación en Python + PySide6 + PyVista; datos en HDF5 `.rdic.h5`

- **Fecha:** 2026-11-14 · **Etapa:** plan · **Estado:** vigente
- **Decisión:**
  - GUI y orquestación en Python, con PySide6 (como las aplicaciones richelieu existentes) y PyVista/VTK para la visualización 3D.
  - Un único fichero HDF5 por proyecto, con imágenes, señales, calibración, verdad de referencia y resultados (esquema 0.1 en `docs/formato_proyecto.md`).
- **Consecuencias:** las imágenes se guardan en `uint16` sin pérdidas (R-D1), y cada resultado guarda sus parámetros y su procedencia (R-D4).
- **Verificación:** tests de `Project` (pendientes de ejecutar con h5py).
  - 2026-12-08 (etapa 1): ejecutados con h5py 3.16 en Windows y en la CI (T-05 a T-08, T-12), incluida una serie sintética completa con verdad de referencia.

## D-004 · Alcance de la v1: núcleo de medida, sin FEA ni multisensor

- **Fecha:** 2026-11-14 · **Etapa:** plan · **Estado:** vigente
- **Decisión:**
  - **Entra en la v1:** calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes, al nivel del núcleo de medida de ARAMIS y VIC-3D.
  - **Queda fuera:** comparación con FEA, sistemas multisensor y automatización avanzada.
- **Consecuencias:** plan de 11 etapas (0–10), de 12 a 18 meses a dedicación parcial (estimación).

## D-005 · Valores de los requisitos metrológicos

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente
- **Contexto:** el usuario no tenía criterio para fijar el ruido y lo delegó: quiere sensibilidad y precisión razonables, no el mejor sistema del mundo.
- **Decisión (ruido 1σ sobre imágenes estáticas):**

| Magnitud | Exigido | Objetivo |
| --- | --- | --- |
| Desplazamiento en el plano | ≤ 0,02 px | 0,01 px |
| Desplazamiento fuera del plano | ≤ 0,08 px equivalentes | — |
| Sesgo subpíxel | ≤ 0,01 px | — |
| Deformación, VSG ≈ 75 px | ≤ 200 µε | 100 µε |
| Deformación, VSG ≈ 40 px | ≤ 500 µε | — |
| Extensómetro virtual de 50 mm | ≤ 50 µε | — |
| Reproyección | ≤ 0,05 px | — |
| Error de longitud | ≤ 0,01 % | — |

- **Justificación:**
  - Los valores corresponden a un sistema estéreo profesional bien configurado.
  - El ruido de deformación se estimó ajustando un plano sobre 7 × 7 puntos con paso de 8 px: unos 90 µε con puntos independientes y unos 180 µε al tener en cuenta la correlación entre subsets.
  - El límite fuera del plano es unas 4 veces el del plano porque la relación σz/σx ≈ 1/tan(θ/2) vale ≈ 4,5 con θ = 25°.
- **Consecuencias:** el VSG se informa siempre (R-E6). La calibración tiene que bajar de los 0,12 px actuales a 0,05 px.
- **Verificación:** tabla de verificación del documento de la Etapa 0. Un requisito se cumple cuando el valor medido, con su incertidumbre, queda por debajo del exigido.

## D-006 · Campo de 500 mm como configuración de referencia

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** sustituida por D-007
- **Contexto:** el usuario indicó, para sus equipos, una distancia de ≈ 1 m y un campo de 50 cm de ancho.
- **Motivo del cambio:** con la óptica de 35 mm y el sensor de 12,34 mm, el campo a 1 m es de ≈ 340 mm. Para llegar a 500 mm habría que alejar las cámaras a ≈ 1,45 m o cambiar a una óptica de 25 mm.

## D-007 · Campo de 340 mm con óptica de 35 mm a ≈ 1 m

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente (sustituye a D-006)
- **Decisión:**
  - Dos cámaras DMK 38UX541 (4504 × 4504 px, 2,74 µm, 12 bit) con ópticas Computar F3526-MPT de 35 mm a ≈ 1 m.
  - Campo de 340 × 340 mm, escala de 0,0755 mm/px.
- **Alternativas descartadas:**
  - Alejar a 1,45 m para cubrir 500 mm.
  - Óptica de 25 mm a 1 m.
- **Consecuencias:**
  - Los requisitos en mm se recalcularon: 0,02 px equivale a 1,5 µm y un VSG de 73 px a 5,5 mm.
  - Las motas del speckle tienen que medir 0,23–0,38 mm, difícil de lograr con spray.
  - Las probetas tienen que caber en 340 mm.

## D-008 · Ángulo estéreo de 25° y diafragma f/5,6–f/8

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente
- **Decisión:**
  - Ángulo estéreo de 25° (base ≈ 440 mm a 1 m). El montaje permite bases de 440 a 640 mm.
  - Diafragma entre f/5,6 y f/8.
- **Justificación:**
  - Con esos diafragmas, el disco de Airy mide 2,7–3,9 px y la profundidad de campo 50–70 mm.
  - Por encima de f/11 la difracción supera 5 px.
- **Verificación:** extrínsecos de la calibración (etapa 3) y ruido fuera del plano medido con la mesa micrométrica (etapa 4).

## D-009 · Ensayos cuasiestáticos de aluminio y CFRP; R-E4 ≥ 20 %

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente
- **Decisión:**
  - El uso previsto son ensayos cuasiestáticos de aluminio y CFRP, con deformaciones pequeñas.
  - El rango de deformación medible (R-E4) baja de ≥ 50 % a ≥ 20 %; el 50 % queda como objetivo.
  - Las rotaciones en el plano entre estados consecutivos (R-U4) se limitan a ±10°.
- **Consecuencias:**
  - Bastan 18 fps.
  - Los polímeros muy deformables quedan fuera del alcance inicial.
  - El módulo elástico y el coeficiente de Poisson se obtendrán con el extensómetro virtual y se compararán con galgas y extensómetros de contacto, que el usuario tiene disponibles.

## D-010 · Iluminación LED en continua; sin halógenos

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente
- **Decisión:** se usan los focos LED disponibles, alimentados en continua y con difusor. Los halógenos no se usan.
- **Justificación:**
  - Los halógenos calientan la probeta y el aire. Ese efecto de espejismo produce desplazamientos aparentes del orden de R-U1.
  - Un regulador PWM provoca parpadeo.
- **Mejora posterior:** LED azules con filtro pasabanda y polarizadores cruzados.
- **Verificación:** R-S7, variación de intensidad media < 1 % durante el ensayo.

## D-011 · Cálculo offline con objetivos de tiempo orientativos

- **Fecha:** 2026-11-14 · **Etapa:** 0 · **Estado:** vigente
- **Decisión:**
  - El procesado es offline y sin límite de tiempo.
  - Objetivos orientativos: ≤ 60 s por estado con la configuración estándar (≈ 160 000 puntos) y ≤ 8 h por ensayo de 500 estados.
  - Equipo: Intel Core i9 y NVIDIA RTX 3080. La GPU solo se usará si la CPU no alcanza los objetivos (etapa 7).
- **Regla:** ninguna optimización de velocidad puede empeorar los requisitos de precisión (R-T3).

## D-012 · Patrón de calibración de círculos de 300 × 250 mm con marcas O/X/Y

- **Fecha:** 2026-11-15 · **Etapa:** 0 · **Estado:** vigente; compra pendiente (prevista antes de fin de noviembre de 2026)
- **Decisión:**
  - Placa de ≈ 300 × 250 mm con 21 × 17 círculos de Ø 3 mm a paso de 12 mm. El área útil, 240 × 192 mm, es ≈ 70 % del campo.
  - Exactitud de posición ±10 µm y planitud ≤ 50 µm.
  - Certificado con las coordenadas medidas de todos los centros a 20 °C, en CSV, preferiblemente de un laboratorio ENAC.
  - Barra de escala de ≈ 250 mm con longitud certificada.
  - Marcas de referencia de Ø 6 mm: O en la columna 11, fila 9; X a 3 pasos a la derecha de O; Y a 2 pasos por encima de O.
  - Ficheros: `patron_calibracion_300x250_produccion.svg` (escala 1:1, en mm) y `patron_calibracion_300x250_plano.svg` (plano acotado).
- **Justificación:**
  - Los círculos dan más precisión que los tableros de ajedrez.
  - La rejilla debe llenar el campo para que la distorsión quede bien determinada.
  - Las marcas, con brazos de distinta longitud, rompen la simetría de giro y de reflexión, así que el origen y los ejes son inequívocos.
- **Alternativas descartadas:**
  - Rejilla asimétrica de OpenCV y ChArUco: compatibles con OpenCV, pero menos precisos.
  - Panel de VIC-3D: solo 140 puntos y codificación propia.
- **Proveedores valorados:** Graticules Optics, Applied Image, Correlated Solutions, ZEISS y fabricación propia más medición en un laboratorio ENAC.
- **Pendiente:**
  - Comprobar que el detector de círculos distingue Ø 6 mm de Ø 3 mm.
  - Fijar la traducción entre el marco del patrón (Y hacia arriba) y el marco de cámara (Y hacia abajo); ver `docs/convenciones.md` §2.4.

## D-013 · Nombre `richelieu_dic` y estructura del repositorio

- **Fecha:** 2026-11-15 · **Etapa:** 1 · **Estado:** vigente
- **Decisión:**
  - Paquete `richelieu_dic`, distribuido como `richelieu-dic`, coherente con richelieu_calibration y richelieu_estimation.
  - Núcleo en `cpp/` (`include/rdic`, `src`, `bindings`, `tests`); paquete Python en `src/richelieu_dic/`; tests Python en `tests/` en la raíz (ubicación sustituida por D-019).
  - CI con GitHub Actions en Linux y Windows.
  - La versión está en tres sitios que deben coincidir: `CMakeLists.txt`, `pyproject.toml` y el respaldo de `__version__`.

## D-014 · Generador sintético con speckle analítico, sin interpolación

- **Fecha:** 2026-11-15 · **Etapa:** 1 · **Estado:** vigente
- **Decisión:**
  - Speckle como suma de gaussianas evaluable en cualquier punto.
  - La imagen deformada se obtiene invirtiendo exactamente la deformación (Newton, 1e-10 px) y evaluando el patrón en la posición de referencia, sin interpolar.
  - Después se aplican desenfoque gaussiano, integración en el píxel (5 × 5 subpíxeles), ruido de disparo y de lectura, y cuantización a 12 bit.
- **Justificación:** el generador no puede introducir el sesgo de interpolación que se quiere medir en el DIC.
- **Detalles fijados durante el desarrollo:**
  - Las gaussianas se truncan en 5σ, igual en el render que en la evaluación directa. Antes eran distintas, y lo detectó un test.
  - `coverage` por defecto es 0,34, que da ≈ 50 % de área oscura. El valor inicial de 0,5 daba ≈ 68 %, fuera de R-S2.
- **Limitación conocida:** el pozo lleno (10 000 e⁻) y el ruido de lectura (2,5 e⁻) son orientativos y hay que medirlos en las DMK 38UX541.
- **Verificación:** 36 tests en Linux. Entre ellos, deformar la imagen equivale a mover las motas, con diferencias por debajo de 1e-10.

## D-015 · Reproducibilidad: compilación y semillas

- **Fecha:** 2026-11-15 · **Etapa:** 1 · **Estado:** vigente
- **Decisión:**
  - Compilación sin `-ffast-math` ni `-march=native`: `/fp:precise` en MSVC y `-fno-fast-math` en los demás compiladores.
  - Sumas compensadas (Kahan) en el núcleo.
  - Semillas explícitas en todo el código. Cada imagen de una serie deriva su semilla con `SeedSequence.spawn`, así que la imagen k no cambia si cambia la longitud de la serie.
- **Requisito:** R-D5, mismo resultado bit a bit en la misma máquina.
- **Verificación:** test de series reproducibles. Falta la doble ejecución de un ensayo completo.
  - 2026-12-08 (T-09, Windows, MSVC 19.52): `src/tests/test_reproducibility.py`. Dos procesos Python distintos generan una serie 96 × 96 (referencia + 4 estados), la guardan en `.rdic.h5`, la releen y calculan ZNSSD y ZNCC con la extensión: los 25 resultados (SHA-256 de 5 imágenes, de 2 datasets de imágenes y de 10 atributos de verdad de referencia; 8 valores del núcleo en hexadecimal) son idénticos. También en el mismo proceso: series con la misma semilla, datasets de dos ficheros y llamadas repetidas al núcleo idénticos; la imagen k de una serie de 3 es la de una de 5. Falta: un ensayo real completo (no hay correlación todavía). En la CI (T-12) pasa también en Ubuntu y Windows, cada máquina contra sí misma.

## D-016 · Centro del píxel `(fila r, columna c)` en `(x = c, y = r)`

- **Fecha:** 2026-11-15 · **Etapa:** 1 · **Estado:** vigente; falta verificarla con la calibración
- **Decisión:**
  - `x` es la columna e `y` es la fila.
  - El centro del píxel superior izquierdo es `(0, 0)` y la imagen ocupa `[−0,5; w − 0,5] × [−0,5; h − 0,5]`.
  - La fijan el código 0.1.0 (generador y render) y `docs/formato_proyecto.md`.
- **Riesgo:** richelieu_calibration 2.3.0 no tiene esta convención fijada para `cornerSubPix`. Medio píxel de diferencia sería un sesgo sistemático frente a R-U3 (≤ 0,01 px).
- **Verificación pendiente:** comprobarla en la calibración y en el detector de círculos.

## D-017 · richelieu_calibration como dependencia externa

- **Fecha:** 2026-11-22 · **Etapa:** 1 · **Estado:** vigente (las copias del Contexto son ahora la 2.4.1 de 2026-12-07; ver D-020)
- **Origen:** instrucciones del proyecto.
- **Decisión:**
  - richelieu_calibration (Python, repositorio aparte) es una dependencia externa.
  - Sus `api.md` y `convenciones.md` (v2.3.0) son copias de solo lectura en el Contexto y no se editan desde richelieu_dic.
  - La geometría 3D hereda sus convenciones: marco global = cámara 1 (izquierda), `X2 = R·X1 + T` con `T` en mm, y distorsión Brown-Conrady `(k1, k2, p1, p2, k3)`.
- **Consecuencias:** si la calibración cambia sus convenciones, hay que revisar `docs/convenciones.md`.
- **Pendiente antes de la etapa 4:** la calibración 2.3.0 no da covarianza (R-C6), incertidumbre real ni escala verificable (R-C2); ver `docs/api.md` §5.

## D-018 · Unidades: mm, px y µε; radianes en el núcleo

- **Fecha:** 2026-11-22 · **Etapa:** 1 · **Estado:** vigente; la excepción la cierra D-026
- **Decisión:**
  - Milímetros en el espacio y píxeles en la imagen.
  - Deformación adimensional en el código (0,005 = 5000 µε) y en µε en requisitos e informes.
  - Ángulos en radianes en el núcleo y en grados solo en la GUI.
- **Excepción abierta:** el generador sintético 0.1.0 usa grados (`rotation_deg`, `angle_deg`). Hay que pasarlo a radianes o aceptar la excepción con una entrada nueva (ver Pendientes).

## D-019 · Tests Python en `src/tests/`

- **Fecha:** 2026-11-23 · **Etapa:** 1 · **Estado:** vigente (sustituye la ubicación de los tests de D-013)
- **Contexto:** la 0.1.0 dejó los tests Python en `tests/`, en la raíz, por decisión de Claude y no del usuario; el usuario prefería `src/tests/`.
- **Decisión:** los tests Python viven en `src/tests/`. Los tests C++ siguen en `cpp/tests/`.
- **Consecuencias:**
  - Cambian `testpaths` en `pyproject.toml`, la ruta de pytest en `.github/workflows/ci.yml`, el árbol del README, `CLAUDE.md` y `docs/convenciones.md`.
  - `src/tests/` no entra en el paquete: `wheel.packages` solo incluye `src/richelieu_dic`.
  - Los tests no usan rutas relativas al fichero, así que no hay que tocar su código.
- **Verificación:** `pytest` ejecutado sobre `src/tests/` (ver el registro de avance del Plan); falta la CI.
  - 2026-12-08: la CI ejecuta `src/tests/` desde un directorio ajeno contra el paquete instalado, en verde en Ubuntu y Windows (T-12).

## D-020 · Calibración 2.4.1: contrato de entrada y conflicto con R-C2

- **Fecha:** 2026-12-07 · **Etapa:** 3 · **Estado:** propuesta (actualiza lo que D-017 dice de la versión de las copias; D-017 sigue vigente)
- **Contexto:** el usuario actualizó el 2026-12-07 las copias del Contexto: `richelieu calibration api.md`, `richelieu calibration convenciones.md` y `richelieu calibration decisiones.md` (calibración 2.4.1, con la 2.5.0 en desarrollo). Respecto a la 2.3.0, el `.npz` gana `format_version` (= 1), `image_set_sha256` y `richelieu_version`; las claves de la 2.3.0 no cambian. El proyecto `.rcproj` (JSON, esquema 1) es API pública de la calibración.
- **Decisión (propuesta):**
  - richelieu_dic consume el `.npz`, no el `.rcproj`. Rechaza un fichero sin `format_version` o con una versión distinta de 1, y guarda `richelieu_version`, `format_version` e `image_set_sha256` junto a la calibración leída (`docs/api.md` §5).
  - Las copias del Contexto no llevan prefijo `claude/` y llevan la fecha de la copia. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.
- **Conflicto con los requisitos (hay que decidirlo):**
  - **R-C2 (error de longitud ≤ 0,01 % = 100 ppm):** en la calibración la escala depende del paso tecleado; con un tablero anisótropo (f12) la ambigüedad es de ≈ 53 ppm si el paso tecleado es el de X y ≈ 150 ppm si es el de Y, sin contar la incertidumbre del propio paso.
  - **Referencias:** la cruz PONTOS tiene certificado de 2012 sin incertidumbre; el patrón de círculos de la calibración está impreso y verificado con calibre, no certificado. La especificación de compra de DIC exige ±10 µm y barra certificada (D-012), y esa placa sigue pendiente de compra. Mientras tanto, una comparación mide el acuerdo, no la conformidad.
  - **R-C6:** la covarianza está decidida (D7 de la calibración) y no implementada; las `std_*` son formales y optimistas.
  - **Sistema de cámaras:** las DMK 38UX541 (las de DIC) no tienen dataset en la calibración, y los parámetros en píxeles se fijaron con las DFK 33GX264e.
- **Consecuencias:** sin escala verificable y sin covarianza no se puede cerrar la etapa 3 ni propagar incertidumbre en la etapa 4 con garantías. No cambia ningún código de la 0.1.0.
- **Verificación:** documental (lectura de las tres copias); nada ejecutado. Para cerrarlo: calibrar con las DMK y la placa certificada, medir la barra de ≈ 250 mm y comparar con su incertidumbre.

## D-021 · Visual Studio 2026 (MSVC 14.52) como compilador de referencia en Windows

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente
- **Contexto:** el plan de la etapa 1 (C-1, T-01), `CLAUDE.md` y el README daban Visual Studio 2022. En el PC de trabajo solo está instalado Visual Studio Community 2026 (v18.12, conjunto de herramientas MSVC 14.52, compilador 19.52.37029, Windows SDK 10.0.26100). El CMake del sistema (3.31.1) no tiene generador para VS 2026: elige «NMake Makefiles» y falla al no encontrar `nmake`.
- **Decisión:**
  - El compilador de referencia en Windows es MSVC de Visual Studio 2026; las condiciones del plan que dicen «MSVC 2022» se leen como «MSVC de VS 2026».
  - Para compilar el núcleo con CMake fuera de pip hace falta CMake ≥ 4.2 (generador «Visual Studio 18 2026»): el que incluye VS 2026 (4.3.1-msvc1, desde un *Developer PowerShell for VS 2026*) o un CMake 4.x instalado aparte.
  - Las opciones de compilación no cambian (D-015): `/W4 /permissive- /fp:precise`, sin `/arch`.
- **Alternativas descartadas:** instalar además VS 2022 o sus herramientas v143. No aporta nada: R-D5 exige reproducibilidad en la misma máquina, no entre versiones del compilador.
- **Consecuencias:**
  - La CI (`windows-latest`) puede usar otra versión de MSVC; los resultados entre máquinas no tienen por qué coincidir bit a bit (R-D5 no lo exige).
  - T-02: scikit-build-core usa el CMake del sistema si cumple la versión mínima de `pyproject.toml`, y el 3.31.1 no sirve con VS 2026. T-02 tiene que resolverlo (versión mínima de CMake, actualizar el del sistema o compilar desde el *Developer PowerShell*).
- **Verificación (T-01, 2026-12-08):** CMake 4.3.1-msvc1, configuración y compilación en Release con `0 Advertencia(s), 0 Errores` tras recompilar desde cero; `/W4 /permissive- /fp:precise` en la línea de `CL.exe`, sin `/arch` ni opciones de *fast math*; `ctest`: `100% tests passed, 0 tests failed out of 1` (`test_core: OK`).

## D-022 · Instalación editable: repetir `pip install -e` tras cambiar C++; CMake ≥ 4.2 en `pyproject.toml`

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve DE-3 del plan de la etapa 1)
- **Contexto:** con scikit-build-core, la extensión se compila al instalar. En T-02, `pip install -e ".[dev]"` usó el CMake 3.31.1 del sistema (cumplía `cmake.version = ">=3.20"`), que no reconoce Visual Studio 2026 (D-021), y la configuración falló.
- **Decisión:**
  - Tras cada cambio en C++ se repite `python -m pip install -e ".[dev]"`, con aislamiento de compilación (lo que ya decían `CLAUDE.md` y el README).
  - `[tool.scikit-build] cmake.version = ">=4.2"`: si el CMake del sistema es más antiguo, scikit-build-core instala un CMake de PyPI en el entorno de compilación aislado. `cmake_minimum_required` de `CMakeLists.txt` sigue en 3.20 para compilar a mano en otras plataformas.
- **Alternativas descartadas:**
  - `editable.rebuild = true` con `--no-build-isolation`: recompila más rápido, pero exige tener scikit-build-core, pybind11 y CMake en el entorno de trabajo.
  - Actualizar solo el CMake del sistema: arregla este PC, pero no protege otros entornos.
- **Consecuencias:** cada reinstalación tarda más (entorno aislado y descarga de CMake si hace falta). El `.pyd` se instala en `site-packages/richelieu_dic/` y el código Python se sigue leyendo de `src/` (instalación editable de scikit-build-core).
- **Verificación (T-02, 2026-12-08):** venv limpio con Python 3.11.9; scikit-build-core 1.1.2 usó CMake 4.5.1 (de PyPI), generador «Visual Studio 18 2026», MSVC 19.52.37029, pybind11 3.1.0; `module.cpp` con `/fp:precise` y `0 Advertencia(s)`. `HAVE_CORE` = `True`, `_core.version()` = `0.1.0`, `__version__` = `0.1.0`.

## D-023 · ZNSSD y ZNCC aceptan entradas de forma distinta con igual número de elementos

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve DE-4 del plan de la etapa 1)
- **Contexto:** en 0.1.0 la referencia NumPy aplana las entradas y los bindings (`_core.znssd`, `_core.zncc`) solo comparan el número de elementos. El comportamiento con formas distintas no estaba fijado por ningún test.
- **Decisión:** cuenta el número de elementos, no la forma. Las entradas se recorren aplanadas en orden C; con distinto número de elementos se lanza `ValueError`. Igual en la referencia, en las funciones `zncc`/`znssd` de `core` y en la extensión.
- **Alternativas descartadas:** exigir la misma forma en los bindings. Habría que cambiar también la referencia (D-002: es la especificación) y no protege de ningún error real del uso previsto, en el que el DIC pasará subsets ya extraídos.
- **Consecuencias:** sin cambios de código; `docs/api.md` §2 lo describe.
- **Verificación (T-04, 2026-12-08):** `test_reference_accepts_different_shapes`, `test_cpp_accepts_different_shapes` (formas `(4, 4)`/`(16,)`, `(16,)`/`(2, 8)`, `(2, 2, 4)`/`(4, 4)`: igualdad exacta con los arrays aplanados y C++ igual a la referencia con `rel=1e-12`) y `test_size_mismatch_rejected_everywhere` (`ValueError` en las tres versiones). Windows: 63 tests pasan con `RDIC_REQUIRE_CORE=1`.

## D-024 · `append_frames` valida todo antes de escribir; `timestamps` con forma `(N,)`

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve P-10)
- **Contexto:** `Project.append_frames` ampliaba y escribía `/images/<cam>` antes de comprobar `timestamps`. Con una longitud distinta de `N`, h5py fallaba con las imágenes ya añadidas y `<cam>_timestamps` desajustado; un escalar o una lista de longitud 1 se repetía en las `N` imágenes sin error. Un fichero así incumple R-D4 (trazabilidad).
- **Decisión:**
  - Todas las entradas se validan antes de tocar el fichero; si algo no cuadra, se lanza la excepción y el proyecto queda como estaba (tampoco se crean los datasets de una cámara nueva).
  - `timestamps` es `None` (se guarda NaN) o un array de forma exactamente `(N,)` convertible a `float64`; si no, `ValueError`. Un escalar se rechaza aunque `N = 1`.
  - `frames` debe tener 2 o 3 dimensiones (`ValueError` con un mensaje claro, en lugar del error de desempaquetado).
- **Alternativas descartadas:** escribir y deshacer si falla (más complejo y no cubre un fallo a medias de h5py); repetir un escalar en todas las imágenes (oculta errores del llamador).
- **Consecuencias:** cambio de comportamiento con entradas erróneas, anotado en `docs/api.md` §4.2 y §8. Las llamadas correctas no cambian. Un fallo de E/S de HDF5 a mitad de escritura sigue sin estar cubierto.
- **Verificación (T-06, 2026-12-08):** `test_append_frames_bad_timestamps_leave_file_unchanged` (longitud 1 y 3, forma `(1, 2)`, escalar y texto, tras 2 imágenes: `ValueError`, `n_frames == 2`, 2 marcas de tiempo e imágenes intactas tras reabrir), `test_append_frames_bad_timestamps_on_first_append_create_nothing` y `test_append_frames_without_timestamps_stores_nan`. Los 6 primeros fallaban con el código anterior. Windows: 70 tests pasan con `RDIC_REQUIRE_CORE=1`.

## D-025 · CI: Python 3.10–3.13, modo estricto y `ruff` fijado

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve DE-2 del plan de la etapa 1)
- **Contexto:** `pyproject.toml` declara `requires-python = ">=3.10"` (como las instrucciones del proyecto), pero la matriz de la CI empezaba en 3.11, así que la 3.10 nunca se probaba. Además, la CI podía quedar en verde con los tests de la extensión y de h5py omitidos.
- **Decisión:**
  - Matriz del job Python: 3.10, 3.11, 3.12 y 3.13, en `ubuntu-latest` y `windows-latest`. `requires-python` no cambia.
  - El paso de tests define `RDIC_REQUIRE_CORE=1` (T-03): sin extensión o sin h5py la CI falla.
  - Job `lint` (Ubuntu, Python 3.12): `ruff check src examples` con `ruff==0.17.6` fijado, la versión usada en local, para que una versión nueva con reglas nuevas no rompa la CI sin cambios de código. Se sube a mano.
- **Alternativa descartada:** subir `requires-python` a 3.11 (contradice las instrucciones del proyecto).
- **Consecuencias:** 8 combinaciones en el job Python. La 3.10 limita a NumPy ≤ 2.2 y SciPy ≤ 1.15, dentro de los mínimos de `pyproject.toml`. En `speckle.py` se mantiene un `int(round(...))` con `noqa: RUF046` porque con NumPy 1.x `round()` de un escalar NumPy devuelve `float`.
- **Verificación:** YAML leído con PyYAML (jobs `cpp`, `python` y `lint`). Python 3.10 **no probado** en local (no está instalado): lo prueba la primera ejecución de la CI (T-12).

## D-026 · Ángulos en radianes también en el generador sintético

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve P-1 y DE-5 del plan de la etapa 1; cierra la excepción de D-018)
- **Contexto:** D-018 fija radianes en el núcleo, pero el generador sintético 0.1.0 recibía grados: `Affine.from_strain(..., rotation_deg=...)` y `Affine.rotation(angle_deg, ...)`.
- **Decisión:** `Affine.from_strain(..., rotation=...)` y `Affine.rotation(angle, ...)`, en radianes. Sin alias en grados: no hay usuarios externos. Un ángulo positivo gira de `+x` hacia `+y` (horario en pantalla), como ya decía `convenciones.md` §4.
- **Alternativas descartadas:** aceptar la excepción por escrito (dos convenciones en el mismo paquete); mantener `*_deg` como alias (duplica la API sin usuarios que lo necesiten).
- **Consecuencias:** cambio incompatible de la API de `synthetic` (`docs/api.md` §3.3 y §8). Los datos guardados no cambian: `describe()` guarda la matriz `F`, no el ángulo, así que la verdad de referencia de un `.rdic.h5` existente sigue leyéndose igual. `examples/` no usaba rotaciones.
- **Verificación (T-13, 2026-12-08):** `grep -rn "_deg" src examples` vacío; `test_rotation_in_radians_quarter_turn` (`Affine.rotation(np.pi / 2)` lleva `(1, 0)` a `(0, 1)` respecto al centro, que no se mueve), `test_from_strain_rotation_in_radians` y `test_angle_parameters_in_radians`; los tests anteriores pasan los mismos ángulos con `np.deg2rad` y `test_describe_roundtrip` sigue pasando. Los 3 tests nuevos fallaban con el código anterior. Windows: 82 tests con `RDIC_REQUIRE_CORE=1`.

## D-027 · Definición de la API pública

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve P-6 y DE-6 del plan de la etapa 1)
- **Contexto:** `docs/api.md` §1 tenía una propuesta «por confirmar». Hace falta saber qué cambios son de API (se anotan en §8 y cuentan para la versión) antes de la 0.2.0.
- **Decisión:** se confirma la propuesta de `api.md` §1, con dos precisiones:
  - Es API: los nombres exportados en `__init__` de `richelieu_dic.synthetic` y `richelieu_dic.io`; en `richelieu_dic.core`, que es un módulo y no un paquete, las funciones y constantes sin `_` inicial (`zncc`, `znssd`, `zncc_ref`, `znssd_ref`, `HAVE_CORE`); las funciones de `rdic` en `cpp/include/rdic/core.hpp`; el formato `.rdic.h5` con su versión; y los parámetros de cálculo que fije el usuario (aún ninguno).
  - No es API: `richelieu_dic._core`, los nombres con `_` inicial y los submódulos internos salvo lo que exporte su `__init__`. `FORMAT_NAME` y `FORMAT_VERSION` (en `io.project`) quedan fuera; el formato y su atributo `format_version` sí son API.
- **Consecuencias:** los cambios de T-06, T-07 y T-13 son de API (anotados en `api.md` §8). Exportar `FORMAT_NAME`/`FORMAT_VERSION` en el futuro sería una ampliación de API.
- **Verificación:** documental (`api.md` §1 y §8).

## D-028 · Repositorio remoto en GitHub, privado, rama `main`

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (registra DE-1 del plan de la etapa 1)
- **Contexto:** la CI estaba escrita para GitHub Actions y el repositorio no tenía remoto cuando se redactó el plan de la etapa 1. El usuario creó el remoto antes de empezar las tareas.
- **Decisión:** `origin` = `github.com/PabloVen/claude_dic`, privado; rama principal `main`; la CI se ejecuta en cada push. La versión 0.1.0 lleva la etiqueta `Version-0.1.0`.
- **Consecuencias:** los minutos de Windows cuentan doble en la cuota gratuita; un run completo tarda ≈ 2,5 min. Los datos siguen fuera de git (`.gitignore`).
- **Verificación:** runs #1 a #7 en verde; el #7 con el `ci.yml` de D-025 (T-12).

## D-029 · Versión 0.2.0 al cerrar la etapa 1

- **Fecha:** 2026-12-08 · **Etapa:** 1 · **Estado:** vigente (resuelve DE-7 del plan de la etapa 1)
- **Contexto:** la etapa 1 cambia la API pública (D-027): `append_frames` (D-024), `new_result` (T-07) y los ángulos de `synthetic`, este último de forma incompatible (D-026).
- **Decisión:** versión 0.2.0 en `CMakeLists.txt`, `pyproject.toml` y el respaldo de `__version__` (`0.2.0+src`).
- **Alternativa descartada:** 0.1.1, reservada para cambios sin efecto en la API.
- **Verificación (T-15):** tras reinstalar, `HAVE_CORE` = `True`, `_core.version()` = `0.2.0` y `__version__` = `0.2.0`; 82 tests pasan con `RDIC_REQUIRE_CORE=1`.

---

## Pendientes de decisión

| # | Cuestión | Necesaria para | Documento |
| --- | --- | --- | --- |
| ~~P-1~~ | Grados o radianes en el generador sintético. **Resuelto por D-026** | Antes de ampliar la API de `synthetic` | `convenciones.md` §1 |
| P-2 | Traducción entre el marco del patrón de círculos y el marco de pose, sin reflexión | Etapa 3 | `convenciones.md` §2.4 |
| P-3 | Ejes, origen y eje de carga del marco de la probeta | Etapa 5 | `convenciones.md` §2.5 |
| P-4 | Funciones de forma y orden de sus parámetros | Etapa 2 | `convenciones.md` §6 |
| P-5 | Esquema definitivo de `.rdic.h5` y cómo se intercambia la covarianza de la calibración (el `.npz` ya está versionado) | Etapas 3 y 4 | `api.md` §5 |
| ~~P-6~~ | Qué cuenta como API pública. **Resuelto por D-027** | Antes de la 0.2.0 | `api.md` §1 |
| P-7 | Guardar el patrón de speckle completo con la verdad de referencia | Etapa 2 | `api.md` §3.4 |
| P-8 | Proveedor del patrón de calibración y de la barra | Compra antes de fin de mes | D-012 |
| P-9 | Valores reales de ruido de las DMK 38UX541 (caracterización tipo EMVA 1288) | Etapa 2 (validación con sintéticas realistas) | D-014 |
| ~~P-10~~ | Comportamiento de `append_frames` cuando `timestamps` no tiene la misma longitud que las imágenes. **Resuelto por D-024** | Antes de la etapa 8 | `api.md` §4.2 |
| P-11 | Cómo cumplir R-C2 con la escala de la calibración (paso tecleado, referencias sin incertidumbre certificada) y confirmar D-020 | Etapa 3 | D-020, `api.md` §5 |
