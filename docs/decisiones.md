# Registro de decisiones de richelieu_dic

**Fecha:** 2026-12-23 · **Original:** `docs/decisiones.md` del repositorio (no hay copia en el Contexto del Proyecto).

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
| D-012 | Patrón de calibración de círculos de 300 × 250 mm con marcas O/X/Y | 0 | Vigente (compra pendiente), modificada por D-068 y D-069 |
| D-013 | Nombre `richelieu_dic` y estructura del repositorio | 1 | Vigente (la ubicación de los tests la sustituye D-019) |
| D-014 | Generador sintético con speckle analítico, sin interpolación | 1 | Vigente |
| D-015 | Reproducibilidad: compilación y semillas | 1 | Vigente |
| D-016 | Centro del píxel `(fila r, columna c)` en `(x = c, y = r)` | 1 | Vigente (verificada con `cornerSubPix` en la T-06; falta el detector de círculos) |
| D-017 | richelieu_calibration como dependencia externa | 1 | Vigente (copias actualizadas por D-020; ampliada por D-067) |
| D-018 | Unidades: mm, px y µε; radianes en el núcleo | 1 | Vigente (excepción cerrada por D-026) |
| D-019 | Tests Python en `src/tests/` | 1 | Vigente |
| D-020 | Calibración 2.4.1: contrato de entrada y conflicto con R-C2 | 3 | Vigente, modificada por D-071 (el conflicto lo trata D-068) |
| D-021 | Visual Studio 2026 (MSVC 14.52) como compilador de referencia en Windows | 1 | Vigente |
| D-022 | Instalación editable: repetir `pip install -e` tras cambiar C++; CMake ≥ 4.2 en `pyproject.toml` | 1 | Vigente |
| D-023 | ZNSSD y ZNCC aceptan entradas de forma distinta con igual número de elementos | 1 | Vigente |
| D-024 | `append_frames` valida todo antes de escribir; `timestamps` con forma `(N,)` | 1 | Vigente |
| D-025 | CI: Python 3.10–3.13, modo estricto y `ruff` fijado | 1 | Vigente |
| D-026 | Ángulos en radianes también en el generador sintético | 1 | Vigente |
| D-027 | Definición de la API pública | 1 | Vigente |
| D-028 | Repositorio remoto en GitHub, privado, rama `main` | 1 | Vigente |
| D-029 | Versión 0.2.0 al cerrar la etapa 1 | 1 | Vigente |
| D-030 | Criterio «a nivel de códigos publicados» del DIC Challenge | 2 | Vigente, modificada por D-059 |
| D-031 | Datos de validación del DIC Challenge e imágenes de 8 bit | 2 | Vigente |
| D-032 | Funciones de forma y orden de los parámetros | 2 | Vigente (resuelve P-4) |
| D-033 | Dependencias de la etapa 2 | 2 | Vigente |
| D-034 | Formato `.rdic.h5` 0.2: resultados 2D y patrón de speckle | 2 | Vigente (resuelve P-7; sin implementar) |
| D-035 | Regla «valor con su incertidumbre» (k = 2) y sesgo de deformación provisional | 2 | Vigente |
| D-036 | Versión 0.3.0 al cerrar la etapa 2 | 2 | Vigente |
| D-037 | Tareas opcionales de la etapa 2 | 2 | Vigente |
| D-038 | Diseño del núcleo 2D: módulos, estados, rejilla y ROI | 2 | Vigente (valores por defecto provisionales; `tol` y `max_iter` en D-045) |
| D-039 | Detalles de la B-spline de referencia: inicialización, dominio y efecto del borde | 2 | Vigente |
| D-040 | Sin contracción en FMA (`-ffp-contract=off`) en GCC y Clang | 2 | Vigente (amplía D-015) |
| D-041 | Margen mínimo al borde de la imagen para la interpolación | 2 | Vigente (completa D-038) |
| D-042 | Criterio de la composición truncada de segundo orden (T-07) | 2 | Vigente (afina un criterio de T-07) |
| D-043 | Jacobiano, singularidad y estados del IC-GN de referencia (T-08) | 2 | Vigente (afina A.3, A.5 y A.7) |
| D-044 | Comparación de la ZNSSD entre C++ y la referencia cuando es casi nula (T-09) | 2 | Vigente (afina un criterio de T-09) |
| D-045 | Valores por defecto de parada del IC-GN y radio de convergencia (T-10) | 2 | Vigente (sustituye los de D-038) |
| D-046 | Estimación inicial automática en la semilla: métodos, umbrales y API (T-11) | 2 | Vigente (umbrales provisionales; completa A.6 y D-033) |
| D-047 | Rejilla, propagación y semillas automáticas: detalles de A.6 (T-12) | 2 | Vigente (`max_tries` provisional; completa A.6, A.7 y D-038) |
| D-048 | Deformación cuadrática, `max_stretch(domain)` y `SpecklePattern.from_dict` (T-13) | 2 | Vigente (completa D-032 y D-034) |
| D-049 | Formato 0.2: resultados 2D, patrón, huella y atomicidad (T-14) | 2 | Vigente (completa D-034) |
| D-050 | API `dic2d.correlate`: semillas, series con `initial`, `parameters` y criterio de error (T-15) | 2 | Vigente (valores por defecto confirmados por D-053; semillas de `initial` corregidas por D-057) |
| D-051 | Gradiente por ajuste de plano: ventana centrada, `NaN` por estado y bordes, VSG en el resultado (T-16) | 2 | Vigente |
| D-052 | MIG con diferencias centrales y umbral provisional de R-S5 (T-17, E-9) | 2 | Vigente; umbral provisional hasta T-26 |
| D-053 | Interpolante y subset por defecto: B-spline cúbica y 25 px, confirmados por E-1 y E-2 (T-19) | 2 | Vigente |
| D-054 | El criterio de ruido de deformación de C-5 usa el cizallamiento tensorial εxy, no el ingenieril γ (T-20) | 2 | Vigente |
| D-055 | Resolución espacial con sinusoides: sin ruido, desplazamiento transversal y regla de D-035 sobre la razón (T-21, E-6) | 2 | Vigente |
| D-056 | DIC Challenge 1.0 (C-7): ROI fija y método del artículo en la Sample16, regla de D-035 adaptada, muestras 2 y 4 como defecto propio (T-22, E-7) | 2 | Vigente |
| D-057 | `correlate` con `initial`: radio de convergencia, mayoría por componente y respaldo (corrige D-050; hallazgo de T-22) | 2 | Vigente |
| D-058 | DIC Challenge 2.0 (C-8): verdad de las Star, método del artículo y criterio de coherencia del 5 % (T-23, E-8) | 2 | Vigente (5 % provisional) |
| D-059 | Comparación con los códigos publicados: subset 31 en el Challenge 1.0 y qué códigos cuentan (T-24; modifica D-030) | 2 | Vigente |
| D-060 | Trazabilidad de `initial` y del núcleo usado en un resultado 2D (T-25) | 2 | Vigente |
| D-061 | Licencia MIT y repositorio público | 2 | Vigente |
| D-062 | Semilla por características en imágenes grandes (T-27; corrige D-046) | 2 | Vigente |
| D-063 | Formato de píxel Mono16 e imágenes en TIFF | 0 | Vigente (P-12 y P-13 resueltos por D-064) |
| D-064 | Lectura de los TIFF Mono16 de la cámara: bits altos, LZW y big-endian | 2 | Vigente (implementada en T-30; corregida: la cámara satura en 4094, P-14) |
| D-065 | Ruido medido de las DMK 38UX541 (T-26, E-15) | 2 | Vigente |
| D-066 | Umbral definitivo de R-S5: MIG/σ_ruido ≥ 3,9 (T-26, E-16) | 2 | Vigente (cierra lo provisional de D-052) |
| D-067 | Reparto de la etapa 3 entre richelieu_calibration y richelieu_dic | 3 | Vigente (amplía D-017) |
| D-068 | La escala la fija la máquina, con un factor sobre `T` y su incertidumbre | 3 | Vigente (modifica D-012; depende de la T-02) |
| D-069 | Placa impresa, papel de los círculos de Ø 6 mm y marco del patrón | 3 | Vigente (modifica D-012; resuelve P-2; corregida en un punto por D-075) |
| D-070 | Corrección de extrínsecos con speckle: con información previa y desactivada por defecto | 3 | Vigente |
| D-071 | Contrato del `.npz` de calibración: formato 2 con covarianza | 3 | Vigente (confirma y modifica D-020; lector en la T-05, exportación sin implementar) |
| D-072 | Montaje de la calibración | 3 | Vigente |
| D-073 | Lenguaje, dependencias y versiones de la etapa 3 | 3 | Vigente |
| D-074 | Residuo epipolar, puntos no calculables y pesos de la triangulación (etapa 3, T-04) | 3 | Vigente |
| D-075 | Una numeración reflejada se detecta por la cara visible, no por el determinante (etapa 3, T-06) | 3 | Vigente (corrige D-069) |
| D-076 | Calibración en el `.rdic.h5` 0.3 y covarianza con la escala (etapa 3, T-05) | 3 | Vigente (concreta D-068, D-071 y D-073) |
| D-077 | Generador de la placa: integración por el contorno de cada círculo (etapa 3, T-07) | 3 | Vigente |
| D-078 | Aceptación de la calibración: «escala conocida», y se mantienen las vistas a ±30° (etapa 3, T-08) | 3 | Vigente |
| D-079 | `correlate` empareja izquierda y derecha a 25°; orden 1 para la corrección de extrínsecos (etapa 3, T-14) | 3 | Vigente |
| D-080 | Corrección de extrínsecos: giro de cada cámara, siempre que los datos basten (etapa 3, T-15) | 3 | Vigente (completa D-070) |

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
  - **Aclaración (2026-12-10):** ese es el equipo de **producción**, donde se usará la aplicación. El desarrollo y las pruebas se hacen en otro PC, con un Intel Core i7-11800H. Los tiempos medidos en desarrollo son orientativos; los objetivos se comprueban en el de producción.
- **Regla:** ninguna optimización de velocidad puede empeorar los requisitos de precisión (R-T3).

## D-012 · Patrón de calibración de círculos de 300 × 250 mm con marcas O/X/Y

- **Fecha:** 2026-11-15 · **Etapa:** 0 · **Estado:** vigente; compra pendiente (prevista antes de fin de noviembre de 2026). En la etapa 3 se usa la placa impresa (D-069) y la máquina en lugar de la barra (D-068)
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
  - ~~Fijar la traducción entre el marco del patrón (Y hacia arriba) y el marco de cámara (Y hacia abajo).~~ Resuelto por D-069.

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
  - Compilación sin `-ffast-math` ni `-march=native`: `/fp:precise` en MSVC y `-fno-fast-math` en los demás compiladores (más `-ffp-contract=off` desde D-040).
  - Sumas compensadas (Kahan) en el núcleo.
  - Semillas explícitas en todo el código. Cada imagen de una serie deriva su semilla con `SeedSequence.spawn`, así que la imagen k no cambia si cambia la longitud de la serie.
- **Requisito:** R-D5, mismo resultado bit a bit en la misma máquina.
- **Verificación:** test de series reproducibles. Falta la doble ejecución de un ensayo completo.
  - 2026-12-08 (T-09, Windows, MSVC 19.52): `src/tests/test_reproducibility.py`. Dos procesos Python distintos generan una serie 96 × 96 (referencia + 4 estados), la guardan en `.rdic.h5`, la releen y calculan ZNSSD y ZNCC con la extensión: los 25 resultados (SHA-256 de 5 imágenes, de 2 datasets de imágenes y de 10 atributos de verdad de referencia; 8 valores del núcleo en hexadecimal) son idénticos. También en el mismo proceso: series con la misma semilla, datasets de dos ficheros y llamadas repetidas al núcleo idénticos; la imagen k de una serie de 3 es la de una de 5. Falta: un ensayo real completo (no hay correlación todavía). En la CI (T-12) pasa también en Ubuntu y Windows, cada máquina contra sí misma.

## D-016 · Centro del píxel `(fila r, columna c)` en `(x = c, y = r)`

- **Fecha:** 2026-11-15 · **Etapa:** 1 · **Estado:** vigente; verificada con `cornerSubPix` (2026-12-23); falta el detector de círculos (T-13)
- **Decisión:**
  - `x` es la columna e `y` es la fila.
  - El centro del píxel superior izquierdo es `(0, 0)` y la imagen ocupa `[−0,5; w − 0,5] × [−0,5; h − 0,5]`.
  - La fijan el código 0.1.0 (generador y render) y `docs/formato_proyecto.md`.
- **Riesgo:** richelieu_calibration 2.3.0 no tiene esta convención fijada para `cornerSubPix`. Medio píxel de diferencia sería un sesgo sistemático frente a R-U3 (≤ 0,01 px).
- **Verificación con `cornerSubPix` (etapa 3, T-06, 2026-12-23):** sigue esta convención. Con los parámetros de
  richelieu_calibration (ventana de 11) y 200 esquinas sintéticas, el sesgo medio + 2u es ≤ 0,0033 px por eje, con y sin
  ruido; si su origen fuera `(0,5; 0,5)`, sería de 0,5 px. Mismas cifras con OpenCV 5.1.0 y con la 5.0.0 que
  usa la calibración. Cada esquina suelta tiene un error de ≈ 0,017 px (1σ) según su posición y ángulo, aun sin ruido.
- **Verificación pendiente:** el detector de círculos (T-13).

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

- **Fecha:** 2026-12-07 · **Etapa:** 3 · **Estado:** vigente desde el 2026-12-23, modificada por D-071 (se admite también el formato 2). Era una propuesta; actualiza lo que D-017 dice de la versión de las copias, y D-017 sigue vigente
- **Contexto:** el usuario actualizó el 2026-12-07 las copias del Contexto: `richelieu calibration api.md`, `richelieu calibration convenciones.md` y `richelieu calibration decisiones.md` (calibración 2.4.1, con la 2.5.0 en desarrollo). Respecto a la 2.3.0, el `.npz` gana `format_version` (= 1), `image_set_sha256` y `richelieu_version`; las claves de la 2.3.0 no cambian. El proyecto `.rcproj` (JSON, esquema 1) es API pública de la calibración.
- **Decisión:**
  - richelieu_dic consume el `.npz`, no el `.rcproj`. Rechaza un fichero sin `format_version` o con una versión distinta de 1 (desde D-071, distinta de 1 y de 2), y guarda `richelieu_version`, `format_version` e `image_set_sha256` junto a la calibración leída (`docs/api.md` §5).
  - Las copias del Contexto no llevan prefijo `claude/` y llevan la fecha de la copia. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.
- **Conflicto con los requisitos (se trata en D-068, la escala, y en D-071, la covarianza):**
  - **R-C2 (error de longitud ≤ 0,01 % = 100 ppm):** en la calibración la escala depende del paso tecleado; con un tablero anisótropo (f12) la ambigüedad es de ≈ 53 ppm si el paso tecleado es el de X y ≈ 150 ppm si es el de Y, sin contar la incertidumbre del propio paso.
  - **Referencias:** la cruz PONTOS tiene certificado de 2012 sin incertidumbre (corregido el 2026-12-23: declara 0,01 mm sin factor k; D-068); el patrón de círculos de la calibración está impreso y verificado con calibre, no certificado. La especificación de compra de DIC exige ±10 µm y barra certificada (D-012), y esa placa sigue pendiente de compra. Mientras tanto, una comparación mide el acuerdo, no la conformidad.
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

## D-030 · Criterio «a nivel de códigos publicados» del DIC Challenge (DE-1)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente, modificada por D-059
- **Contexto:** el criterio de salida de la etapa 2 en el Plan es «DIC Challenge 2D a nivel de códigos publicados», que no es medible tal cual (aviso A-1 de `plan_etapa2.md`).
- **Decisión:**
  - En las muestras 14 y 15 del Challenge 1.0 y en el Challenge 2.0, el ruido y el sesgo (y el MEI en el 2.0) del código propio deben quedar **dentro del intervalo** de los códigos locales (por subsets) publicados. El **objetivo** es no ser peor que su mediana.
  - Las cifras del 2.0 se recalculan con el mismo método para el código propio y para los publicados, a partir de `Results/` (§1.8 de `validacion_etapa2.md`). Las del 1.0 se leen de las tablas 4 a 8 del artículo, que en el PDF son imágenes.
  - Si alguna cifra no se puede obtener con una incertidumbre aceptable, se sustituye por OpenCorr y DICe ejecutados sobre las mismas imágenes y con los mismos parámetros. En ese caso, el ruido y el sesgo propios deben ser ≤ 1,5 veces los suyos (provisional). OpenCorr y DICe se compilan fuera del repositorio (D-001).
- **Alternativas descartadas:** exigir ser mejor que todos los códigos (no es el propósito del Challenge); comparar solo con globales o con todos (los globales filtran de otra forma).
- **Consecuencias:** C-7 y C-8 de `plan_etapa2.md` quedan medibles. Con los ficheros de `Results/`, la comparación con el 2.0 no necesita digitalizar figuras.
- **Verificación:** T-24.

## D-031 · Datos de validación del DIC Challenge y tratamiento de las imágenes de 8 bit (DE-2)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** el usuario ha copiado el DIC Challenge 2D 1.0 y 2.0 y los dos artículos en `datasets/`. Todas las imágenes son de 8 bit, y R-D1 dice «nunca 8 bit» (aviso A-2).
- **Decisión:**
  - Los datos siguen fuera de git, en `datasets/dic_challenge_1/` y `datasets/dic_challenge_2/` (o `RDIC_DATASETS`). En git solo van el inventario (`validacion/inventario_datasets.json`, con el SHA-256 de cada imagen) y el lector (`validacion/datos.py`).
  - Las imágenes ajenas se procesan en memoria como `float64`, sin reescalar. R-D1 se aplica a las imágenes propias. Si alguna vez se archivan en `.rdic.h5`, van como `uint16` con sus valores 0–255 y `bit_depth = 8` en la cámara.
  - La verdad de referencia se convierte una sola vez, en el lector, a la convención propia (lagrangiana, `x` = columna, ángulos positivos de `+x` hacia `+y`), y sus signos se comprueban con las imágenes.
  - Lista cerrada de conjuntos para R-U1 y R-U3 en C-7: **Sample3, Sample6 y Sample16**. La 16 entra, al contrario que en la propuesta del plan, porque el fichero de la mesa da las posiciones del encoder con ±0,00084 px.
- **Hallazgos que fija esta decisión** (detalle en `validacion_etapa2.md` §1.6 y §1.9):
  - En las muestras 1 y 2 (TexGen) la «Y» apunta hacia arriba (`v = −0,05·k`).
  - En la 16 la imagen se mueve hacia −x (`u = −posición`).
  - En la 3b el escalón es en y, en las filas `y ≥ 256`.
  - Las rotaciones de las muestras 8 y 9 son de −k° alrededor de (256, 256).
  - En la 14 hay que recortar las deformadas de 2049 a 2048 columnas.
  - La 12 es una TIFF de paleta.
  - Las carpetas de resultados del 2.0 tienen intercambiados los nombres Star5 y Star6.
- **Alternativas descartadas:** convertir las imágenes a 16 bit en disco (duplica datos sin ganar nada); excluir el Challenge por ser de 8 bit (es la referencia de la comunidad).
- **Consecuencias:** las muestras 10, 11, 11b, 12, 13 y 17 no tienen verdad utilizable y solo sirven para robustez y comparación cualitativa. La verdad del 2.0 (`Estrella`) es provisional hasta T-23. Para leer la verdad de las muestras 14 a 16 hace falta `openpyxl` (D-033).
- **Verificación (T-02, 2026-12-09):** `src/tests/test_validation_data.py`, 18 tests en Linux (Python 3.13, NumPy 2.5, SciPy 1.18, tifffile 2026.9) con los datos completos: pasan. Sin datos, los 18 se omiten. Dos errores introducidos a propósito (signo de `v` en la muestra 1 y centro de rotación en 255,5) hacen fallar los tests correspondientes. El inventario hecho con tifffile coincide en las 267 imágenes con una lectura independiente con PIL. Windows **no probado**.

## D-032 · Funciones de forma y orden de los parámetros (DE-3; resuelve P-4)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** el vector de parámetros del IC-GN se guarda en `.rdic.h5` y lo leen las etapas 4 y 5; cambiarlo después rompería ficheros y código.
- **Decisión:**
  - Orden de la ecuación 5.3 de la Guía de iDICs: `p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`, con `ux = ∂u/∂X`, etc. El primer orden son los 6 primeros elementos.
  - Desarrollo de Taylor con ½ en los cuadrados: `d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy` (igual `d_y` con `v`). Los parámetros son derivadas verdaderas.
  - `Δ = X − X_c` se mide en la imagen de referencia desde el centro del subset. `p[2:6]` es `H` (`convenciones.md` §4) en orden de filas.
  - Unidades: px, px/px y px/px².
- **Alternativas descartadas:**
  - Orden por componente `(u, ux, uy, v, vx, vy)`, el de Pan y OpenCorr: comparar con ellos solo exige reordenar.
  - Coeficientes polinómicos sin ½: obligan a recordar un factor 2 al pasar a deformaciones.
- **Consecuencias:** `convenciones.md` §6 fijada. La norma de parada y el escalado de parámetros usan `M = (L − 1)/2` con los factores `M`, `M²/2` y `M²` (Anexo A.5 de `plan_etapa2.md`).
- **Verificación:** T-07 (`p[2:6]` coincide con `ground_truth(...).grad`; `uxx = a` reproduce `u = ½ a Δx²`).

## D-033 · Dependencias de la etapa 2 (DE-4)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Decisión:**
  - **C++:** sin Eigen ni OpenMP en esta etapa. Los sistemas de 6 × 6 y 12 × 12 se resuelven con un Cholesky propio, para controlar el orden de las sumas (R-D5, D-015). El paralelismo es de la etapa 7, y los resultados de esta etapa son la línea base para R-T3.
  - **FFT de la estimación inicial:** `scipy.fft` en Python, sin versión C++. Su oráculo de test es la búsqueda exhaustiva con `zncc_ref` (excepción documentada a D-002: no hay versión C++ que validar).
  - **OpenCV:** `opencv-python-headless`, solo para la estimación por características (T-11). La variante con GUI trae su propio Qt y puede chocar con PySide6. Se añade a las dependencias cuando se haga T-11.
  - **openpyxl:** en el extra `dev`, para leer la verdad del Challenge (`validacion/`). No es dependencia del paquete.
  - **Tests C++:** sin framework externo. La macro `CHECK` pasa a una cabecera común (`cpp/tests/check.hpp`) cuando haya más de un test; las comparaciones masivas C++–NumPy se hacen en pytest.
- **Alternativas descartadas:** Eigen (más dependencia y menos control de la vectorización); OpenMP ya (mezcla la validación del método con la del paralelismo); GoogleTest o Catch2 (dependencia para pocos tests).
- **Consecuencias:** si en las etapas 4 o 5 hace falta álgebra lineal más seria, se reconsidera Eigen con una entrada nueva.
- **Verificación:** `pyproject.toml` (extra `dev`); T-05, T-09, T-11.

## D-034 · Formato `.rdic.h5` 0.2: resultados 2D y patrón de speckle (DE-5; resuelve P-7)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente (se implementa en T-13 y T-14)
- **Decisión:**
  - **Resultados:** `/results/dic2d_NNN/` con los datasets `x`, `y` `(N,)`; `p` `(N, 6|12)`; `znssd` `(N,)`; `iterations` `(N,)` `int16`; `status` `(N,)` `uint8`; y `sigma_formal` `(N, 6|12)`. También el atributo `grid_shape`. Compresión gzip con shuffle, y los atributos `kind`, `parameters`, `inputs` y `provenance` como en 0.1.
  - `parameters` guarda **todos** los parámetros con su valor efectivo, también los que se dejaron por defecto. `inputs` guarda la cámara, los índices y el SHA-256 de cada imagen (R-D4).
  - **Patrón de speckle:** `centers`, `sigmas` y `amplitudes` como datasets en `/ground_truth/pattern`, más los atributos del dominio y de las intensidades.
  - Ficheros nuevos con `format_version = "0.2"`. Los 0.1 se siguen abriendo (misma versión mayor) y admiten resultados nuevos.
- **Alternativas descartadas:**
  - El patrón como atributo JSON: los atributos HDF5 tienen un límite práctico de 64 KB y un patrón de 4504 × 4504 px tiene del orden de 10⁶ motas.
  - Guardar solo la semilla: NumPy no garantiza el mismo flujo de `Generator` entre versiones.
  - Un fichero por resultado: rompe D-003.
- **Consecuencias:** P-5 (esquema definitivo e intercambio de la covarianza) sigue abierto para las etapas 3 y 4.
- **Verificación:** T-14 (ida y vuelta exacta; fichero 0.1 que admite resultados; escritura atómica como D-024).

## D-035 · Regla de decisión «valor con su incertidumbre» y sesgo de deformación provisional (DE-6)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** la regla del proyecto («el valor medido, con su incertidumbre, por debajo del exigido») necesita un factor de cobertura y una forma de estimar la incertidumbre. Los puntos de una misma imagen no son independientes porque sus subsets se solapan.
- **Decisión:**
  - Factor de cobertura **k = 2** (≈ 95 %).
  - **Sesgo:** se cumple si `|b̂| + 2·u(b̂) ≤ límite`. `u(b̂)` sale de la dispersión entre realizaciones independientes (patrón y ruido distintos), no entre puntos de una misma imagen.
  - **Ruido:** se cumple si `σ̂ + 2·u(σ̂) ≤ límite`. `σ̂` es la media cuadrática de las σ espaciales de cada par, y `u(σ̂)` la desviación típica entre pares dividida por √N.
  - **Sesgo del gradiente ≤ 100 µε (provisional):** la mitad de R-E1, en la misma proporción que R-U3 respecto a R-U1.
- **Choque con los requisitos (aviso):** la Etapa 0 no fija ningún sesgo de deformación. Los 100 µε son un requisito interno de la etapa 2 hasta que se revise la Etapa 0; no se relajan sin una entrada nueva.
- **Alternativas descartadas:** k = 1 (demasiado permisivo); incertidumbre con √(número de puntos) (la infravalora mucho).
- **Verificación:** C-4 y C-5 de `plan_etapa2.md` (T-19, T-20).

## D-036 · Versión 0.3.0 al cerrar la etapa 2 (DE-7)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Decisión:** 0.3.0 en los tres sitios (D-013) al cerrar la etapa. La etapa añade API (`dic2d`, formato 0.2, `Quadratic`, `SpecklePattern.from_dict`) sin romper la existente. Un cambio incompatible imprevisto se anota en `api.md` §8 y no cambia el número: con versión mayor 0 no hay compromiso de estabilidad.
- **Verificación (T-28, 2026-12-23):** tras reinstalar, `HAVE_CORE` = `True` y `_core.version()` = `__version__` = `0.3.0`; 848 tests pasan con `RDIC_REQUIRE_CORE=1`. `src/tests/test_version.py` falla si los tres sitios no coinciden.

## D-037 · Tareas opcionales de la etapa 2 (DE-8)

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Decisión:**
  - **T-26 (imágenes reales de una DMK 38UX541): se hace.** Al menos 20 imágenes estáticas de 12 bit de una probeta pintada en la configuración de referencia y pares de una superficie uniforme a varias exposiciones. Resuelve, total o parcialmente, P-9, el umbral de R-S5 (A-3) y la representatividad del ruido sintético (A-4).
  - **Validación cruzada con OpenCorr y DICe:** solo si D-030 la exige. Con `Results/` del 2.0 no hace falta para ese reto.
- **Consecuencias:** T-26 necesita al usuario (cámara, probeta, iluminación) y el software del fabricante; la adquisición propia es de la etapa 8.

## D-038 · Diseño del núcleo 2D: módulos, estados, rejilla y ROI

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente. Los valores por defecto son provisionales hasta T-10 y T-19; `tol` y `max_iter` los fija D-045 (T-10)
- **Contexto:** T-03 fija el diseño antes del código. El detalle técnico está en el Anexo A de `plan_etapa2.md`.
- **Decisión:**
  - **Módulos:**
    - Python: paquete `richelieu_dic.dic2d` con `interpolation`, `shape`, `icgn`, `initial`, `propagation`, `strain` y `quality`. Es API lo que exporta su `__init__` (D-027). `strain` no se exporta: la API de deformaciones es de la etapa 5.
    - C++: cabeceras `rdic/bspline.hpp`, `rdic/shape.hpp`, `rdic/icgn.hpp` y `rdic/propagation.hpp`, con funciones puras sobre punteros y tamaños.
  - **Interpolación:** B-spline cúbica y quíntica con prefiltrado recursivo, borde en espejo de muestra entera (como `mode="mirror"` de SciPy) e inicialización causal truncada igual en NumPy y en C++. Un punto cuya huella deformada sale de la imagen se marca; no se extrapola.
  - **IC-GN con ZNSSD**, actualización compuesta inversa. En el segundo orden se usa la matriz de 6 × 6, que trunca la composición en segundo orden; T-07 mide su error.
  - **Códigos de estado** (`uint8`): `0` convergido · `1` sin converger en `max_iter` · `2` Hessiana singular · `3` fuera de la imagen · `4` subset constante · `5` ZNCC bajo el umbral · `6` no alcanzado o fuera de la ROI · `7` divergencia o valores no finitos. Con estado distinto de 0, `p = NaN`.
  - **Rejilla:** puntos en `(x₀ + i·s, y₀ + j·s)`. Por defecto, `(x₀, y₀)` son múltiplos del paso desde el píxel (0, 0), para que dos correlaciones (y, en la etapa 4, las dos cámaras) compartan puntos. Se guarda en `parameters`.
  - **ROI:** la máscara decide qué puntos se calculan (el centro dentro de la máscara y el subset entero dentro de la imagen). El subset usa todos sus píxeles; recortarlo en bordes y grietas es de la etapa 6.
  - **Propagación:** montículo por ZNSSD con desempate por índice de rejilla; vecinos a 4. El valor inicial del vecino es la función de forma del padre evaluada en el vecino. Una semilla por componente conexa no alcanzada.
  - **Sin estado compartido entre puntos** en el núcleo: el resultado de cada punto no depende del orden ni de la composición del lote (necesario para paralelizar en la etapa 7 sin cambiar resultados).
  - **Valores por defecto provisionales:** subset 25 px, paso 8 px, orden 1, `tol = 1e-4` px (norma en el borde del subset), `max_iter = 20` y ZNCC mínimo 0,8. El interpolante por defecto se decide en T-19.
- **Consecuencias:** `api.md` §9 recoge la API propuesta (no implementada). Los parámetros de cálculo pasan a ser API cuando se implementen (D-027, punto 4).
- **Verificación:** tareas T-04 a T-16 de `plan_etapa2.md`.

---

## D-039 · Detalles de la B-spline de referencia: inicialización, dominio y efecto del borde

- **Fecha:** 2026-12-09 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** al implementar la referencia NumPy (T-04) aparecen detalles que el Anexo A.2 de `plan_etapa2.md` y D-038 no fijaban, o fijaban de forma inexacta, y uno de los criterios de aceptación de T-04 resulta imposible con el borde en espejo de D-038.
- **Decisión:**
  1. **Inicialización causal:** si la señal tiene más de `K = ⌈ln(1e-16)/ln|z|⌉` muestras (K = 28 en la cúbica; 44 y 12 en la quíntica), suma truncada de K términos; si no, la fórmula exacta del espejo (Unser, 1999; es la de SciPy). Sustituye a «o la longitud de la señal, si es menor» de A.2, que no es exacta: una imagen de 30 px fallaría frente a SciPy. Ambas ramas son deterministas y la versión C++ (T-05) las replica.
  2. **Dominio de evaluación:** `0 ≤ x ≤ W − 1`, `0 ≤ y ≤ H − 1` (centros de los píxeles extremos, D-016). Fuera, o con coordenadas no finitas, valor y gradiente son `NaN`; no se extrapola. Dentro, el soporte usa los coeficientes reflejados en espejo, como `map_coordinates(mode="mirror")`.
  3. **Tamaño mínimo:** cada lado ≥ `n + 1` muestras (4 en la cúbica, 6 en la quíntica); si no, `ValueError`.
  4. **Error relativo del gradiente** (T-04, punto 4): `max|g_analítico − g_dif| / max|g_dif|`, por componente, en puntos a ≥ 10 px del borde; el error relativo punto a punto no está definido donde el gradiente se anula.
  5. **Criterio 2 de T-04 afinado:** la rampa lineal se exige con error ≤ 1e-10 a ≥ 20 px del borde en la cúbica y a ≥ 30 px en la quíntica, no a ≥ 10 px; la constante, en todo el dominio. El espejo convierte la rampa en una «V» y el error decae como `|z|^d`. Medido por DN/px de pendiente (igual que SciPy con `mode="mirror"`, hasta 1e-14):

     | Distancia al borde [px] | 2 | 5 | 10 | 15 | 20 | 25 | 30 |
     | --- | --- | --- | --- | --- | --- | --- | --- |
     | Cúbica | 1,1e-2 | 2,2e-4 | 3,0e-7 | 4,2e-10 | 6e-13 | — | — |
     | Quíntica | 2,9e-2 | 2,3e-3 | 3,4e-5 | 5,0e-7 | 7,4e-9 | 1,1e-10 | 1,6e-12 |
- **Consecuencias:** el espejo es solo un recurso del prefiltro, pero cerca del borde el interpolante no reproduce la imagen que habría fuera de él. Con un gradiente de speckle de, por ejemplo, 100 DN/px, el error de interpolación a 2 px del borde es del orden de 1 DN, mientras que `status = 3` (A.2) solo marca los puntos cuya huella más el soporte salen de la imagen. Es una posible fuente de sesgo para los POI junto al borde (R-U3). **T-06 mide el error de interpolación en función de la distancia al borde** y, si hace falta, se decide un margen mínimo en una entrada nueva antes de T-12.
  6. **Comparación C++ = referencia** (T-05, `rel ≤ 1e-12`): `max|C++ − ref| ≤ 1e-12 · max|ref|` sobre cada array (coeficientes, valor, ∂f/∂x, ∂f/∂y), por el mismo motivo que el punto 4.
- **Verificación:** `src/tests/test_interpolation.py` (T-04 y T-05) y `cpp/tests/test_bspline.cpp` (T-05).

---

## D-040 · Sin contracción en FMA (`-ffp-contract=off`) en GCC y Clang

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente (amplía D-015)
- **Contexto:** la CI #13 (commit `88d21ee`) falló solo en Ubuntu (imagen `ubuntu-26.04`, GCC 15.2): `BSplineImage::value()` y el valor de `value_grad()` diferían en 1 ulp (≈ 2e-12 en valores de ≈ 2000), aunque ambos coincidían con la referencia NumPy. En C++, GCC contrae por defecto `a*b + c` en una instrucción FMA (`-ffp-contract=fast`; `-std=c++17` no lo cambia, al contrario que en C) cuando la arquitectura de destino la tiene, y decide en cada función qué operaciones agrupa. Clang usa `-ffp-contract=on`. MSVC no contrae con `/fp:precise` sin `/fp:contract`. Con g++ 8.3 y `-mfma` se generan 87 FMA en `bspline.cpp`; con `-ffp-contract=off`, ninguna.
- **Decisión:** `-ffp-contract=off` en GCC y Clang, junto a `-fno-fast-math` (`CMakeLists.txt`, todos los objetivos: núcleo, extensión y tests). Se mantiene el test de igualdad exacta entre `value` y `value_grad`, que es el que lo detectó. La CI muestra en Linux la arquitectura de destino de `g++` y si define `__FMA__`.
- **Justificación:** R-D5 pide el mismo resultado bit a bit en la misma máquina, y la contracción hace que el redondeo dependa de la versión del compilador y de cómo optimice cada función; también separaría Linux de Windows. El coste es pequeño: el núcleo no se compila con `-march` y las FMA solo aparecerían si el compilador apunta por defecto a una CPU con FMA.
- **Verificación:** CI #14 (commit `8d8e636`) en verde: el diagnóstico confirma que el GCC 15.2 de Ubuntu 26.04 apunta por defecto a `-march=x86-64-v3` (define `__FMA__` y `__AVX2__`); con `-ffp-contract=off`, `ctest` 2/2 en Ubuntu y Windows y pytest con 172 pasados, 18 omitidos (marcador `data`, sin datos en la CI) y 1 deseleccionado (`slow`) en los 8 jobs (Python 3.10–3.13). En local, g++ 8.3 con `-mfma` genera 87 FMA en `bspline.cpp` y ninguna con `-ffp-contract=off`.

---

## D-041 · Margen mínimo al borde de la imagen para la interpolación

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente, aceptada por el usuario el 2026-12-10 (completa D-038 y la consecuencia de D-039)
- **Contexto:** D-039 encargó a T-06 medir el error de interpolación en función de la distancia al borde. La campaña E-11 (`validacion_etapa2.md` §2.4) muestra que el borde en espejo añade un error que decae como `|z|^k` (factor 0,27 por píxel en la cúbica y 0,43 en la quíntica). Con motas de 4 px y s = 0,5 px es 40 veces el error interior en el píxel del borde (≈ 54 DN de 12 bit con la cúbica) y 2,9 veces a 2 px. Queda por debajo del 10 % del error interior a 4–6 px (cúbica) y a 8–10 px (quíntica), según el diámetro. `status = 3` (A.2) solo marca los puntos cuya huella más el soporte salen de la imagen, así que un subset junto al borde queda sesgado sin marcar.
- **Decisión:**
  1. Un POI recibe `status = 3` si alguna posición de su huella deformada (no solo el soporte) queda a menos de `m` px de un borde de la imagen: `x < m`, `x > W − 1 − m`, y lo mismo en y.
  2. `m = 6` px con la cúbica y `m = 10` px con la quíntica: exceso ≤ 10 % del error interior para motas de 3 a 5 px (≤ 1 % en la cúbica).
  3. Se comprueba en cada iteración de IC-GN con la huella actual, como el `status = 3` de A.2. El margen se guarda en `parameters` y no es configurable en la etapa 2.
- **Justificación:** la cifra sale de la medida, no de una regla de soporte. El coste es pequeño: con un subset de 25 px, el centro del POI más cercano al borde pasa de unos 14–15 px (semiancho más soporte) a 18 px (cúbica) o 22 px (quíntica); en una imagen de 4504 px es una franja despreciable. Alternativas descartadas: extrapolar fuera de la imagen (inventa datos) y ponderar el subset (es de la etapa 6).
- **Consecuencias:** T-08/T-09 (IC-GN) y T-12 (rejilla) aplican el margen; A.2 y la definición de `status = 3` de `plan_etapa2.md` ya lo recogen. T-19 comprueba que los POI junto al margen no tienen sesgo mayor que los interiores. Si el interpolante por defecto (T-19) es la quíntica, el margen efectivo es 10 px.
- **Verificación:** `validacion/error_interpolacion.py` (E-11, commit `eb79ab0`) y, al implementarlo, un test de T-09 o T-12 con un POI a `m − 1` y a `m` px del borde.

---

## D-042 · Criterio de la composición truncada de segundo orden (T-07)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente (afina el criterio 4 de T-07; no relaja ninguna cifra de la Etapa 0)
- **Contexto:** el criterio 4 de T-07 decía «el error de la composición truncada frente a la exacta es de tercer orden; al dividir `|dp|` entre 10, el error baja al menos 100 veces». Medido antes de escribir el código (prototipo) y con `shape.py`, en un subset de 25 × 25 px con `p = (0,3; −0,2; 0,01; −0,005; 0,004; 0,008; 2e-4; −1e-4; 1,5e-4; 3e-4; −2e-4; 1e-4)` y `dp` del orden de un paso de IC-GN, el error máximo es 2,6e-5 px y:
  - al dividir **solo `dp`** entre 10, baja 8,5; 9,86 y 9,99 veces en décadas sucesivas: es **lineal** en `dp`. El término que se trunca es el producto de la parte cuadrática de `p` por la de `W(dp)⁻¹` (grado 3–4 en Δ); en la primera década pesa también el término `O(|dp|²)` de invertir `W(dp)`;
  - al dividir **`p` y `dp` a la vez**, baja 100,6; 100,06 y 100,007 veces: es de segundo orden conjunto en los parámetros (tercer orden contando Δ);
  - con `dp` de primer orden la composición es exacta (≈ 4e-15 px), y con `dp = 0` no hay error.
  Lo escrito era imposible con `p` fijo.
- **Decisión:** el criterio 4 de T-07 queda así, frente a la composición exacta punto a punto (`W(dp)⁻¹` por Newton) en un subset de 25 × 25 px:
  1. exacta (≤ 1e-12 px) si `dp` es de primer orden o `dp = 0`;
  2. con `p` y `dp` de segundo orden, el error baja ≥ 90 veces al dividir ambos entre 10, y ≥ 9 veces al dividir solo `dp`, en el régimen asintótico (desde `0,1·dp`);
  3. el error con los valores de arriba (2,6e-5 px) se registra como cifra informativa.
- **Justificación:** lo que importa al IC-GN es que la truncación se anule con `dp → 0`: en el punto fijo (`dp = 0`) la composición es exacta, así que no desplaza la solución convergida, solo el camino. Lo comprueba T-08 frente al oráculo FA-GN (A.4).
- **Verificación:** `src/tests/test_shape.py` (`test_second_order_exact_with_first_order_dp`, `test_second_order_truncation_scaling`).

---

## D-043 · Jacobiano, singularidad y estados del IC-GN de referencia (T-08)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente (afina A.3, A.5 y A.7 de `plan_etapa2.md`; no cambia ninguna cifra de aceptación)
- **Contexto:** al prototipar el IC-GN (imagen analítica de 6 cosenos, 200 × 200 px, subset de 25 px, inicio a 0,5 px de la verdad) aparecen dos problemas en el Anexo A.3, que sigue a Pan et al. (2013), y detalles que A.5 y A.7 no fijaban:
  1. **Convergencia lineal.** Con `J_i = ∇f_i·∂W/∂p` sin centrar y sin la derivada de la normalización de la ZNSSD, ‖Δp‖ (norma de A.5) baja de forma lineal: 2e-6 px (orden 1) y 1e-4 px (orden 2) tras 15 iteraciones. Centrando `J` y quitándole la componente a lo largo de `f̂ = (f − f̄)/Δf`, que es el Gauss-Newton exacto de la ZNSSD en forma compuesta inversa, la secuencia es 5e-1, 2e-2, 1e-5, 2e-9, 2e-13 px (orden 1) y 5e-1, 4e-2, 1e-4, 2e-7, 5e-10, 1e-12 px (orden 2). La Hessiana sigue siendo constante por POI y el punto fijo pasa a ser el mínimo exacto de la ZNSSD.
  2. **Singularidad no detectada.** Un Cholesky con escalado de Jacobi (diagonal → 1) no detecta franjas verticales (`cos(2πx/20)`): normaliza la columna de `v`, que solo contiene redondeo, y devuelve `status 0`.
- **Decisión:**
  1. **Jacobiano:** `J` centrado (se resta la media de cada columna) y proyectado: `J ← Jc − f̂ (f̂ᵀ Jc)`; `H = JᵀJ`, una vez por POI. Residuo `r = (f − f̄) − (Δf/Δg)(g − ḡ)`, `Δp = −H⁻¹ Jᵀ r` y actualización compuesta inversa (A.4).
  2. **Hessiana singular (`status 2`):** Cholesky propio de `H` expresada en los parámetros escalados con los factores de A.5 (`1, M, M²/2, M²`, con `M = (L − 1)/2`); singular si un pivote es ≤ 1e-12 veces el mayor elemento diagonal de esa matriz escalada.
  3. **Subset constante (`status 4`):** `Δf ≤ 1e-10·√n·max(max|f|, 1)`; lo mismo para `g` en cada iteración (provisional).
  4. **Iteraciones:** `iterations` es el número de actualizaciones de `p`. Convergido (`0`) cuando ‖Δp‖ < `tol` tras actualizar; `1` si se hacen `max_iter` actualizaciones sin converger. La ZNSSD y `sigma_formal` se evalúan con la `p` final (un muestreo más de `g`).
  5. **Divergencia (`7`):** `p0` o `p` no finitos, `W(Δp)` no invertible en la composición, o ‖p − p₀‖ (norma de A.5) > `L` px.
  6. **Fuera de la imagen (`3`):** alguna posición del subset de referencia, o del deformado con la `p` actual, a menos de `m` px del borde (D-041: 6 px con la cúbica y 10 px con la quíntica); se comprueba antes de cada muestreo.
  7. `icgn_ref` no asigna el `5` (ZNCC bajo el umbral) ni el `6` (no alcanzado): son de la correlación completa (T-10 a T-12).
  8. `sigma_formal = √diag(s²·H⁻¹)`, con `s² = Σr²/(n − n_p)` y la `H` proyectada (A.10).
- **Justificación:** con la convergencia lineal, `tol = 1e-4` px pide 10–15 iteraciones en lugar de 3–4, y el resultado depende más de `tol`. El escalado de A.5 da a todos los parámetros las mismas unidades (px en el borde del subset), que es lo que exige comparar pivotes con el mayor.
- **Consecuencias:** T-09 implementa lo mismo en C++. Medido con `icgn_ref` (cúbica, valores por defecto): 3–4 iteraciones desde 0,5 px; 6 o menos hasta 1e-8 px (criterio añadido a T-08).
- **Verificación:** `src/tests/test_icgn.py` (`test_convergencia_casi_cuadratica`, que falla si se quita la proyección; `test_hessiana_singular` con franjas en x, en y y diagonales).

---

## D-044 · Comparación de la ZNSSD entre C++ y la referencia cuando es casi nula (T-09)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente (afina el criterio 1 de T-09; no relaja ninguna cifra de la Etapa 0)
- **Contexto:** el criterio 1 de T-09 pide que la ZNSSD de C++ y la de la referencia coincidan con `rel 1e-12` tras 5 iteraciones fijas, en 200 POI de un par sintético con ruido y en la imagen analítica de T-08. Con ruido (ZNSSD ≈ 1e-3) se cumple: diferencia relativa ≤ 2,6e-14. En la imagen analítica, sin ruido, la ZNSSD vale entre 5e-16 y 3e-6 y la diferencia relativa llega a 1,2e-11 (cúbica, orden 2) y 1,6e-8 (quíntica, orden 2), con diferencias absolutas ≤ 1,2e-18. Es cancelación: la ZNSSD es `Σ (f̂ − ĝ)²` y, con un ajuste casi perfecto, `f̂ − ĝ` pierde los dígitos que `f̂` y `ĝ` tienen en común; la diferencia absoluta medida va como `c·√ZNSSD` con `c` entre 3e-16 y 2e-15, y ningún orden de sumas la evita. Los parámetros sí coinciden: ‖s·Δp‖∞ ≤ 1,3e-14 frente a 1e-10.
- **Decisión:** la ZNSSD se compara con `|ZNSSD_C++ − ZNSSD_ref| ≤ max(1e-12·ZNSSD, 1e-14·√ZNSSD)`. Con ZNSSD ≥ 1e-4 (cualquier imagen con ruido de cámara) es exactamente `rel 1e-12`; por debajo, el término de cancelación tiene 5 veces de margen sobre lo medido. `sigma_formal` (que no estaba en el criterio y se compara además) usa `rel ≤ max(1e-10, 1e-14/√ZNSSD)` por la misma razón (sale de `Σr²`).
- **Justificación:** la cifra de `p`, que es la que importa para la medida, no cambia. La ZNSSD casi nula solo se da con imágenes sin ruido.
- **Verificación:** `src/tests/test_icgn.py` (`test_cpp_iteraciones_fijas`).

---

## D-045 · Valores por defecto de parada del IC-GN y radio de convergencia (T-10)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente, `tol` aceptado por el usuario el 2026-12-10 (sustituye los valores provisionales de D-038)
- **Contexto:** la campaña E-10 (`docs/validacion_etapa2.md` §3) mide el efecto de `tol` y el radio de convergencia con imágenes sintéticas con ruido: 64 condiciones (subsets 15–31 px, órdenes 1 y 2, B-spline 3 y 5, dos estados y dos patrones). La regla escrita en T-10 («el mayor `tol` cuyo efecto sobre σ y sesgo es ≤ 0,001 px») da `tol = 1e-2`, con un efecto de 2,2e-4 px. Pero con `1e-2` un POI aislado cambia hasta 0,02 px, y las derivadas, hasta 5e-3 (RMS 1,6e-4). Supera el aviso de 1e-5 en el RMS de las derivadas que fijaba el plan de T-10, que es el 5 % de R-E1. Con `1e-3`, el RMS de las derivadas aún es 1,6e-5; con `1e-4`, 1,6e-6.
- **Decisión:**
  - `tol = 1e-4` px (norma de A.5) por defecto. Es una desviación de la regla escrita, más estricta, y la aceptó el usuario. El coste es ≈ 1 iteración por POI respecto a `1e-2` (mediana 4 frente a 3).
  - `max_iter = 35` por defecto, en lugar de 20. Es el menor múltiplo de 5 ≥ 2 × p99,9: p99,9 = 17 sobre 772 534 POI convergidos con `tol = 1e-4`, juntando el estudio de `tol` y el radio. Con subset 15 y orden 2 el p99,9 es 58, así que esa combinación perderá algunos POI con estado 1.
  - **Radio de convergencia** en traslación (≥ 99 % convergidos a la verdad, B-spline cúbica): 3,5 / 4,0 / 4,5 / 5,0 px con orden 1 y 2,0 / 3,0 / 3,5 / 4,0 px con orden 2, para subsets de 15 / 21 / 25 / 31 px. En rotación (inicio sin derivadas), ≥ 10° en todos los casos (no se probó más).
  - **Precisión exigida a la estimación inicial (T-11):** ≤ 2,25 px con la configuración de referencia (subset 25, orden 1) y ≤ 1,75 px con orden 2.
- **Justificación:** el criterio de parada no debe añadir error apreciable a lo que se mide, y las deformaciones salen del campo de desplazamientos o de las derivadas del subset. Con `1e-4`, el cambio por POI es ≤ 2e-4 px y el de las derivadas ≤ 1,6e-6 RMS, despreciable frente a R-U1 y R-E1. Más allá del radio aparecen convergencias falsas (`status = 0` en otro mínimo): 1,3 % a 5 px y 32 % a 8 px con subset 25.
- **Verificación:** `validacion/convergencia.py --tol 1e-4`, `src/tests/test_convergencia.py`; valores por defecto iguales en `icgn_ref`, `rdic::IcgnOptions` y `_core.icgn_batch` (`test_valores_por_defecto_d045` y `test_icgn.cpp`).

---

## D-046 · Estimación inicial automática en la semilla: métodos, umbrales y API (T-11)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente; los umbrales marcados «provisional» los revisan T-19 o T-22 con datos (completa el Anexo A.6 y D-033)
- **Contexto:** la T-11 da el valor inicial del IC-GN en la semilla sin intervención del usuario, con error ≤ 2,25 px (subset 25, orden 1) y ≤ 1,75 px (orden 2) según D-045. El Anexo A.6 fija los dos métodos (ZNCC por FFT y afín por características) pero no los umbrales, el tamaño de la búsqueda, cómo se recorta la imagen para SIFT ni qué se hace si los dos fallan. Prototipo y tests con 512 × 512 px, speckle de 4 px y la cámara por defecto.
- **Decisión:**
  - **FFT** (`estimate_translation_fft`): plantilla del tamaño del subset centrada en un POI **entero** (la rejilla de A.6 es entera); búsqueda de semiancho `R = ⌈max(H, W)/4⌉` por defecto (C-3: ¼ del campo), recortada a la imagen; máximo entero y refinamiento parabólico por eje; calidad = razón entre el máximo y el segundo máximo fuera de un cuadrado de semilado `max(2, t // 4)`. Se acepta para el IC-GN si la razón es ≥ **1,2** (provisional).
  - **Características** (`estimate_affine_features`): recortes locales alrededor de la semilla (semilado `R` en la referencia y `2R` en la deformada), para que el coste no dependa del tamaño de la imagen; copia a 8 bit con los percentiles 0,5 y 99,5 del recorte, **solo para detectar**; SIFT de OpenCV con sus parámetros por defecto; prueba de razón de Lowe **0,75**; parejas ordenadas por coordenadas antes de `cv2.estimateAffine2D` (RANSAC, umbral **2 px**, 2000 iteraciones, confianza 0,999, 10 iteraciones de refinamiento) con `cv2.setRNGSeed(ransac_seed)`; mínimo **10** parejas coherentes (provisional). La afín se traduce a `p` en la semilla con `affine_to_params` (segundas derivadas nulas).
  - **Elección automática** (`estimate_seed`): primero la FFT y, si no basta, características. Cada estimación se comprueba con el IC-GN en la semilla (`tol` y `max_iter` de D-045; `_core.icgn_batch` si está compilado): se acepta si converge (`status = 0`) con ZNCC = 1 − ZNSSD/2 ≥ **0,8** (umbral provisional de A.6). Si ninguna se acepta, `SeedError` (subclase de `RuntimeError`) con el motivo de cada intento: un fallo explícito, nunca un valor.
  - **Punto semilla:** `choose_seed` elige entre los candidatos que se le pasan el de mayor SSSIG (`Σ|∇f|²` del subset, con diferencias centrales: solo ordena, no mide); en empate, el menor índice. Las componentes conexas de la ROI y la rejilla de candidatos son de la T-12.
  - **API (D-027):** se exportan `estimate_seed`, `SeedResult` y `SeedError`. `zncc_fft`, `estimate_translation_fft`, `estimate_affine_features`, `affine_to_params`, `sssig` y `choose_seed` quedan en `richelieu_dic.dic2d.initial` sin exportar, para que la T-12 y la T-15 puedan cambiarlas.
  - **Dependencia:** `opencv-python-headless>=4.8` en `dependencies` (D-033); probado con OpenCV 5.1.0.
- **Justificación (medido):** la ZNCC por FFT coincide con la búsqueda exhaustiva con `zncc_ref` a ≤ 1e-15, también con +60 000 de nivel medio (la ventana se centra antes de la FFT). En traslaciones de hasta (120,3; −80,1) px, el error de la FFT es ≤ 0,032 px y el de las características ≤ 0,0063 px, frente a los 2,25 px exigidos; con rotaciones de 2° a 10° (y 50 px de traslación), las características dan ≤ 0,066 px y las derivadas con error ≤ 6e-5. La razón de máximos fue de 1,21 a 1,58 en las traslaciones y rotaciones de los tests (el mínimo, con 10° de rotación) y ≥ 1,27 en las 50 realizaciones, frente a 1,07 con una imagen sin relación y 1,01 con ruido sin textura. El margen hasta 1,2 es estrecho con 10°: si una rotación algo mayor bajara de 1,2, la estimación pasaría a características, que es el comportamiento previsto; la protección contra una semilla falsa es la comprobación con el IC-GN, no la razón. Con imágenes sin textura o sin relación, ningún método supera el IC-GN con ZNCC ≥ 0,8 (sin relación, el máximo de la FFT tiene ZNCC 0,67). RANSAC da la misma afín en dos llamadas, en dos procesos y con 1 hilo o con todos. Coste por semilla en 512 × 512 px (i7-11800H): ≈ 8 ms la FFT y ≈ 0,1 s las características (≈ 0,2 s sobre la imagen entera en el prototipo).
- **Verificación:** `src/tests/test_initial.py` (criterios 1 a 6 de la T-11, más argumentos, `affine_to_params` exacto a 1e-12 y SSSIG).

---

## D-047 · Rejilla, propagación y semillas automáticas: detalles de A.6 (T-12)

- **Fecha:** 2026-12-10 · **Etapa:** 2 · **Estado:** vigente; `max_tries` es provisional (completa el Anexo A.6, A.7 y D-038)
- **Contexto:** la T-12 implementa la rejilla y la propagación guiada por fiabilidad en NumPy (`dic2d/propagation.py`) y en C++ (`rdic/propagation.hpp`). A.6 y D-038 fijan el algoritmo pero dejan abiertos los límites exactos de la rejilla, qué se guarda en un POI rechazado, cómo se eligen las semillas automáticas cuando la primera falla y cómo se cuentan los POI en E-13.
- **Decisión:**
  - **Rejilla:** POI en `x₀ + i·s` (y lo mismo en `y`) dentro de `[M + m, W − 1 − M − m]`, con `M = subset // 2` y `m` el margen de D-041 (6 px con la cúbica, 10 con la quíntica). Así se aplica D-041 también en la rejilla (estaba pendiente desde la T-06). Por defecto `(x₀, y₀) = (0, 0)`; `grid_origin` acepta cualquier par de enteros. La rejilla es el rectángulo completo, en orden de filas; la ROI solo marca qué POI son elegibles (centro dentro de la máscara).
  - **Propagación:** montículo mínimo por `(ZNSSD, índice)`; vecinos a 4 en el orden arriba, abajo, izquierda, derecha; cada POI se evalúa una sola vez, desde `transfer_params` del padre (desplazamiento y derivadas de la función de forma en `Δ`; las segundas derivadas se copian). Todas las semillas se evalúan antes de sacar el primer POI, así que su orden no cambia el resultado.
  - **Estados 5 y 6** (A.7): el 5 (convergido con ZNCC < `zncc_min`) conserva `znssd` e `iterations` para diagnóstico, con `p` y `sigma_formal` `NaN`; el 6 (no elegible o no alcanzado) tiene 0 iteraciones y todo `NaN`. Los POI con estado distinto de 0 no propagan. En C++, `kLowZncc` y `kUnreached` se añaden a `IcgnStatus`.
  - **Semillas automáticas** (`auto_seeds`): una por componente conexa a 4 de los POI elegibles, de la mayor a la menor. En cada una, candidatos por SSSIG decreciente y `estimate_seed` (T-11, D-046) hasta el primero válido, con un máximo de `max_tries = 20` (provisional). Una componente sin semilla queda con estado 6. No se vuelve a sembrar dentro de una componente ya alcanzada en parte. `skip` salta las componentes que ya tienen una semilla dada.
  - **API:** `dic2d.propagation` no se exporta desde `dic2d/__init__`; la API de la correlación completa es de la T-15.
  - **E-13:** un POI es *observable* si las cuatro esquinas de su subset, deformadas con la verdad, quedan a ≥ el margen de D-041 del borde (exacto en una afín); *válido*, si termina con estado 0 a ≤ 0,1 px de la verdad. El ≥ 99,9 % de C-3 se mide sobre los observables. El patrón se genera con un margen de ½ lado, porque el por defecto (25 % + 10 px) no basta con 128 px por eje y 10° a la vez (el Anexo B lo preveía). A las 50 realizaciones al azar se añaden 14 casos extremos fijos (±10°, (±¼, ±¼) del lado y sus 8 combinaciones), porque la muestra al azar no llegaba a los límites (−9,9° a +6,9°).
- **Justificación:** con traslaciones de ¼ del campo, ≈ 44 % de los POI de la rejilla no son observables; con candidatos de SSSIG que no dependen del movimiento, 20 intentos hacen improbable (≈ 1e-7 si fueran independientes) una componente sin semilla. Conservar la ZNSSD en el estado 5 permite ver por qué se rechazó un POI (criterio 5 de la T-12: los que cruzan un salto de 5 px). Medido: C++ = referencia a ≤ 9e-15 (‖s·Δp‖) con los mismos estados e iteraciones; E-13, 64/64 semillas correctas y 172 856 de 172 857 POI observables válidos (99,9994 %; mínimo por realización 99,946 %), 0 convergencias falsas.
- **Verificación:** `src/tests/test_propagation.py`, `cpp/tests/test_propagation.cpp`, `validacion/movimiento_rigido.py` y `src/tests/test_movimiento_rigido.py`; cifras de E-13 en `validacion_etapa2.md` §11.

---

## D-048 · Deformación cuadrática, `max_stretch(domain)` y `SpecklePattern.from_dict` (T-13)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente (completa D-032 y D-034)
- **Contexto:** la T-13 añade al generador una deformación polinómica de segundo orden con coeficientes conocidos (para la verdad de las funciones de forma de orden 2 y para la T-20) y la lectura del patrón completo (P-7), que la T-14 usará para regenerar imágenes desde `/ground_truth/pattern`. El plan dejaba abiertos la parametrización, cómo dimensionar el render con un estiramiento que depende de la posición y qué validar al leer el patrón.
- **Decisión:**
  - **`Quadratic(p, center=(0, 0))`:** `p` son 12 coeficientes en el orden de DE-3, `(u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`, y son el valor y las derivadas verdaderas en `center`: `u(X) = u + ux·ΔX + uy·ΔY + ½ uxx·ΔX² + ½ uyy·ΔY² + uxy·ΔX·ΔY`, con `Δ = X − center` (lo mismo con `v`). Así `params_from_deformation(q, *center, order=2)` devuelve `p` exactamente, y `Quadratic(p, c)` es el campo que describe la función de forma de orden 2 con parámetros `p` en el POI `c`. `ValueError` si `p` no son 12 valores finitos, si `center` no es un par finito o si `det F(center) ≤ 0`. La inversa es el Newton de la clase base (`RuntimeError` si `det F ≤ 0` en algún punto, como hasta ahora).
  - **`max_stretch(domain=None)`:** la clase base acepta el rectángulo de referencia `(x0, x1, y0, y1)` en el que vale la cota; `Translation`, `Affine` y `Sinusoidal` lo ignoran (su cota es global), `Superposition` lo pasa a sus partes, y `Quadratic` devuelve el máximo exacto de σ_max(I + H) en el rectángulo, que está en una esquina porque σ_max de una matriz afín en `X` es convexa. Sin dominio, `Quadratic` lanza `ValueError`. `render_irradiance` pasa `pattern.domain`. Ampliación compatible para quien llama; una subclase propia que redefina `max_stretch` debe aceptar ahora el argumento `domain`.
  - **`SpecklePattern.from_dict(d)`:** acepta las listas de `to_dict` y arrays NumPy de cualquier tipo numérico; copia siempre a `float64` (no comparte memoria con la entrada); `i_white` e `i_black` son opcionales con los valores por defecto. `ValueError` si `centers` no es `(N, 2)`, si `sigmas` o `amplitudes` no son `(N,)`, con valores no finitos, con `sigmas ≤ 0` o si `domain` no es `(x0, x1, y0, y1)` con `x0 < x1` e `y0 < y1`. Un patrón vacío (`N = 0`) es válido.
- **Justificación:** con los coeficientes en el centro, la verdad de orden 2 es exacta por construcción y no depende de una conversión; la cota por esquinas es exacta y barata (cuatro SVD 2 × 2), mientras que una cota global no existe para una cuadrática. Con el patrón en `float64` y copiado, `from_dict(to_dict(p))` da imágenes idénticas bit a bit, también tras JSON.
- **Verificación:** `src/tests/test_quadratic.py` (42 tests: criterios 1 a 7 de la T-13); errores introducidos a propósito en `plan_etapa2.md` §10.

---

## D-049 · Formato 0.2: resultados 2D, patrón, huella y atomicidad (T-14)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente (completa D-034)
- **Contexto:** la T-14 implementa el formato `.rdic.h5` 0.2 de D-034. D-034 fija los datasets, pero deja abiertos cómo se identifica una imagen, qué parámetros son obligatorios, qué se comprueba antes de escribir y la API de `Project`.
- **Decisión:**
  - **Huella de una imagen** (`io.image_sha256`): SHA-256 de `dtype.str`, de la forma como tupla de Python y de los bytes en orden C. Dos arrays con la misma memoria y otra forma u otro tipo tienen huellas distintas. Es la misma definición que ya usaba `test_reproducibility.py`.
  - **`parameters` obligatorios** (`DIC2D_PARAMETERS`): `subset`, `step`, `order`, `degree`, `tol`, `max_iter`, `zncc_min` y `grid_origin`, sin `None`. Se admiten más claves (la T-15 añadirá las suyas, como las semillas); la lista mínima puede crecer, nunca encoger.
  - **`inputs` obligatorios:** `camera`, `frames = [referencia, actual]` y `sha256` con las dos huellas. Si la cámara tiene imágenes en el proyecto, los índices deben existir y las huellas coincidir con las guardadas. Si no las tiene (imágenes en memoria, sintéticas), la huella es la identificación.
  - **Rejilla:** `x` e `y` deben ser exactamente `x₀ + j·step`, `y₀ + i·step` en orden de filas con `grid_shape = (ny, nx)` y `grid_origin = (x₀, y₀)` (el primer POI, D-038, D-047); el ancho de `p` y `sigma_formal` es `6·order`.
  - **Tipos:** `iterations` `int16` (entero en [0, 32767]), `status` `uint8` (entero en [0, 7]); el resto `float64`. Una conversión con pérdida es un error, no un redondeo.
  - **Atomicidad:** todo se valida antes de crear el grupo; si una escritura de HDF5 falla a medias, el grupo se borra. El patrón nuevo se escribe en un grupo temporal y sustituye al anterior solo al final. Tras cualquier excepción el fichero queda como estaba (como D-024).
  - **Un patrón por proyecto**, en `/ground_truth/pattern`; `set_pattern` exige `overwrite=True` para sustituirlo.
  - **Aditividad:** escribir resultados o el patrón en un fichero 0.1 no cambia su `format_version`; los ficheros nuevos son 0.2.
  - **API:** `add_dic2d_result` (con argumentos con nombre), `dic2d_result`, `results`, `frame_sha256`, `set_pattern` y `pattern`. `dic2d_result` devuelve un `dict`; la T-15 lo envolverá en `Dic2DResult`.
- **Justificación:** las comprobaciones hacen imposible guardar un resultado que no se pueda rehacer (falta un parámetro) o que no diga de qué imágenes viene (R-D4, C-9); la rejilla exacta permite reconstruirla sin guardar sus parámetros dos veces.
- **Consecuencias:** se corrigen dos fallos previos de `io/project.py`: `new_result` dejaba un grupo vacío si los parámetros no eran serializables, y `open` lanzaba `KeyError` (leía la versión tras cerrar el fichero) con una versión mayor distinta.
- **Verificación:** `src/tests/test_io_dic2d.py` (47 tests); errores introducidos a propósito en `plan_etapa2.md` §10.

---

## D-050 · API `dic2d.correlate`: semillas, series con `initial`, `parameters` y criterio de error (T-15)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente; los valores por defecto pueden cambiar en la T-19 (anotándolo en `api.md` §8)
- **Contexto:** la T-15 crea la API pública de la correlación 2D (`correlate`, `Dic2DResult`, `vsg`; Anexo A.9) sobre la rejilla y la propagación (D-047), la estimación inicial (D-046) y el formato 0.2 (D-049). La propuesta (`api.md` §9.1) dejaba abiertos el nombre del interpolante, cómo se usan las semillas dadas y el resultado anterior de una serie, y qué se guarda en `parameters`; el criterio de la tarea decía «error ≤ 0,02 px» sin decir si era por POI o RMS.
- **Decisión:**
  - **`degree`** (3 o 5) en vez de `interpolant`: es el nombre de D-049 y del resto de `dic2d`.
  - **Parámetros de cálculo como API** (D-027, punto 4) con los valores vigentes: `subset = 25`, `step = 8`, `order = 1`, `degree = 3`, `zncc_min = 0.8`, `tol = 1e-4`, `max_iter = 35`.
  - **Imágenes:** `uint8`, `uint16`, `float32` o `float64`; pasan a `float64` sin reescalar (los cuatro tipos con los mismos valores dan resultados idénticos bit a bit).
  - **Semillas dadas:** cada punto va al POI más cercano (empate: menor índice), que debe estar a ≤ `step` y ser elegible; su valor inicial lo da `estimate_seed` y un fallo lanza `SeedError` (el usuario pidió ese punto: no se busca otro). Las componentes sin semilla dada reciben una automática.
  - **Series (`initial`):** misma rejilla y orden. IC-GN desde el `p` anterior en los POI que convergieron; los aceptados (estado 0 y ZNCC ≥ `zncc_min`) son las semillas de la propagación, que alcanza a los demás. Un POI cuyo valor anterior ya no sirve vuelve así a la propagación normal. La referencia no cambia.
  - **`parameters`:** las 8 claves de `DIC2D_PARAMETERS` con su valor efectivo (`grid_origin` = primer POI, no el ancla), más `seeds`, `auto_seeds` (posición y método), `initial`, `seed_max_tries` y `roi` (la máscara va en su dataset).
  - **`auto_seeds`** recibe `tol` y `max_iter` del usuario (antes comprobaba la semilla con los de defecto).
  - **Criterio de error de la T-15:** RMS de `(u, v)` ≤ 0,02 px (la cifra 1σ de R-U1), con el máximo informado. El máximo por POI llega a 0,020 px con orden 1 y 0,036 px con orden 2 en 192 × 192 px, así que un criterio por POI no se cumpliría siempre y no mide lo mismo que el requisito.
- **Justificación:** con `initial` desde el estado anterior, el resultado es el mismo que sin él (‖s·Δp‖ ≤ 7e-6 frente a `tol` = 1e-4) y sigue funcionando si parte del resultado anterior es malo (POI no convergidos o desplazados 11 px). Con movimientos pequeños entre estados no acelera (4,8 iteraciones de media frente a 2,9): su valor está en movimientos grandes entre estados, que es donde las semillas automáticas podrían fallar.
- **Verificación:** `src/tests/test_dic2d_api.py` (46 tests: criterios 1 a 8 de la T-15); errores introducidos a propósito en `plan_etapa2.md` §10.

---

## D-051 · Gradiente por ajuste de plano: ventana centrada, `NaN` por estado y bordes, VSG en el resultado (T-16)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** C-5 necesita un gradiente para medir el ruido y el sesgo de deformación (E-3 a E-5, T-20). La T-16 pedía `plane_fit_gradient_ref(result, n_w)` con `NaN` si falta algún POI de la ventana, los tensores de `synthetic.strain_tensors` y el VSG informado, sin decir dónde va la ventana, qué es «falta», cómo se informa el VSG ni qué hacer en los bordes.
- **Decisión:**
  - Ventana de `n_w × n_w` POI **centrada** en cada POI, con `n_w` impar ≥ 3: así la pendiente de una ventana simétrica es la derivada en el POI (exacta para un campo cuadrático en una dirección) y el VSG `(n_w − 1)·s + L` es el de la Etapa 0.
  - Mínimos cuadrados con pesos uniformes, con la pseudoinversa de `[1, ΔX, ΔY]`, común a todas las ventanas porque la rejilla es regular (se comprueba). Es el ajuste de la fórmula de la Etapa 0.
  - Un POI «falta» si su `status ≠ 0`, aunque `p` fuera finito; los POI del borde (`(n_w − 1)/2`) también dan `NaN`. No se ajusta con ventanas incompletas: cambiarían el VSG y el ruido de forma no uniforme.
  - El resultado (`PlaneFitGradient`) lleva `vsg_px` y, con `scale` en mm/px, `vsg_mm` (R-E6). La escala no interviene en `H`, que es adimensional (px/px).
  - Sin exportar desde `dic2d`: la API de deformaciones es de la etapa 5.
- **Justificación:** con ruido blanco de 0,01 px, 10⁴ ventanas independientes dan 88–90 µε frente a los 89,3 de la fórmula (paso 8, ventana 7) y 346–358 frente a 353,6 µε (paso 4, ventana 5). Con `correlate` en 256 × 256 px y afín de 1 %: sesgo ≤ 27 µε y σ 89–102 µε; la Etapa 0 esperaba unos 180 µε por la correlación entre subsets solapados, así que C-5 tiene margen en esta primera medida.
- **Verificación:** `src/tests/test_strain2d.py` (33 tests); errores introducidos a propósito en `plan_etapa2.md` §10.

---

## D-052 · MIG con diferencias centrales y umbral provisional de R-S5 (T-17, E-9)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente; el umbral, provisional aquí, se confirma con imágenes reales en **D-066**
- **Contexto:** R-S5 pide medir el MIG y fijar un umbral en la etapa 2 (C-6). La definición es la de Pan, Lu y Xie, *Opt. Lasers Eng.* 48 (2010) 469–477, ec. 5 (en `datasets/j.optlaseng.2009.08.010.pdf`): `δ_f = Σ|∇f|/(W·H)`, con derivadas «calculadas con un operador habitual (p. ej., diferencias centrales o Prewitt)». El artículo no dice cuál usó en su tabla 1 ni cómo trata el borde. Su ec. 4 y 6 dan `σ_u ≈ √2·σ/(N·δ_f)`.
- **Decisión:**
  - **Diferencias centrales** `(f[j+1] − f[j−1])/2`: el primer operador que nombra el artículo, exacto en una rampa y sin suavizado. Prewitt (÷6) también es exacto en una rampa, pero promedia tres filas y baja el MIG de motas finas.
  - Media sobre los **píxeles interiores** (el borde de 1 px no tiene vecinos). Con ROI, solo cuentan los píxeles con sus cuatro vecinos dentro, para que el salto entre la probeta y el fondo no infle el MIG.
  - Para comparar con la literatura y con el DIC Challenge (8 bit), `mig_12bit` escala por 4095/(2^b − 1).
  - Relación medida en pares estáticos: `σ_u = k·σ_ruido/MIG`, con `σ_ruido = std(I₂ − I₁)/√2` (vale también si una imagen no tiene ruido) y `σ_u` espacial de `correlate` por defecto (subset 25).
  - **Umbral provisional de R-S5:** `MIG/σ_ruido ≥ k_P95/0,02 = 3,9`, con `k_P95` de los patrones que cumplen R-S1 a R-S3. Con la cámara sintética por defecto son 110 DN/px; para el objetivo de 0,01 px (A-7), 7,7 y 219 DN/px. Se expresa como cociente porque el MIG necesario depende del ruido de la cámara.
  - El umbral **no sustituye** a R-S1 a R-S3: con motas de 7 px, `k` llega a 0,20 y el MIG global sobreestima la calidad.
- **Justificación:** E-9 (`validacion_etapa2.md` §12). 324 pares sintéticos de 256 × 256 px; en los 54 conformes, `k` = 0,070 de mediana y 0,063–0,077 de banda P5–P95 (1,1–1,4 veces `k₀ = √2/25`), sin depender del ruido ni del contraste. En el DIC Challenge, seis de los siete pares estáticos (Sample3, Sample7 y Star2, 4, 5 y 6) caen en la banda y Sample6 queda por debajo (lado conservador). La Sample16 experimental no tiene par estático: su σ_u crece con el desplazamiento (error sistemático), así que en imágenes reales el MIG predice solo la parte aleatoria.
- **Pendiente:** T-26 (imágenes reales de una DMK) fija el umbral definitivo y mide σ_ruido de la cámara real; otros subsets (`k ∝ 1/N` según el artículo) en T-19.
- **Verificación:** `src/tests/test_quality.py` y `src/tests/test_mig_umbral.py` (35 tests); errores introducidos a propósito en `plan_etapa2.md` §10.

---

## D-053 · Interpolante y subset por defecto: B-spline cúbica y 25 px, confirmados por E-1 y E-2 (T-19)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** T-19 pide fijar con datos:
  - el interpolante por defecto: el más barato que cumple R-U3 con motas de 3 a 5 px;
  - el subset por defecto: el de la Etapa 0, 25 px, salvo que los datos aconsejen otro.

  `correlate` ya usaba `degree=3` y `subset=25` (D-050, «revisables en T-19»).
- **Decisión:** se mantienen la **B-spline cúbica** (`degree=3`) y el **subset de 25 px**, junto con el paso de
  8 px y el orden 1. No cambia la API.
- **Justificación** (`validacion_etapa2.md` §4.2 y §4.3; regla de D-035):
  - **E-1** (20 pares de 512 px): σ̂ + 2u = 0,0051 px (R-U1: 0,02; objetivo: 0,01).
  - **E-2** (10 patrones de 512 px, x e y, con ruido y sin él): máx. |b̂| + 2u = 0,00069 px (R-U3: 0,01; objetivo:
    0,005).
  - **La cúbica cumple R-U3 con motas de 3, 4 y 5 px:**
    - sin ruido, 0,00096, 0,00040 y 0,00019 px;
    - con ruido, ≤ 0,0014 px con cualquier subset de 15 a 41 px.
  - **La quíntica** baja el sesgo de interpolación de 7 a 10 veces sin ruido, pero con ruido no mejora el total
    salvo con motas de 3 px. Cuesta ≈ 1,4 veces más por POI (T-05, E-12 en T-27).
  - **El subset de 25 px** cumple con margen. Uno mayor baja el ruido (≈ 1/N) a costa de resolución espacial
    (T-21). Uno menor o el orden 2 lo suben: con subset 15 y motas de 5 px la σ llega a 0,04 px.
- **Alternativas descartadas:**
  - la quíntica por defecto: más cara, sin beneficio con ruido realista;
  - el subset de 21 px: σ de 0,0062 px frente a 0,0050, sin necesidad de más resolución en esta etapa.
- **Límites:**
  - sintéticas con el ruido orientativo de la cámara por defecto (A-4, P-9);
  - con imágenes reales (T-26) se revisa si el ruido real es mucho mayor;
  - la resolución espacial frente al subset es de T-21.
- **Verificación:** `validacion/ruido_sesgo.py` y `src/tests/test_ruido_sesgo.py` (14 tests); línea base en
  `validacion/linea_base_etapa2.json`.

---

## D-054 · El criterio de ruido de deformación de C-5 usa el cizallamiento tensorial εxy (T-20)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente · **Decidida por:** el usuario, antes del código de T-20.
- **Contexto:** el Anexo B del plan escribía, para E-3, la σ de `∂u/∂X`, `∂v/∂Y` y `∂u/∂Y + ∂v/∂X` (el
  cizallamiento ingenieril γ). La Etapa 0 (R-E1, R-E2) habla de «ruido de deformación» sin decir qué componente de
  cizallamiento cuenta. En el prototipo, γ con la configuración fina daba ≈ 580 µε, por encima de los 500 de R-E2,
  mientras que εxx y εyy daban ≈ 420.
- **Decisión:** el criterio de E-3 (C-5) se aplica a las **componentes del tensor de deformación**: εxx, εyy y
  **εxy = ½(∂u/∂Y + ∂v/∂X)**. γ = 2·εxy se calcula e informa siempre.
- **Justificación:**
  - es el tensor que exige R-E5 y el que se informa como suelo de ruido en DIC;
  - con γ, una misma imagen parecería más ruidosa solo por la convención de cizallamiento.
- **Consecuencia explícita:** con γ, la configuración fina **no cumpliría** R-E2: 569 µε frente a 500 (E-3,
  `validacion_etapa2.md` §5.1). Con εxy da 284 µε, y el criterio lo fija εxx (409 µε). La estándar cumple con las
  dos convenciones (γ 139 µε).
- **Límites:** si un usuario o un informe compara con otro código que publique γ, hay que convertir (factor 2).
- **Verificación:** `validacion/deformacion.py` (`componentes`, `resumen_e3`) y `src/tests/test_deformacion.py`
  (un test comprueba que el criterio usa εxy y no γ).

---

## D-055 · Cómo se mide y se juzga la resolución espacial con sinusoides (E-6, T-21)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente · **Decidida por:** el usuario, al aprobar el plan
  de T-21 (criterios escritos antes del código).
- **Contexto:** C-8 pide que la razón de amplitudes medida con sinusoides coincida con la proyección teórica
  (±0,03 para λ ≥ 1,5·L, provisional), pero no fija las imágenes, la dirección del desplazamiento, cómo se mide la
  amplitud ni cómo entra la incertidumbre.
- **Decisión:**
  - imágenes **sin ruido** (`digitize(noise=False)`), porque A.10 formula la teoría «con imagen sin ruido»; el ruido
    solo añade dispersión y se informa aparte con la configuración de referencia;
  - desplazamiento **transversal** `Sinusoidal(component="y", along="x")`, como la estrella del DIC Challenge 2.0,
    para que T-23 sea comparable; el longitudinal se informa;
  - la teoría es la proyección por mínimos cuadrados, con pesos uniformes, de `cos(2π ξ/λ)` sobre la base de la
    forma en los N × N píxeles del subset (coeficiente constante); con orden 1, `sin(πN/λ)/(N·sin(π/λ))`;
  - la amplitud medida es el coeficiente `a` del ajuste de `v` en los POI válidos a
    `a·sin(ωx+φ) + b·cos(ωx+φ) + c`, con ω y φ conocidos; `b` (desfase) se informa;
  - la regla de D-035 se aplica a `r − r_teo`: `|r̂ − r_teo| + 2·u(r̂) ≤ 0,03` en cada (subset, orden, λ) con
    λ ≥ 1,5·L, con `u` de la dispersión entre 10 patrones independientes, y ≥ 99 % de los POI **observables**
    válidos: aquellos cuyo subset deformado (con el desplazamiento verdadero) queda dentro del margen de D-041 con
    0,1 px de holgura (`movimiento_rigido.observables(…, holgura=0.1)`), como en E-4 y E-13.
- **Desviación del plan aprobado (aprobada por el usuario tras la primera campaña):** el plan decía «≥ 99 % de POI
  válidos» sobre todos los POI. Con subset 21 y paso 4, la rejilla anclada deja la primera fila y la primera columna
  de POI justo en el margen (holgura nula), y cualquier desplazamiento hacia el borde las saca (estado 3), incluso al
  correlar una imagen consigo misma; daba 96 % de válidos y «no cumple» con |Δ| + 2u = 0,009. La holgura de 0,1 px
  (el error con el que E-5 y E-13 cuentan un POI como válido) excluye también la columna con `u` verdadero nulo, que
  sin holgura es observable pero falla por errores de 1e-4 px.
- **Justificación:** separa el error del modelo (lo que C-8 quiere comprobar) del ruido, y usa la misma regla de
  decisión que C-4 y C-5.
- **Límites:**
  - pesos uniformes: el IC-GN pondera en realidad con el gradiente de la imagen al cuadrado, y la igualdad con la
    teoría es solo en promedio sobre patrones;
  - sin comprobar con imágenes reales;
  - la holgura nula de la rejilla en el margen sigue en `correlate` (punto abierto: cambiarla afecta a la API).
- **Resultado:** C-8 (primera parte) cumplida en las 10 configuraciones, |Δ| + 2u ≤ 0,017.
- **Verificación:** `validacion/resolucion.py` y `src/tests/test_resolucion.py` (30 tests); resultados en
  `validacion_etapa2.md` §6.

---

## D-056 · DIC Challenge 1.0: cómo se juzga C-7 en la lista cerrada (E-7, T-22)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente · **Decidida por:** el usuario, en tres preguntas
  (dos antes del plan de T-22 y una tras la campaña de prueba).
- **Contexto:** C-7 pide R-U1 (σ ≤ 0,02 px) y R-U3 (sesgo ≤ 0,01 px) en la lista cerrada de D-031 (muestras 3, 6
  y 16) y que todos los conjuntos con verdad se procesen sin intervención manual. Cada conjunto tiene un solo patrón
  y una imagen por desplazamiento, así que la regla de D-035 (incertidumbre entre realizaciones independientes) no
  se aplica tal cual. El prototipo encontró además dos defectos propios de la muestra 16 y dos conjuntos que la
  configuración de referencia no puede correlar.
- **Decisión:**
  - **Configuración única:** `correlate` con sus valores por defecto (subset 25, paso 8, orden 1, cúbica,
    `zncc_min` 0,8, `tol` 1e-4, `max_iter` 35), semillas automáticas y ninguna opción por conjunto. La única
    excepción es la ROI fija de la muestra 16 (abajo). Las muestras 14 y 15 se procesan además con la
    configuración de las pautas (paso 5, rejilla en los múltiplos de 5 px; el artículo no fija el subset).
  - **Métricas por imagen:**
    - POI válidos (estado 0) sobre los observables (`movimiento_rigido.observables`, holgura 0,1 px, D-055);
    - error medio b_k y σ espacial σ_k del error, en u y en v por separado.
  - **R-U1:** σ̂ + 2u(σ̂) ≤ 0,02 px.
    - Muestras 3 y 6: σ̂ es la media cuadrática de σ_k sobre todas las imágenes, con u = std(ddof=1)/√N
      (como D-035, con las imágenes como realizaciones).
    - Muestra 16: solo el primer paso (0,1 px), como hace el artículo (A.8) para sus barras de error, con
      u = σ/√(2(N_ind − 1)).
  - **R-U3:** en cada imagen, |b_k| + 2u(b_k) ≤ 0,01 px.
    - u(b_k) = √(σ_ruido²/N_ind + u_verdad²);
    - σ_ruido es la σ de ruido del conjunto (la de R-U1);
    - N_ind = n_válidos·(paso/subset)² es el número de subsets que no se solapan;
    - u_verdad = 0,00084 px en la 16 (exactitud del encoder) y 0 en las demás.
  - **Validez:** ≥ 99 % de válidos sobre los observables en cada imagen (en la 16, dentro de la ROI).
  - **Muestra 16:**
    - ROI fija con las columnas 36 a 454 (`Conjunto.roi_columnas` en `validacion/datos.py`). Son exactamente las
      columnas en que la referencia y la imagen de 0,5 px difieren más que el ruido (std de la diferencia > 5 GL;
      lo comprueba un test).
    - Las franjas de ≈ 35 columnas a la izquierda y ≈ 30 a la derecha no siguen a la mesa. Los POI que las tocan
      miden u ≈ 0 en lugar de −1 px.
  - **Muestras 2 y 4** (MIG/σ = 0,95 y 0,34, frente a 3,9 de R-S5, D-052): defecto propio del conjunto.
    - Se procesan con la misma configuración, sin tocar nada.
    - Como información, se repiten con subsets de 41 y 61 px.
- **Desviación del plan aprobado (aprobada por el usuario tras la campaña de prueba):**
  - **Qué decía el plan:** u(b_k) con la σ espacial de cada imagen.
  - **Qué pasó:** en la muestra 16 esa σ crece con el desplazamiento (≈ 0,025·|u|) por la distorsión del objetivo
    (sistemática y ya presente en b_k). Con 0,8 px daba 0,0102 > 0,01 con b_k = 0,0070.
  - **Qué se usa ahora:** la σ de ruido del conjunto, 0,0087.
  - **Efecto en las muestras 3 y 6:** ninguno, porque su σ espacial ya es ruido.
  - La u con la σ de cada imagen se sigue guardando como información.
- **Justificación:** es la regla «valor con su incertidumbre» de D-035, con la única fuente de dispersión que estos
  datos permiten estimar. El método de la 16 es el de sus autores, y la ROI y la distorsión son defectos de las
  imágenes, no del DIC. Juzgar las muestras 2 y 4 con otra configuración sería ajustar por conjunto, y R-S5 ya
  declara inadecuado ese patrón.
- **Umbral `zncc_min` = 0,8 (A.6, provisional; D-046):** se mantiene. Todos los conjuntos con verdad que cumplen
  R-S5 dan ≥ 99 % de válidos sobre los observables. Fallan los dos que no lo cumplen (muestras 2 y 4).
- **Límites:**
  - N_ind supone que los subsets que no se solapan son independientes;
  - la muestra 3 tiene la referencia sin ruido (§1.7), así que su σ es menor que la de un par real;
  - la distorsión de la muestra 16 queda dentro de b_k (es la verdad de la mesa, no la de cada píxel);
  - las imágenes del Challenge son de 8 bit (D-031).
- **Resultado (E-7, commit `881306e`):** C-7, parte de T-22, cumplida.

  | Muestra | R-U1 | R-U3 |
  | --- | --- | --- |
  | Sample3 | 0,0052 px | 0,0047 px |
  | Sample6 | 0,0028 px | 0,0041 px |
  | Sample16 | 0,0032 px | 0,0087 px |

  Todas tienen el 100 % de POI válidos.
- **Verificación:** `validacion/challenge_1.py` y `src/tests/test_challenge_1.py` (22 tests); resultados en
  `validacion_etapa2.md` §7.

---

## D-057 · `correlate` con `initial`: radio de convergencia, mayoría por componente y respaldo (corrige D-050)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** en la T-22 (E-7), la serie de la muestra 13 con `initial` = resultado anterior dejaba imágenes con
  0 % de POI válidos (`validacion_etapa2.md` §7.6).
  - Con saltos entre estados de más del radio de convergencia (4,5 px con subset 25 y orden 1, D-045), el IC-GN
    desde el `p` anterior falla casi siempre, pero alguno converge en falso con ZNCC ≥ `zncc_min`. En la imagen 1,
    1 de 11 267 convergió, en (−12,4; 4,1) px con ZNCC 0,959, cuando el valor es (−14,4; −9,4) con ZNCC 0,998.
  - Con D-050 esa semilla bastaba para que su componente no recibiera semilla automática: la propagación moría en
    sus vecinos.
  - En otras imágenes quedaban POI falsos con estado 0: 2 a 10 por imagen, con ZNCC 0,82–0,95, a 0,5–19 px del
    valor correcto y a 2,6–7,4 px de sus vecinos (0,4–1,0 px en el resto).
  - Se reproduce en sintético: 192 px, patrón `rng = 12` y salto de 12 px dan 0,3 % de válidos con `initial`,
    frente a 84,8 % sin él; con 6 px queda un POI falso a 8 px.
- **Decisión** (solo con `initial`; firma, `parameters`, formato y núcleo C++ sin cambios):
  1. **Radio:** un candidato (POI con estado 0 en `initial`) es semilla si el IC-GN converge con ZNCC ≥ `zncc_min`
     **y** ‖Δ(u, v)‖ entre el valor convergido y el de `initial` es ≤ R(subset, orden). R es el radio de D-045
     (3,5 / 4,0 / 4,5 / 5,0 px con orden 1 y 2,0 / 3,0 / 3,5 / 4,0 px con orden 2, para subsets de 15 / 21 / 25 /
     31 px), interpolado en el subset y fijo fuera de ese rango. Más allá del radio, una convergencia es sospechosa
     de falsa (D-045).
  2. **Mayoría:** en cada componente conexa de la rejilla, si los aceptados son menos de la mitad de sus
     candidatos, se descartan todos y `auto_seeds` busca semilla en esa componente.
  3. **Respaldo** (decisión del usuario tras la campaña): si `auto_seeds` tampoco encuentra semilla en esa
     componente, vuelven los aceptados por el radio.
- **Justificación:**
  - Prototipo en la serie de la muestra 13, frente a correlar cada imagen sin `initial`:

    | Regla | Resultado |
    | --- | --- |
    | Solo el radio | Quedan POI falsos (imágenes 3, 5 y 6) |
    | Solo la mayoría | Quedan POI falsos (imagen 9) |
    | Radio y mayoría | Igual que sin `initial` en las 51 imágenes (mismos válidos, Δ ≤ 5,8e-4 px) |

  - Con radio y mayoría, sin respaldo, se perdían POI correctos. En la soldadura, que se deforma mucho, las
    semillas automáticas fallan y solo `initial` la seguía: en las imágenes 21 a 26 el código de D-050 tenía
    1,5–4,4 % de válidos (ZNCC ≈ 0,83 y la misma coherencia con los vecinos que los demás POI), y esa regla daba
    0 %.
  - El respaldo los recupera en parte (2,8–0,9 %) sin traer de vuelta ningún POI falso de las imágenes 1 a 16:
    allí hay semilla automática.
  - **Riesgo aceptado:** una semilla falsa solo puede volver si las automáticas también fallan en su componente.
    Ese caso nunca es peor que con D-050.
- **Efecto en la muestra 13** (válidos sobre todos los POI; campaña E-7 con el commit `9514880`):

  | Imágenes | D-050 | D-057 |
  | --- | --- | --- |
  | 1 y 2 | 0 % | 53 % |
  | 3 a 13 | igual | igual |
  | 14 a 26 | 33 → 1,5 % | 33 → 0,9 % |
  | 27 a 50 | 0 % | 0 % |

  - Sin `initial` (cada imagen frente a la referencia) hay 0 % desde la imagen 19. Desde la 21, la referencia fija
    ya no sirve; eso es de la etapa 6 (correlación incremental).
  - El resto del Challenge 1.0 no cambia, ni C-7. La campaña tarda 638 s en lugar de 586.
- **Verificación:**
  - `src/tests/test_dic2d_api.py`: 16 tests nuevos (tabla de radios, selección con arrays construidos, saltos
    sintéticos de 6 y 12 px y respaldo sin semillas automáticas). Todos fallan, o fallarían, con D-050.
  - Errores a propósito, todos detectados: sin radio, sin mayoría, umbral al revés, mitad exacta excluida, sin
    respaldo y respaldo siempre.
  - Campaña E-7 completa (`validacion_etapa2.md` §7.6).

---

## D-058 · DIC Challenge 2.0 (C-8): verdad de las Star, método del artículo y criterio de coherencia (T-23, E-8)

- **Fecha:** 2026-12-11 · **Etapa:** 2 · **Estado:** vigente; la tolerancia del 5 % es provisional
- **Contexto:**
  - T-23 calcula la resolución espacial y el MEI del Challenge 2.0 con las definiciones del artículo (Reu et al.,
    2022).
  - La verdad de `datos.Estrella` era provisional (T-02): fase, fila del máximo, origen de λ(x) y si la deformación
    de ±5 % «lagrangiana» era el gradiente o `E_yy` de Green-Lagrange.
  - La aceptación de T-23 pedía coherencia con T-21 sin cifra.
- **Decisión:**
  1. **Verdad:**
     - desplazamiento `v = A cos(2π(Y − 250)/λ(X))`;
     - deformación `∂v/∂Y = A cos(…)`, el gradiente: con Green-Lagrange habría una pendiente media de −6,25e-4 y
       un segundo armónico que no aparecen;
     - λ con las fórmulas del artículo tal cual, con x = X + 1: `10 + 140·x/2000` (Star 1 a 4, nota al pie) y
       `10 + 290·(x − 1)/4000` (Star 5 y 6, ec. 1);
     - la nota al pie, «de 10,07 a 149,93 px», no cuadra con su fórmula en x = 2000 (0,07 px).
  2. **Método del artículo:**
     - corte en la fila 250; razón = medida / amplitud frente a λ;
     - ℓ₁₀% = primer cruce de 0,9 del polinomio de orden 12, recorriendo desde el mayor periodo (`> λmax` si ya
       está por debajo);
     - ruido = σ (ddof = 1) del corte de la imagen de ruido;
     - MEI = σ·ℓ₁₀% (desplazamiento) o σ·ℓ₁₀%² (deformación); el de un código, la media de los tres menores.
  3. **Configuraciones:** referencia (25/8, orden 1; ε_yy por ajuste de plano de 7 POI, VSG 73) y fina (21/4,
     ventana 5, VSG 37), con la rejilla anclada en la fila 250. Barrido de subsets 9–49 (órdenes 1 y 2, paso 4)
     como información para T-24.
  4. **Criterio de coherencia con T-21:** `|ℓ₁₀%,medido / ℓ₁₀%,teo − 1| ≤ 5 %` (provisional).
     - ℓ₁₀%,teo es el mismo ajuste de orden 12 sobre la razón teórica en las mismas x: la proyección de A.10 y, en
       deformación, por la transferencia del ajuste de plano `Σ k sin(ωk)/(ω Σ k²)`.
     - Si la teoría queda fuera del rango, la medida también debe quedar.
     - Además, ≥ 99 % de POI válidos en el corte y la verdad comprobada (máximo a ±0,1 px de la fila 250, amplitud
       a ±1 % de la teoría y |pendiente| ≤ 1e-4 en Star 3).
- **Justificación:**
  - El ajuste de orden 12 tiene su propio sesgo: sobre la teoría da 99,3 px frente a 99,8 px exactos en Star 1 a 4,
    y 96,2 px en Star 5 (rango de 10 a 300 px). Comparar con el mismo ajuste aísla lo que mide el código.
  - 5 % deja margen a la dispersión inducida por el patrón en una sola realización (|razón − teoría| tiene mediana
    0,01 y llega a 0,08–0,14 en puntos sueltos). Es el doble de la mayor desviación del prototipo (2,3 %).
  - Un error del 8 % en ℓ₁₀% se detecta (test).
- **Resultado** (campaña con el commit `7b1ecf7`):
  - C-8, parte de T-23, cumplida: las 12 combinaciones, con |desv.| ≤ 2,3 %; Star 3 y 4 con la referencia, fuera del
    rango en la medida y en la teoría.
  - Desplazamiento: ℓ₁₀% de 94–98 px (referencia) y 83 px (fina); σ de 0,0056–0,0064 y 0,0072–0,0075 px; MEI de
    0,55–0,61 y 0,60–0,62 px².
  - Deformación (Star 6): ℓ₁₀% de 195 y 99 px, σ de 125 y 529 µε, MEI de 4,75 y 5,17 px².
  - Barrido: MEI del código de 0,54–0,57 px² (orden 1) y 0,33–0,35 px² (orden 2).
- **Verificación:**
  - `src/tests/test_challenge_2.py`: 26 tests, 5 de ellos con el marcador `data`.
  - Errores a propósito, todos detectados: orden del polinomio, sentido del cruce, origen de λ, ruido de la imagen
    deformada, exponente del MEI, εxx en lugar de εyy y tolerancia del 10 %.
  - Resultados en `validacion_etapa2.md` §8.

---

## D-059 · Comparación con los códigos publicados: configuración del 1.0 y qué códigos cuentan (T-24, modifica D-030)

- **Fecha:** 2026-12-12 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:**
  - D-030 pide ruido y sesgo (y MEI en el 2.0) dentro del intervalo de los códigos locales publicados.
  - Con la configuración por defecto (subset 25), el ruido de Sample14 da 0,0162 px y el máximo publicado es 0,015.
  - El artículo de 2018 no dice qué configuración usó cada participante ni qué códigos son locales.
- **Decisión** (la 1 y la 5 son del usuario, **conociendo ya las cifras**):
  1. El Challenge 1.0 se juzga con **subset 31, paso 5, orden 1**, igual en las muestras 14 y 15. El incumplimiento con
     subset 25 se publica siempre al lado.
  2. El intervalo del 1.0 es el de los 11 códigos (A a K).
  3. «Dentro del intervalo» es un límite superior: ser mejor que el mejor no incumple.
  4. En el 2.0, el orden 1 se compara con los locales afines.
     - No cuentan los repetidos: `Local.B` (= `Local.Affine.C`) ni la deformación de `Local.Affine.D`
       (= `Local.Quad.C` en %).
     - `Local.Affine.G` no amplía el máximo de Star 5, por atípico, pero cuenta en la mediana.
     - El orden 2, los globales y los `Misc` son información.
  5. El análisis se valida con el ruido y el sesgo del código A. El RMSE es informativo: en Sample15 da 0,0444 px
     frente a 0,045, 0,00002 px más de lo que admitía el plan.
- **Justificación:**
  - El ruido depende sobre todo del subset. El medido coincide con el teórico de un subset sin ponderar a ±4 % (0,0162
    frente a 0,0160 px con 25; 0,0124 frente a 0,0129 px con 31).
  - Ese valor teórico es una estimación, no una cota: un código que filtre puede quedar por debajo.
- **Alternativas descartadas:** mantener el subset 25 y dar C-7 por no cumplida; comparar con OpenCorr y DICe a igual
  subset (la comparación más justa, pero hay que compilarlos fuera del repositorio).
- **Resultado** (campaña con `f1593e4`): C-7 y C-8 cumplidas. La mediana se alcanza en 3 de las 8 métricas.
- **Corrección asociada:** la región de los cortes de T-22 empezaba en 55 px en lugar de 50 (`challenge_1.CORTES`).
- **Consecuencias:**
  - La configuración por defecto no cambia (subset 25, D-053).
  - Con orden 2, el MEI de deformación queda fuera del intervalo de los cuadráticos con subsets 21 y 29.
- **Verificación:** `src/tests/test_comparacion_codigos.py` y `test_region_de_los_cortes_es_la_del_articulo`; resultados
  en `validacion_etapa2.md` §9.

---

## D-060 · Trazabilidad de `initial` y del núcleo usado en un resultado 2D (T-25, C-9)

- **Fecha:** 2026-12-12 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** C-9 pide parámetros completos y procedencia. Al preparar la T-25 se vio que no bastaba con el fichero para
  rehacer un resultado bit a bit:
  - `parameters["initial"]` guardaba si había resultado inicial, pero no cuál. Sin él, `u` cambia hasta 1,2·10⁻⁶ px.
  - `provenance` no decía si había calculado el núcleo C++ o la referencia NumPy (iguales a 10⁻¹⁴, no bit a bit), ni las
    versiones de OpenCV y SciPy, que intervienen en las semillas automáticas.
- **Decisión** (del usuario, al aprobar el plan; amplía los ficheros previstos en la T-25):
  1. `Dic2DResult.sha256()`: huella de `x`, `y`, `p` y `status`, lo que `correlate` usa de un `initial`. No incluye
     `iterations`, que cambia de tipo al guardarse (`int16`).
  2. `parameters["initial_sha256"]`: esa huella, o `None` sin `initial`. `initial` sigue siendo booleano.
  3. `provenance` añade `core` (`"cpp <versión>"` o `"numpy"`), `opencv` y `scipy`.
  4. Son campos añadidos: el formato sigue en 0.2 y los ficheros anteriores se leen igual. Los arrays no cambian.
- **Límites:**
  - `provenance` describe el proceso que **guarda**. Si un resultado se calcula en un proceso y se guarda en otro, no
    describe el cálculo.
  - La huella identifica el resultado inicial, pero no lo guarda: para rehacer la serie tiene que estar en el fichero.
  - Con otras semillas, el resultado de un POI cambia por debajo de la tolerancia del IC-GN, no bit a bit: la
    propagación parte de otro vecino. La independencia del orden y del lote es la del IC-GN por lotes (T-09) y la del
    orden de las semillas dadas.
- **Hallazgo:** `cv2.estimateAffine2D` no usa el generador que fija `cv2.setRNGSeed`. Con OpenCV 5.1.0, 40 semillas y datos
  sin afín verdadera dan un solo resultado (RANSAC, LMEDS y USAC). Es determinista por sí mismo y `ransac_seed` no tiene
  efecto; se deja como está.
- **Alternativas descartadas:** solo el test, con las dos carencias como punto abierto; guardar el nombre del resultado
  inicial (`correlate` no sabe si está en un proyecto).
- **Verificación:** `test_reproducibility.py` (`test_dic2d_*`), `test_dic2d_api.py` (`test_huella_*`) y `test_io_dic2d.py`
  (`test_procedencia_*`, `test_lee_un_resultado_sin_los_campos_de_d060`).

---

## D-061 · Licencia MIT y repositorio público

- **Fecha:** 2026-12-12 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** el repositorio de GitHub era privado y se agotaron los minutos gratuitos de Actions. Los repositorios
  públicos usan los runners estándar sin consumir minutos. Antes de publicarlo se revisó todo el historial (76 commits,
  todas las ramas y etiquetas): sin credenciales, tokens, claves, entornos virtuales, binarios, datos ni rutas locales.
  El correo del autor figura en los commits y se acepta que sea público.
- **Decisión** (del usuario): licencia MIT (`LICENSE`, titular Pablo Venegas), declarada en `pyproject.toml`
  (`license = { file = "LICENSE" }`, antes «Propietaria») y en el README. El repositorio pasa a público.
  La CI declara `permissions: contents: read` en `.github/workflows/ci.yml`: el `GITHUB_TOKEN` es de solo lectura
  también en los push propios (con `pull_request` desde forks ya lo era). Ningún job necesita escribir.
- **Límites:** los datos del DIC Challenge siguen fuera de git y con sus condiciones; OpenCorr y DICe no se incluyen.
- **Verificación:** `python -m pip install -e ".[dev]"` y `pip show richelieu-dic` (campo `License`); CI en verde tras
  publicar el repositorio, con `GITHUB_TOKEN Permissions: Contents: read` en el paso «Set up job» de cada job.

---

## D-062 · Semilla por características en imágenes grandes (T-27; corrige D-046)

- **Fecha:** 2026-12-13 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** al preparar los tiempos se correlacionaron por primera vez imágenes de 4504 × 4504 px. Si la FFT no da
  semilla (comprobado con un giro de 15°), `estimate_affine_features` fallaba con `cv2.error`: `knnMatch` admite menos de
  2¹⁸ = 262 144 descriptores y la imagen deformada da 539 350. No es un `SeedError`, así que `correlate` se interrumpía.
- **Decisión** (del usuario: corregirlo dentro de la T-27):
  1. Los descriptores de la deformada se emparejan por bloques de 100 000, quedándose con los dos mejores de cada uno.
     Las parejas son exactamente las mismas que de una vez.
  2. `estimate_seed` prueba primero un recorte de la referencia de semilado 128 px (`SIFT_HALF_REF`). Si no basta, el
     recorte completo `R` (¼ del lado mayor), el de D-046. Con lado ≤ 512 px los dos coinciden y hay un solo intento.
  3. La referencia aporta como mucho sus 15 000 puntos más cercanos al POI (`SIFT_MAX_REF`), para acotar el coste.
- **Motivo del segundo intento:** la primera versión usaba solo 128 px. Con dos imágenes de la Sample13 (1392 × 1040 px)
  se perdía la semilla, y 711 y 7 POI válidos pasaban a 0.
- **Consecuencias:**
  - Con lado ≤ 512 px, los resultados son iguales bit a bit.
  - En las 238 imágenes del DIC Challenge, los mismos POI válidos que antes. 63 intentan la semilla por características;
    solo cambian 4 de la Sample13, en ≤ 2,2·10⁻⁵ px. C-7 y C-8 no cambian.
  - Con 4504 px y 15°, semilla a 0,004 px de la verdad en 9,0 s.
- **Límites:**
  - **Descartar una semilla imposible es caro** en 4504 px: 48 s (falla la FFT y fallan los dos recortes). `auto_seeds`
    prueba hasta 20 candidatos por componente, así que un par sin relación tardaría ≈ 16 min (extrapolado).
  - Detectar los puntos de una imagen de 4504 px necesita ≈ 5,2 GiB.
  - Donde no hay semilla posible, fallan dos intentos en vez de uno: en la Sample13, ≈ 18,5 s por imagen en lugar de 14.
- **Alternativas descartadas:** solo el recorte de 128 px (pierde semillas); solo el completo (42 s por semilla en 4504 px,
  sin mejor error); un emparejador aproximado (FLANN), que cambiaría los resultados.
- **Verificación:** `test_initial.py` (bloques, recortes, segundo intento y tope de puntos), `test_tiempos.py` (4504 px,
  `slow`) y E-7 y E-8 repetidas con `070dc25`.

## D-063 · Formato de píxel Mono16 e imágenes en TIFF

- **Fecha:** 2026-12-13 · **Etapa:** 0 (afecta a la 8 y al formato `.rdic.h5`) · **Estado:** vigente; P-12 y P-13
  resueltos por D-064
- **Contexto:** faltaba concretar el formato de píxel de las DMK 38UX541 (la Etapa 0 admitía Mono12Packed o Mono16) y el
  formato de fichero de las imágenes (R-D1 admitía TIFF o HDF5).
- **Decisión** (del usuario):
  1. Formato de píxel de adquisición: **Mono16**, es decir, los 12 bit útiles del IMX541 en palabras de 16 bit.
  2. Formato de imagen: **TIFF** de 16 bit, en escala de grises, una imagen por fichero y sin pérdidas.
  3. Las imágenes de un ensayo son esos TIFF. El `.rdic.h5` no las duplica: guarda la ruta de cada TIFF y su huella
     SHA-256 (`io.image_sha256`), que permite comprobar que la imagen no ha cambiado.
- **Alternativas descartadas:**
  - Mono12Packed: ahorra un 25 % de disco, pero hay que desempaquetarlo y pocos programas lo leen.
  - Imágenes solo dentro del `.rdic.h5`, como hace el formato 0.2.
  - Imágenes en TIFF y además copiadas en el `.rdic.h5`: el doble de disco, unos 80 GB por ensayo de 500 estados (R-D2).
- **Consecuencias:**
  - En memoria, las imágenes siguen siendo `uint16`. R-D1 se cumple: 16 bit sin pérdidas, nunca 8 bit.
  - Volumen sin comprimir: unos 40,6 MB por imagen y 81 MB por par (R-D2, sin cambios).
  - El `.rdic.h5` tiene que admitir imágenes externas referenciadas. Es un cambio de esquema que se definirá e
    implementará, con su propia entrada, cuando se aborde (como muy tarde en la etapa 8; ver P-5). Mientras tanto,
    `append_frames` (imágenes dentro del HDF5) sigue sirviendo para las sintéticas y los tests.
  - La trazabilidad (R-D4) pasa a depender de ficheros externos. Si un TIFF se mueve, la huella permite localizarlo y
    comprobarlo; si su contenido cambia, el resultado deja de ser trazable.
- **Aviso: alineación de los bits (P-12).** En Mono16, muchas cámaras de 12 bit entregan el valor desplazado a los 4 bits
  altos, con valores de 0 a 65 520 en saltos de 16. El código y el formato asumen hoy valores de 0 a 4095
  (`convenciones.md` §1, `formato_proyecto.md`, `Camera.max_dn`, `mig_12bit`).
  - La correlación no se ve afectada, porque la ZNSSD es invariante a la escala.
  - Sí cambian las magnitudes en DN: el MIG y el umbral de R-S5, la saturación (R-S4), el contraste (R-S3) y el ruido.
  - Hasta comprobarlo con una captura real no se fija si el lector desplaza 4 bits ni cómo se anota en los metadatos de
    la cámara.
- **Compresión (P-13).** El usuario cree que el software de la cámara guarda los TIFF con LZW, que es sin pérdidas. Hay
  que comprobarlo con un TIFF real. Cualquier compresión con pérdidas está prohibida (R-D1). `save_tiff` usa zlib para
  los TIFF que escribe el propio paquete; la compresión de los de adquisición se fijará al resolver P-13.
- **Verificación**, con un TIFF de la cámara:
  - `tifffile` debe dar `dtype` `uint16`, una muestra por píxel, `BitsPerSample = 16` y una compresión sin pérdidas
    (etiqueta 259).
  - Histograma: si todos los valores son múltiplos de 16 y el máximo es ≤ 65 520, los 12 bit están en los bits altos; si
    el máximo es ≤ 4095, están en los bajos.
  - Una zona saturada confirma el valor máximo.

## D-064 · Lectura de los TIFF Mono16 de la cámara: bits altos, LZW y big-endian (resuelve P-12 y P-13)

- **Fecha:** 2026-12-13 · **Etapa:** 2 (requisito previo de la T-26; afecta a la 8) · **Estado:** vigente;
  implementada en la T-30; corregida en ella: el nivel de saturación es 4094 (P-14)
- **Contexto:** el usuario aportó un TIFF Mono16 de una DMK 38UX541 (`example_mo16.tiff`, SHA-256 del fichero
  `c3aa3a80…bfd154d`; copia en `datasets/camara/`, fuera de git). Se analizó con tifffile 2026.9.20 (etiquetas) y
  Pillow 12.3.0 (píxeles), porque tifffile no descomprime LZW sin el paquete `imagecodecs`.
- **Hechos medidos:**

| Comprobación | Resultado |
| --- | --- |
| Imagen | 4504 × 4504 px, una página, una muestra por píxel, `BitsPerSample = 16`, escala de grises (`Photometric = 1`), una sola tira |
| Compresión (P-13) | LZW (etiqueta 259 = 5), sin pérdidas y sin predictor; 37,96 MB frente a 40,57 MB sin comprimir (−6 %) |
| Alineación (P-12) | Bits altos: los 20 286 016 píxeles son múltiplos de 16 (los 4 bits bajos, siempre 0) |
| Valores | 6656–65 504, es decir, 416–4094 en 12 bit; 3593 niveles distintos; media 2219,04 en 12 bit |
| Orden de bytes | Big-endian (cabecera `MM`) |

- **Decisión** (propuesta aceptada por el usuario):
  1. Los TIFF de la cámara se conservan tal cual, como dato bruto, y nunca se reescriben.
  2. Al leerlos:
     - se pasa a orden de bytes little-endian (`<u2`);
     - se comprueba que los 4 bits bajos valen 0 en todos los píxeles (si no, error: el fichero no es Mono16 de esta
       cámara);
     - se desplazan 4 bits a la derecha, con lo que los valores quedan en 0–4095. El desplazamiento es exacto y no pierde
       información.
  3. Metadatos de la cámara: `pixel_format = "Mono16"`, `bit_shift = 4` y `bit_depth = 12`.
  4. Huellas:
     - `image_sha256` se calcula sobre la imagen normalizada (0–4095, `<u2`) y deja de depender del orden de bytes;
     - además se guarda la huella del fichero (SHA-256 de sus bytes), que permite comprobar que el TIFF no ha cambiado.
  5. `imagecodecs` pasa a ser una dependencia del paquete, para leer LZW con tifffile.
- **Alternativas descartadas:**
  - Trabajar en 0–65 520: obligaría a cambiar `Camera.max_dn`, `mig_12bit`, el umbral de R-S5 y las convenciones.
  - Reescribir los TIFF ya desplazados: se perdería el dato bruto.
  - Leer con Pillow: añade otra dependencia y da peor control de las etiquetas.
- **Consecuencias:**
  - El resto del código sigue trabajando en 0–4095 y no cambia.
  - LZW apenas comprime estas imágenes (−6 %), así que R-D2 no cambia.
  - La huella de un array little-endian no cambia: las huellas ya registradas siguen valiendo.
- **Nivel de saturación (P-14; corregido el 2026-12-13, en la T-30):** **4094**, no 4095. La primera versión de esta
  entrada decía que la imagen no tiene ninguna zona saturada, y no es así: los 215 píxeles a 4094 están en 90 grupos de
  hasta 17 píxeles contiguos, en brillos, y no hay ningún valor entre 4086 y 4093 ni a 4095. Eso es un recorte.
  - Un control de saturación (R-S4) debe buscar valores ≥ 4094. El paquete todavía no tiene ninguno.
  - Confirmado en la T-26 con las dos cámaras (D-065).
- **Detalles fijados en la T-30:**
  - `io.load_camera_tiff` da también `ValueError` si algún valor no cabe en 12 bit tras desplazar, lo que solo puede
    pasar con `bit_shift` < 4.
  - `imagecodecs >= 2025.3.30`, la última versión con Python 3.10.
- **Verificación:** T-30 de `plan_etapa2.md` (`test_io_camera.py`).

## D-065 · Ruido medido de las DMK 38UX541 (T-26, E-15; resuelve P-9)

- **Fecha:** 2026-12-23 · **Etapa:** 2 · **Estado:** vigente
- **Contexto:** el generador usa un ruido de cámara orientativo (D-014, A-4). El usuario ha hecho las series A y B con las
  dos cámaras del par estéreo (127 imágenes por cámara, 22-12-2026).
- **Valores medidos** (ganancia 0 dB, gamma 1, negro 240; ± es 2u; detalle en `validacion_etapa2.md` §13):

| Magnitud | Cámara 1 | Cámara 2 | `Camera()` por defecto |
| --- | --- | --- | --- |
| Ganancia `K` (DN/e⁻) | 0,4178 ± 0,0014 | 0,4134 ± 0,0012 | 0,4095 |
| Ruido de lectura (e⁻) | 2,13 ± 0,12 | 2,11 ± 0,01 | 2,5 |
| Nivel de negro (DN) | 239,7 | 239,8 | 0 |
| Saturación (DN) | 4094 | 4094 | 4095 |
| Señal hasta la saturación, `(4094 − negro)/K` (e⁻) | 9224 | 9323 | 10 000 |
| Codo de la no linealidad, 1 % (DN) | 2738 | 2726 | no lo modela |

- **Decisión:**
  1. **P-9 queda resuelto** con esos valores. No es una caracterización EMVA 1288 completa.
  2. **`Camera()` no cambia.** Sus valores por defecto se parecen a los medidos y E-1 da casi lo mismo con unos y con
     otros (0,0052 y 0,0051 px frente a 0,0051 px). Cambiarlos invalidaría la línea base de R-T3 y las cifras sintéticas.
     Para simular estas cámaras: `Camera(full_well=4095/K, read_noise=…, black_level=240)`.
  3. **P-14 confirmado:** 2,7 millones de píxeles saturados por cámara a 250 ms, todos a 4094.
  4. **La no linealidad no se modela ni se corrige.** Por encima de ≈ 2700 DN la señal se queda corta: 1,6–1,7 % a
     2875 DN, 5 % a 3375 y 9,6 % cerca de la saturación. Las dos cámaras se comportan igual.
  5. La hoja de speckle impresa sustituye a la probeta pintada de D-037 (desviación aceptada por el usuario).
- **Aviso (no linealidad):** con la exposición normal, el blanco pasa del codo en las zonas 2 y 3 (p99 de 3000 a 3190 DN
  en B1), no en la 1 (≈ 2450). La ZNSSD solo compensa cambios lineales de intensidad, así que un cambio de luz entre estados podría añadir error.
  - El único par por zona medido (B1 frente a B2, luz ÷ 4) no es concluyente: la σ_u sale entre un 2 % menor y un 35 %
    mayor de lo que daría solo el ruido, y entre las dos imágenes pasaron unos dos minutos. El mayor aumento está en una
    zona cuyo blanco no llega al codo, así que ahí la causa es otra.
  - Punto abierto para la etapa 8: si conviene limitar el blanco a ≈ 2700 DN. Con el negro de la hoja a ≈ 530 DN, el
    contraste sería del 53 %, dentro de R-S3.
- **Alternativas descartadas:** poner los valores medidos por defecto (punto 2); corregir la respuesta con una tabla
  (haría falta calibrarla, y con luz estable no hay un beneficio medido).
- **Verificación:** `validacion/camara_real.py` y `src/tests/test_camara_real.py`. La varianza temporal de la serie A4,
  que no interviene en el ajuste, coincide con la predicha al 0,2 %.

## D-066 · Umbral definitivo de R-S5: MIG/σ_ruido ≥ 3,9 (T-26, E-16; cierra lo provisional de D-052)

- **Fecha:** 2026-12-23 · **Etapa:** 2 · **Estado:** vigente
- **Regla, fijada antes de la campaña:** el umbral es el mayor entre 3,9 (D-052) y `k_P95/0,02`, redondeado hacia arriba a
  una décima. `k_P95` se calcula con los pares reales de las series B2 a B4, donde domina el ruido de la cámara.
- **Resultado:** 90 pares reales dan `k` de 0,072 de mediana y 0,068–0,076 de banda P5–P95 (sintéticas: 0,070 y
  0,063–0,077). `k_P95/0,02` = 3,8, así que **el umbral queda en `MIG/σ_ruido ≥ 3,9`** y deja de ser provisional.
- **Comprobación directa:** los 157 pares por encima del umbral tienen σ_u ≤ 0,0171 px (límite, 0,02). Los 35 que quedan
  por debajo tienen σ_u de 0,018 px o más.
- **Límites:**
  - Vale para subset 25, orden 1 y cúbica, y junto con R-S1 a R-S3, como en D-052.
  - Predice solo el ruido de la cámara. Con mucha luz queda un resto de ≈ 0,003 px (cámara 1) y 0,001 px (cámara 2) que no
    viene de ella, compatible con vibraciones o aire caliente. Por eso en B1 y B5 `k` llega a 0,11.
  - Las imágenes son estáticas: no ven el ruido fijo del sensor ni el sesgo con desplazamientos.
- **Consecuencias:** C-6 queda cumplida sin la reserva de A-3.
- **Verificación:** `validacion_etapa2.md` §14; `src/tests/test_camara_real.py`.

## D-067 · Reparto de la etapa 3 entre richelieu_calibration y richelieu_dic (T-01; amplía D-017)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente (DE-1 de `plan_etapa3.md`)
- **Decisión:**
  - **En richelieu_calibration:** detector de círculos, ajuste de haces, corrección de la excentricidad, covarianza, selección
    del modelo de distorsión, exportación e informe de calibración.
  - **En richelieu_dic:** lectura y validación del `.npz`, sintéticas estéreo con verdad, aceptación de cada versión
    entregada, escala (D-068) y corrección de extrínsecos con speckle (D-070).
  - Aquel repositorio no se edita desde aquí (D-017). Lo que se le pide está en `docs/requisitos_calibracion.md`. Un fallo de
    aceptación se devuelve con el conjunto de datos que lo reproduce.
  - Su trabajo empieza ya, sin esperar a su dataset f12b (decidido por el usuario).
- **Justificación:** una sola implementación de la calibración, y quien la acepta no es quien la escribe.
- **Alternativa descartada:** calibrar dentro de richelieu_dic. Duplicaría el ajuste de haces, que ya existe y está probado.
- **Consecuencias:** el camino crítico de la etapa está en otro repositorio (aviso A-8).

## D-068 · La escala la fija la máquina, con un factor sobre `T` y su incertidumbre (T-01; modifica D-012 y acota P-11)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente; depende de la T-02 (incertidumbre de la máquina, sin conocer)
- **Contexto:** R-C2 pide ≤ 0,01 % (25 µm en 250 mm). La placa impresa solo está verificada con calibre (40–80 ppm) y no hay
  barra certificada. El usuario dispone de un centro de mecanizado con certificado y de LVDT calibrados.
- **Decisión:**
  - La escala la fija un subconjunto de los desplazamientos de la máquina. La verifican otros, de otros ejes y profundidades,
    que no comparten posiciones con los primeros. El reparto se escribe antes de medir.
  - Se aplica en richelieu_dic como un factor `λ` sobre la traslación, con incertidumbre típica relativa `u_λ`:

    ```
    T' = λ·T
    Cov'(T, T) = λ²·Cov(T, T) + u_λ²·T'·T'ᵀ        Cov'(T, resto) = λ·Cov(T, resto)
    ```

    `R` y los intrínsecos no cambian. `u_λ` sustituye a `scale_u_rel` del `.npz` (D-071); no se suman.
  - Se guardan `λ`, `u_λ` y su origen. La calibración original se conserva sin modificar.
  - El LVDT comprueba los desplazamientos cortos. La cruz PONTOS mide solo el acuerdo: su certificado le da 0,01 mm, sin
    factor k, y su última calibración es de junio de 2006 (aviso A-6).
- **Modifica D-012:** en esta etapa los desplazamientos de la máquina sustituyen a la barra de ≈ 250 mm.
- **Choque con los requisitos:** R-C2 solo se puede demostrar si la máquina da U ≤ 8 µm (k = 2) en 250 mm. Si no llega, se
  miden los ejes con una referencia trazable o se lleva la placa a un laboratorio (A-2). **R-C2 no se relaja.**
- **Consecuencias:** el error común de la máquina afecta igual a la escala y a su verificación, así que entra entero en U.
  P-11 queda decidido en el método y se cierra con la T-18.
- **Verificación:** documental. La fórmula se prueba en la T-05 y la escala, en la T-18 (E-22).

## D-069 · Placa impresa, papel de los círculos de Ø 6 mm y marco del patrón (T-01; modifica D-012 y resuelve P-2)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Placa:** se usa la impresa sobre CFRP, con su geometría estimada en el ajuste. No cumple la especificación de compra de
  D-012 (sin certificar); lo compensan esa estimación y la escala de la máquina (D-068). La placa certificada (P-8) queda
  como salida si la máquina no alcanza.
- **Círculos de Ø 6 mm:** solo orientan; **no entran en el ajuste**. A 30° y 1 m, la excentricidad es de ≈ 0,050 px, frente a
  ≈ 0,012 px con Ø 3 mm (A-4). Corrige la Etapa 0, que los usaba también como puntos de calibración. Quedan 354 puntos.
- **Marco del patrón (P-2):**
  - Origen en el centro del primer círculo, arriba a la izquierda con la placa vista de frente y las marcas en su posición.
  - X hacia la derecha, en el sentido de O a la marca X. Y hacia abajo, **contrario** al sentido de O a la marca Y. Z hacia
    dentro de la placa, alejándose de quien la mira.
  - Es dextrógiro. Con la placa de frente, sus ejes son paralelos a los de la cámara y la pose es `X1 = Rb·Xb + t`, con
    `det Rb = +1`. ~~Una vista que solo encaja con determinante −1 es una placa mal numerada: error, nunca una pose.~~
    Corregido por D-075: un reflejo también da +1, y lo que lo delata es que la placa se ve por detrás.
  - Índice = fila · 21 + columna, desde 0. Coordenadas nominales `(12·columna, 12·fila, 0)` mm.
  - Las coordenadas del plano, con origen en la esquina de la placa, pasan a este marco restando (30, 29) mm.

  | Círculo | Columna, fila (desde 0) | Índice | Coordenadas (mm) |
  | --- | --- | --- | --- |
  | Primero | (0, 0) | 0 | (0, 0, 0) |
  | Marca Y | (10, 6) | 136 | (120, 72, 0) |
  | Marca O | (10, 8) | 178 | (120, 96, 0) |
  | Marca X | (13, 8) | 181 | (156, 96, 0) |
  | Último | (20, 16) | 356 | (240, 192, 0) |

- **Justificación:** es el criterio del marco del tablero de richelieu_calibration, así que el ajuste y las poses no cambian
  de convención, y no hay reflexión.
- **Alternativa descartada:** Y hacia la marca Y. Con Z hacia la cámara también es dextrógiro, pero obligaría a mantener dos
  convenciones, una por patrón.
- **Verificación:** las 357 coordenadas y las tres marcas, comparadas con el SVG de producción en
  `src/tests/test_pattern.py` (T-06; el SVG está en `docs/patron/`).

## D-070 · Corrección de extrínsecos con speckle: con información previa y desactivada por defecto (T-01)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Decisión:**
  - Se ajustan 5 grados de libertad (3 de giro y 2 de dirección de la base). `‖T‖` queda fija: el speckle no informa de la
    escala absoluta.
  - La información previa es la covarianza de la calibración más la deriva admitida.
  - Desactivada por defecto. Si se aplica, quedan en el resultado la corrección, su covarianza y el residuo epipolar antes y
    después.
  - Si los datos no bastan, devuelve los extrínsecos originales y lo dice.
- **Justificación:** sin información previa puede estropear la escala. Con 2025 puntos a 0,02 px, añade ≈ 14 ppm a campo
  lleno, pero ≈ 105 ppm en una probeta de 40 × 240 mm, más que R-C2 (A-5; cálculo formal, sin imágenes).
- **Consecuencias:** sin covarianza en el `.npz` no hay información previa, y la corrección no se ofrece.
- **Verificación:** en sintéticas, T-15 (D-080). Pendiente la parte real (T-19; C-8).

## D-071 · Contrato del `.npz` de calibración: formato 2 con covarianza (T-01; confirma y modifica D-020)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente; lector implementado aquí (T-05, D-076); **allí, sin implementar** (T-12)
- **Decisión:**
  - richelieu_dic lee el `.npz`, no el `.rcproj` (D-020), y admite `format_version` 1 y 2. Otra versión, o ninguna, se
    rechaza.
  - **Formato 2:** las claves del 1 siguen igual y se añaden las de `api.md` §5.2. Si falta una obligatoria, error.
  - **Formato 1** (richelieu_calibration 2.4.x): se lee con aviso. Sin covarianza, no se propaga incertidumbre. Las `std_*`
    no se usan para suplirla, porque no tienen las correlaciones.
  - La covarianza es de 24 × 24, con el orden de parámetros del ajuste actual (D7 de la calibración), a 1σ, multiplicada por
    `sigma0²` y con `T` ya escalada.
  - **La covarianza no incluye la incertidumbre de la escala**, que va aparte en `scale_u_rel`. Si la incluyera, al aplicar
    `λ` (D-068) se contaría dos veces.
  - Un coeficiente que el modelo no usa se exporta con valor 0, con `camera_params_free` en `False` y con su fila y su
    columna de la covarianza a cero.
  - Se añaden a lo previsto en DE-7 el tipo de patrón, los puntos usados, el modelo de distorsión y si se corrigió la
    excentricidad. Sin ellos no se puede comprobar aquí D-069.
  - El modelo de cámara y el de óptica se guardan **sin números de serie** (el repositorio es público, D-061).
- **Escalar `T` en la covarianza basta.** El ajuste fija la escala al llevar el patrón estimado al tamaño del nominal con una
  semejanza de factor `s`, que también depende de los datos. Comprobado con el ajuste actual (commit `4dbd5be`; tablero
  sintético de 9 × 7, 16 vistas, base de 440 mm, detección de 0,02 px): σ de la base de 7,95 µm con el bloque multiplicado
  por `s²` (y los cruzados por `s`), 7,82 µm si se propaga también `s`, y 8,15 µm de dispersión en 185 repeticiones (±5 %).
  El código no se ha conservado; con la placa de círculos lo comprueba la T-13.
- **Justificación de subir la versión:** con el 2, la ausencia de una clave es un error de quien escribe; con el 1, es un
  fichero antiguo. Sin el cambio no se distinguirían.
- **Consecuencias:** D-020 pasa a vigente, salvo «rechaza una versión distinta de 1». Queda resuelta la parte de P-5 sobre la
  covarianza. El lector de richelieu_estimation no mira la versión, así que las claves nuevas no lo afectan (leído en su
  código, no ejecutado).
- **Verificación:** documental. El orden de los 24 parámetros, comparado con el código de la calibración.

## D-072 · Montaje de la calibración (T-01; aplica D-007, D-008 y D-065)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Decisión:** base de ≈ 440 mm (25°), 1 m, ópticas de 35 mm, f/8, Mono16, ganancia de 0 dB, gamma 1 y el **blanco de la
  placa a ≤ 2700 DN** (en la escala de 0–4095). El mismo montaje para calibrar, para la escala y para el speckle.
- **Justificación:** por encima de ≈ 2700 DN las cámaras no son lineales (D-065), y eso desplaza los bordes de los círculos.
  Con f/8 se tiene la mayor profundidad de campo que admite D-008.
- **Aviso:** a f/8, la placa inclinada ±30° (R-C5) sale de la zona nítida (A-3). El efecto se mide en la T-08; si hay que
  bajar la inclinación, será con otra entrada.
- **Consecuencias:** las series de speckle del 22-12-2026, con base de 36,5 cm, valen para la viabilidad (T-14), no para
  cerrar C-8.

## D-073 · Lenguaje, dependencias y versiones de la etapa 3 (T-01)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Decisión:**
  - Solo NumPy y SciPy, sin dependencias nuevas. OpenCV, que ya es dependencia (D-033), sirve de contraste en los tests.
  - La triangulación en C++ es de la etapa 4; la de NumPy (T-04) será su referencia (D-002).
  - Al cerrar la etapa, versión 0.4.0 y formato `.rdic.h5` 0.3. El 0.3 guarda la calibración en `/calibration`; los ficheros
    0.1 y 0.2 se siguen abriendo.
- **Consecuencias:** hasta el cierre la versión sigue siendo 0.3.0 (como en D-036).

## D-074 · Residuo epipolar, puntos no calculables y pesos de la triangulación (etapa 3, T-04)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Decisión:**
  - **Residuo epipolar:** el de Sampson, con signo y en px sin distorsión: `x2ᵀ·E·x1` dividido por la norma de su gradiente
    respecto a las cuatro coordenadas de imagen. Con ruido σ independiente en cada coordenada, su desviación típica es σ, y
    su valor absoluto es, a primer orden, la norma del residuo de la triangulación.
  - **Punto no calculable:** `NaN`, solo en ese punto. Son los puntos detrás de una cámara, los de rayos paralelos y los de
    distorsión sin convergencia o más allá del pliegue (donde `r·L(r)` deja de crecer). Una forma o un parámetro incorrectos
    dan `ValueError`.
  - **Pesos:** el refinado de la triangulación pesa igual las cuatro coordenadas.
  - **Par estéreo:** un vector de 24 parámetros en el orden de D-071, el mismo de la covarianza.
- **Justificación:**
  - Los límites en px de C-8 se leen directamente. La distancia a la recta epipolar de una sola cámara da ≈ √2·σ y depende de
    la cámara que se elija.
  - El `NaN` es el criterio del núcleo 2D (D-038). OpenCV devuelve en esos casos un número que parece válido.
- **Aviso para la T-15:** el residuo epipolar casi no ve el giro alrededor del eje vertical. Con el montaje de referencia, un
  giro de 0,1 mrad deja un residuo medio de 0,88 px alrededor de X, −0,20 px alrededor de Z y **0,003 px alrededor de Y**
  (máximo, 0,06 px). Cumplir la parte de C-8 de residuo medio ≤ 0,01 px no demuestra que ese giro esté corregido; lo cubre
  su otro límite, ≤ 20 ppm de escala.
- **Pendiente (etapa 4):** pesos distintos si el ruido de las dos cámaras difiere o si las coordenadas están correlacionadas.
- **Verificación:** `src/tests/test_stereo_geometry.py`. Desviación del residuo con ruido / σ dentro de 1 ± 0,05. Las cifras del
  giro son de un prototipo con 147 puntos en 300 × 300 × 60 mm, no conservado; la T-15 las repite.

## D-075 · Una numeración reflejada se detecta por la cara visible, no por el determinante (etapa 3, T-06; corrige D-069)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Contexto:** D-069 decía que una vista mal numerada solo encaja con determinante −1. Es falso con un patrón plano: la
  numeración reflejada encaja con una rotación válida, la de la placa vista por detrás. Con una vista sintética a 25°:

  | Numeración | det R | RMS | Z de la placa frente al rayo |
  | --- | --- | --- | --- |
  | Correcta | +1 | ≈ 0 | se aleja de la cámara |
  | Filas o columnas al revés | +1 | ≈ 0 | **viene hacia la cámara** |
  | Girada 180° | +1 | ≈ 0 | se aleja de la cámara |

- **Decisión:**
  - Una vista es válida si se ve la cara de la placa: Z se aleja de la cámara. Lo comprueba `check_visible_side` con el signo
    del determinante de la afinidad que lleva los puntos de la placa a la imagen, sin calibración y con vistas parciales. Si
    no se cumple, `ValueError`.
  - El giro de 180° no lo detecta ninguna comprobación geométrica: lo resuelven las tres marcas de Ø 6 mm, y por eso una
    vista sin las marcas necesarias se rechaza (`requisitos_calibracion.md` §4).
  - El marco, los ejes y los índices de D-069 no cambian.
- **Consecuencias:** el RMS de la calibración no sirve para descubrir una numeración reflejada o girada.
- **Verificación:** `src/tests/test_pattern.py`: 1000 poses de hasta 80°, a 400 mm y con la placa cortada; ningún fallo con la
  numeración correcta ni con las reflejadas.

## D-076 · Calibración en el `.rdic.h5` 0.3 y covarianza con la escala (etapa 3, T-05; concreta D-068, D-071 y D-073)

- **Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** vigente
- **Decisión:**
  - **`/calibration/stereo` guarda los bytes del `.npz` tal cual**, en un dataset, con su huella SHA-256, `format_version`,
    `richelieu_version` e `image_set_sha256` como atributos. Al leer se comprueba la huella y se vuelve a validar el
    contrato.
  - **La escala va aparte**, en atributos (`scale_factor`, `scale_u_rel` y `scale_source`), junto a la procedencia. El `.npz`
    guardado no cambia, y `with_scale` se aplica siempre sobre la calibración original: no se acumula.
  - **`cov` incluye la incertidumbre de la escala:** la de `λ` si se ha aplicado; si no, `scale_u_rel` del fichero. Nunca las
    dos. Si es `NaN`, no se incluye y se avisa. `original_cov` da la del fichero.
  - **Una calibración por proyecto;** para sustituirla, `overwrite=True`. Se escribe en un grupo temporal, como el patrón
    (D-049).
  - **No se guarda la ruta ni el nombre del `.npz`:** pueden llevar datos personales o de un cliente. Lo identifica la
    huella.
  - El formato pasa a 0.3 ya, y no al cerrar la etapa. Los ficheros 0.1 y 0.2 se abren, admiten una calibración y conservan
    su versión. La del paquete sigue en 0.3.0 hasta el cierre (D-073).
- **Límites de la validación:** `R` ortogonal a 1e-9; `camera_params` igual a las matrices a 1e-9; asimetría y autovalor
  negativo de la covarianza ≤ 1e-8, medidos sobre la matriz de correlación, porque las varianzas van de 1e-11 a 4e-2.
- **Alternativa descartada:** un dataset por clave. Se vería en un visor de HDF5, pero la huella no se podría comprobar y
  habría que convertir los textos.
- **Consecuencias:** un visor de HDF5 no muestra las matrices; se leen con `Project.calibration()` o extrayendo el `.npz`.
- **Verificación:** `src/tests/test_calibration_io.py` (164 tests). La covarianza con `λ`, frente a una simulación de 200 000
  muestras: σ a ± 2 % y correlaciones a ± 0,02. El formato 2 solo está probado con ficheros sintéticos: richelieu_calibration
  no lo exporta todavía (T-12).

## D-077 · Generador de la placa: integración por el contorno de cada círculo (etapa 3, T-07)

- **Fecha:** 2026-12-24 · **Etapa:** 3 · **Estado:** vigente
- **Contexto:** la T-07 pedía llevar cada subpíxel al plano de la placa y trabajar por teselas. El límite, 0,002 px de error
  en el centro, no cambia.
- **Decisión:**
  - **Se proyecta el contorno de cada círculo** con el modelo completo, distorsión incluida. El desenfoque y la integración
    en el píxel se resuelven con el teorema de Green, sin malla ni teselas. La malla queda como comprobación independiente
    (E-17), porque recorre el camino inverso: de la imagen a la placa.
  - **El desenfoque varía también dentro de cada círculo,** a primer orden. El plan aprobado lo daba por constante, con un
    efecto de hasta 0,001 px. Con las dos cámaras orientadas hacia la placa y a 900–1100 mm, mueve un círculo hasta
    0,0076 px: más que el límite del generador, así que se incluye.
  - **La verdad da dos centros:** la proyección del centro (`centers`) y el centroide de la imagen (`centroids`). Difieren
    hasta 0,071 px. El detector se compara con el segundo; el ajuste corrige la diferencia.
  - **Una semilla por vista y cámara,** para que una imagen no cambie al alargar la serie.
  - **El producto final se hace con `einsum`, no con `@`:** BLAS cambiaba el último bit de la imagen con el número de hilos.
- **Simplificaciones:** desenfoque gaussiano; luz uniforme y fondo blanco sin fin (sin bordes, flecha ni texto); cámara
  lineal, como en D-065. Las imágenes miden el sesgo del centro, no si el detector confunde otros objetos con círculos: eso
  lo cubren las reales de la T-03.
- **Alternativa descartada:** la malla de subpíxeles. Con 9 × 9 da 7e-5 px y con 3 × 3, 7e-4 px; cuesta más tiempo y memoria.
- **Verificación:** `src/tests/test_plate.py` (31 tests) y campaña E-17 (`validacion/error_generador_placa.py`; cifras en
  `plan_etapa3.md` §10). La variación del desenfoque está comprobada con la óptica de D-072; con diafragmas mucho más
  abiertos, el primer orden puede no bastar.

## D-078 · Aceptación de la calibración: «escala conocida», y se mantienen las vistas a ±30° (etapa 3, T-08)

- **Fecha:** 2026-12-25 · **Etapa:** 3 · **Estado:** vigente
- **Contexto:** C-4 pide ≤ 30 ppm en 250 mm «con la escala conocida», sin decir cómo se conoce. Y quedaba por medir si el
  desenfoque obliga a inclinar menos la placa (A-3) y cuánto pesa la excentricidad sin corregir (A-4).
- **Decisión:**
  - **Escala conocida:** el factor que lleva la placa estimada (`board_points`, círculos usados) a la verdadera, por mínimos
    cuadrados con una semejanza, se aplica a `T`. Es la regla con la que richelieu_calibration da hoy a la placa el tamaño
    nominal, así que solo se descuenta el tamaño.
  - **Longitudes:** 138 segmentos de 250 mm repartidos por el volumen de R-C4 que ven las dos cámaras, en cuatro direcciones, a
    tres profundidades y también de la cara cercana a la lejana. Cuenta el peor.
  - **Covarianza:** la suma de los errores normalizados de ≥ 50 realizaciones, en el intervalo χ² del 95 %. Uno suelto fuera
    del suyo no es un fallo: le pasa al 5 % de las calibraciones correctas. Sin covarianza (formato 1) no se cumple C-4.
  - **Las vistas siguen llegando a ±30° (R-C5).** Inclinar menos no mejora nada:

    | Inclinación máxima (°) | Desenfoque máx. (diámetro, px) | u(focal) (px) | u(longitud), peor caso (ppm) | Longitud sin corregir la excentricidad (ppm) |
    | --- | --- | --- | --- | --- |
    | 10 | 5,2 | 0,217 | 6,2 | 1,7 |
    | 15 | 6,0 | 0,143 | 6,2 | 1,7 |
    | 20 | 6,9 | 0,120 | 6,2 | 1,7 |
    | 30 | 8,5 | 0,102 | 6,3 | 1,7 |

  - **La excentricidad se sigue corrigiendo en el ajuste.** En la longitud pesa poco, pero desplaza algún parámetro 0,8 veces
    su incertidumbre típica, y ese sesgo no baja al promediar.
- **Cómo se ha calculado:** ajuste linealizado en la verdad con 25 vistas, placa libre y σ = 0,02 px en el círculo más nítido.
  En los demás, σ crece como el límite de información de su imagen con el ruido de las DMK (de 0,0021 a 0,0039 px).
- **Límites:**
  - Supone un detector sin sesgo por el desenfoque: lo dirán la E-18 y las imágenes reales.
  - **Medio píxel en el punto principal apenas se nota en las longitudes** (dentro de los 30 ppm): solo lo detecta el error
    normalizado.
  - **Una numeración reflejada sobre una placa perfectamente nominal no se puede detectar en el `.npz`:** las cámaras y la
    placa son las mismas. Se detecta con la placa «real» y, en las imágenes, con las marcas (D-075, E-18).
  - La placa «real» (flecha de 0,3 mm, +300 y −200 ppm, 0,02 mm por círculo) es un supuesto, no una medida.
- **Verificación:** `src/tests/test_aceptacion_calibracion.py` (30 tests) y `validacion/aceptacion_calibracion.py`.

## D-079 · `correlate` empareja izquierda y derecha a 25°; orden 1 para la corrección de extrínsecos (etapa 3, T-14)

- **Fecha:** 2026-12-25 · **Etapa:** 3 · **Estado:** vigente
- **Contexto:** C-8 necesita puntos emparejados entre las dos cámaras. `dic2d.correlate` se escribió para imágenes de una
  misma cámara, y a 25° cada una ve la superficie deformada de otra forma. Si no servía, el emparejamiento pasaba a la etapa 4.
- **Decisión:**
  - **`correlate` se usa sin cambios** para las correspondencias de la T-15, con semillas automáticas.
  - **Orden 1 para la T-15.** Da la mitad de ruido que el 2 en el residuo epipolar y un sesgo igual de pequeño. Donde se
    equivoca es a lo largo de la línea epipolar, que es la profundidad y no entra en ese residuo.
  - **Orden 2 para medir la forma** de superficies curvas, donde ese error sí cuenta.
- **Medido** (sintéticas a 25° y 1 m, ruido de las DMK, subset 25; diez superficies en el centro y en la esquina del sensor):

  | | Orden 1 | Orden 2 |
  | --- | --- | --- |
  | POI válidos | 100 % | 100 % |
  | Sesgo del residuo epipolar, peor caso | 0,0007 px | 0,0006 px (0,0021 px con 2u) |
  | σ del residuo epipolar | 0,004–0,008 px | 0,007–0,016 px |
  | Sesgo a lo largo de la línea epipolar, superficies planas | ≤ 0,004 px | ≤ 0,0007 px |
  | Ídem, radio de 100 a 150 mm | hasta 0,016 px | ≤ 0,0007 px |

- **Imágenes reales** (tres pares de B1, ≈ 21°, hoja casi plana): 6853 de 6853 POI válidos en cada uno, ≈ 13 s por par. Las
  cámaras no están calibradas: se ajusta su posición relativa con intrínsecos nominales y queda un residuo suave de 0,012 px
  RMS (máximo, 0,08 px), que se repite en los tres pares, y 0,005 px de ruido con orden 1. El residuo suave se atribuye a la
  óptica sin calibrar; no está demostrado.
- **Generador:** la superficie es una `Deformation` (`SurfaceView`), así que se reutiliza `render_image` y la correspondencia
  exacta sale de la geometría, sin interpolar. Alternativa descartada: deformar la imagen izquierda para obtener la derecha,
  que no permite dar el mismo trato a las dos cámaras.
- **Límites:**
  - Con la superficie inclinada 52° respecto al plano perpendicular a la bisectriz empareja; a 60° no encuentra la semilla.
  - Las sintéticas no incluyen desenfoque por profundidad, brillos ni diferencias de luz entre cámaras.
  - Las ventanas sintéticas son de 500 × 500 px, con poca disparidad. La búsqueda a imagen completa (104 a 167 px) solo está
    probada con B1.
  - B1 es a ≈ 21° y no cierra C-8 (A-9).
- **Verificación:** `src/tests/test_surface.py` (21 tests), `src/tests/test_correspondencias_estereo.py` (28) y campaña
  `validacion/correspondencias_estereo.py`.

## D-080 · Corrección de extrínsecos: giro de cada cámara, siempre que los datos basten (etapa 3, T-15; completa D-070)

- **Fecha:** 2026-12-25 · **Etapa:** 3 · **Estado:** vigente
- **Contexto:** D-070 fija los 5 grados de libertad, la información previa y que esté desactivada por defecto. Faltaba decir
  qué movimiento se admite, qué se hace cuando la corrección no es significativa y cómo se juzgan los 20 ppm de C-8.
- **Decisión:**
  - **Movimiento:** cada cámara gira alrededor de su centro, con la misma σ en los tres ejes (`drift`, 0,5 mrad por defecto).
    El giro conjunto alrededor de la base no se ve, y quedan los 5 grados de libertad de D-070 con `‖T‖` fija.
  - **El error de la calibración se tiene en cuenta, pero no se corrige:** los intrínsecos no cambian. Corregir solo los
    extrínsecos de un ajuste conjunto rompe sus correlaciones con los intrínsecos: en el prototipo añadía hasta 81 ppm en vez de 14.
  - **El ruido se mide en los datos, por zonas** de la imagen. Recoge el solape de los subsets, los sesgos locales y lo que el
    modelo no explica.
  - **Si los datos bastan, se aplica siempre,** aunque el giro no sea significativo (`significant` lo dice). Si no se
    aplicara, un giro pequeño pasaría inadvertido y la covarianza sería falsa. Cuesta ≈ 8 ppm cuando no se ha movido nada.
  - **No se aplica, y lo dice,** si añade más de `max_scale_u` (20 ppm) a la escala, con menos de 200 puntos o de 20 zonas, con
    más de un 20 % de puntos malos o con un giro de más de 4 veces `drift`. Si además `significant` es cierto, hay que recalibrar.
  - **Los 20 ppm de C-8 son 1σ,** en la peor de las longitudes de más de media extensión de la zona medida. En un caso concreto
    el error puede ser mayor (hasta 35 ppm en 1300 repeticiones).
- **Medido** (E-20; 1300 repeticiones a campo lleno con giros de 0 a 0,5 mrad por cámara, y 100 en cada caso de la franja):

  | | Campo lleno | Franja de 40 × 240 mm, un par | Franja, cuatro pares |
  | --- | --- | --- | --- |
  | Residuo epipolar medio tras corregir | ≤ 0,0022 px | — | ≤ 0,0041 px |
  | Incertidumbre añadida a la escala, mediana y máxima | 8,2 y 11,0 ppm | 33 y 44 ppm | 18 y 22 ppm |
  | Error de escala antes, con 0,5 mrad (mediana) | 930 ppm | 679 ppm | 728 ppm |
  | Error de escala después (RMS del peor) | 8,8 ppm | — | 17 ppm |
  | Se aplica | siempre | nunca | 90 % |

  Con imágenes correladas (orden 1), lo mismo: 9 ppm a campo lleno; en la franja, 32 ppm con un par (no se aplica) y 16 con cuatro.
- **Incertidumbre declarada:** la media de error²/u² es 0,91 ± 0,07 (2u) en las 1300 repeticiones de la E-20 y 0,99 ± 0,07 en otras 1680 con
  semillas distintas (no conservadas). **Se juzga con una tolerancia fija, de 0,8 a 1,2** (un 10 % en `u`). El criterio previsto,
  que el 1 cayera en el intervalo de 2u, no se cumplía en la E-20 por 0,02, y se hace más estricto cuantas más repeticiones haya:
  acaba rechazando diferencias sin importancia. Las cifras de C-8 no cambian. Cambio aceptado por el usuario el 25-12-2026.
- **Límites:**
  - **Un cambio de la longitud de la base no se ve:** 10 µm son 24 ppm de error, y no aparecen en la incertidumbre.
  - **Un cambio de los intrínsecos se confunde con un giro:** medio píxel en el punto principal de una cámara da 95 ppm de error antes y 72
    después, con 8 ppm declarados. La función lo da por corregido, porque el residuo queda igual de bajo.
  - La covarianza usada es la de un ajuste lineal de referencia (T-08); falta una de richelieu_calibration (T-12).
  - Solo sintéticas. La parte real de C-8 es la T-19.
  - La corrección todavía no se guarda en el `.rdic.h5` ni se aplica a una serie (etapa 4).
- **Repite las cifras de D-074:** 0,1 mrad de la cámara 2 dejan un residuo medio de −0,91, 0,002 y −0,007 px alrededor de X, Y y Z,
  y cambian la escala 1, 230 y 3 ppm. D-074 daba 0,88, 0,003 y −0,20 px porque sumaba el giro a `rvec` con `T` fija; aquí la
  cámara gira sobre su centro y `T` gira con ella. La conclusión es la misma: el giro que cambia la escala, el de Y, casi no se ve.
- **Verificación:** `src/tests/test_extrinsics.py` (21 tests), `src/tests/test_correccion_extrinsecos.py` (11) y
  `validacion/correccion_extrinsecos.py`.

---

## Pendientes de decisión

| # | Cuestión | Necesaria para | Documento |
| --- | --- | --- | --- |
| ~~P-1~~ | Grados o radianes en el generador sintético. **Resuelto por D-026** | Antes de ampliar la API de `synthetic` | `convenciones.md` §1 |
| ~~P-2~~ | Traducción entre el marco del patrón de círculos y el marco de pose, sin reflexión. **Resuelto por D-069 y D-075** (en código desde la T-06) | Etapa 3 | `convenciones.md` §2.4 |
| P-3 | Ejes, origen y eje de carga del marco de la probeta | Etapa 5 | `convenciones.md` §2.5 |
| ~~P-4~~ | Funciones de forma y orden de sus parámetros. **Resuelto por D-032** | Etapa 2 | `convenciones.md` §6 |
| P-5 | Esquema definitivo de `.rdic.h5`, con las imágenes TIFF externas referenciadas por ruta y SHA-256 (D-063). El intercambio de la covarianza de la calibración está **resuelto por D-071** | Etapas 3 y 4 | `api.md` §5 |
| ~~P-6~~ | Qué cuenta como API pública. **Resuelto por D-027** | Antes de la 0.2.0 | `api.md` §1 |
| ~~P-7~~ | Guardar el patrón de speckle completo con la verdad de referencia. **Resuelto por D-034** (se implementa en T-13 y T-14) | Etapa 2 | `api.md` §3.4 |
| P-8 | Proveedor del patrón de calibración y de la barra. En la etapa 3 no hace falta, salvo que la máquina no alcance (D-068, D-069) | Compra sin fecha | D-012 |
| ~~P-9~~ | Valores reales de ruido de las DMK 38UX541. **Resuelto por D-065** (transferencia de fotones; no es una EMVA 1288 completa) | Etapa 2: T-26 (D-037) | D-014 |
| ~~P-10~~ | Comportamiento de `append_frames` cuando `timestamps` no tiene la misma longitud que las imágenes. **Resuelto por D-024** | Antes de la etapa 8 | `api.md` §4.2 |
| P-11 | Cumplir R-C2. El método está decidido (D-068) y D-020, confirmada (D-071). **Abierto** hasta conocer la incertidumbre de la máquina (T-02) y verificar la escala (T-18) | Etapa 3 | D-020, `api.md` §5 |
| ~~P-12~~ | Alineación de los 12 bit dentro de Mono16 (bits altos o bajos) y cómo se normalizan al leer. **Resuelto por D-064** (bits altos; se desplazan 4 bits) | Antes de la T-26 y de la etapa 8 | D-063 |
| ~~P-13~~ | Compresión de los TIFF de la cámara (se cree que LZW); comprobar con un fichero real. **Resuelto por D-064** (LZW, sin pérdidas) | Antes de la etapa 8 | D-063 |
| ~~P-14~~ | Nivel de saturación de la DMK 38UX541 en Mono16, para R-S4. **Resuelto: 4094** (D-064), confirmado con las dos cámaras en la T-26 (D-065) | T-26 y etapa 8 | D-064 |
