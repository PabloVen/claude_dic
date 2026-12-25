# Plan de desarrollo — Aplicación DIC 3D

Nov 14, 2026 · @Pablo

## Resumen

Objetivo: una aplicación de escritorio de DIC 3D con calidad metrológica y funciones equivalentes al núcleo de medida de ARAMIS o VIC-3D, desarrollada en unos 12 a 18 meses de dedicación parcial.

- **Motor**: propio en C++ con bindings a Python (pybind11). OpenCorr (licencia MPL-2.0) y DICe se usan como referencia y como oráculos de validación cruzada, no como dependencia.
- **Motivo**: la calidad metrológica exige controlar y documentar cada fuente de sesgo (interpolación, funciones de forma, calibración, propagación de incertidumbre).
- **Alcance v1**: calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de v1: comparación con FEA, multi-sensor y automatización avanzada.
- **Método de trabajo**: prototipo de cada algoritmo en NumPy, congelado como referencia de test, y portado a C++ comprobando que ambos coinciden.
- **Regla de avance**: ninguna etapa se cierra sin cumplir su criterio de salida.

## Arquitectura

Cuatro capas: el cálculo pesado en C++, todo lo demás en Python.

| Capa | Tecnología | Contenido |
| --- | --- | --- |
| Núcleo numérico | C++17, Eigen, OpenMP/TBB, CMake | Interpolación, IC-GN, emparejamiento estéreo, triangulación, deformaciones |
| Bindings | pybind11, scikit-build-core | Arrays NumPy sin copia; el GIL se libera en cálculos largos |
| Aplicación | Python, PySide6, PyVista/VTK | GUI, gestión de proyecto, visualización 3D, informes |
| Datos | HDF5 | Imágenes, calibración, resultados y metadatos trazables |

## Seguimiento de etapas

Cambia el estado de cada etapa en la columna Estado; las tareas detalladas están en la sección siguiente. Las duraciones son estimaciones para dedicación parcial.

| # | Etapa | Duración estimada | Criterio de salida | Estado |
| --- | --- | --- | --- | --- |
| 0 | Especificación metrológica | 2–3 sem | Documento de requisitos con cifras objetivo | Completada |
| 1 | Infraestructura y generador sintético | 3–4 sem | Compilación, tests y CI funcionando | Completada |
| 2 | Núcleo de correlación 2D | 8–10 sem (≈ 10–13 según `plan_etapa2.md`) | DIC Challenge 2D a nivel de códigos publicados (concretado en C-1 a C-10, D-030) | Completada |
| 3 | Calibración metrológica | 6–8 sem | Incertidumbre de parámetros y escala verificada (concretado en C-1 a C-10, `plan_etapa3.md`) | En curso (T-01 y T-04 a T-06 hechas) |
| 4 | Correlación estéreo y 3D | 8–10 sem | Stereo-DIC Challenge y traslación rígida superados | Pendiente |
| 5 | Deformaciones y posprocesado | 5–6 sem | Deformación nula y homogénea recuperadas dentro del ruido | Pendiente |
| 6 | Robustez | 6–8 sem | Ensayos reales hasta rotura sin pérdida de datos injustificada | Pendiente |
| 7 | Rendimiento | 3–4 sem | Tiempos de cálculo dentro de los objetivos de la etapa 0 | Pendiente |
| 8 | Adquisición | 4–6 sem | Captura sincronizada con señal de carga | Pendiente |
| 9 | GUI y flujo de trabajo | 8–10 sem | Ensayo completo sin tocar código | Pendiente |
| 10 | Validación e incertidumbre | 6–8 sem, más continuo | Informe de validación y presupuesto de incertidumbre | Pendiente |

## Tareas por etapa

Marca cada tarea al completarla; la etapa se cierra cuando se cumple su criterio de salida.

### 0. Especificación metrológica

- [x] Fijar ruido de desplazamiento objetivo (orientativo: 0,01–0,02 px)
- [x] Fijar ruido de deformación objetivo para un tamaño de VSG dado
- [x] Definir rango de distancias de trabajo, campos de visión y tamaños de imagen
- [x] Definir objetivos de tiempo de cálculo
- [x] Redactar el documento de requisitos

### 1. Infraestructura y generador sintético

Tareas detalladas y criterio de salida concretado (C-1 a C-7): `docs/plan_etapa1.md`.

- [x] Repositorio, estructura de paquetes y CMake
- [x] Extensión mínima C++ con pybind11 y scikit-build-core
- [x] Tests con pytest e integración continua
- [x] Formato de proyecto en HDF5
- [x] Generador de imágenes de speckle con deformación analítica y ruido controlado

### 2. Núcleo de correlación 2D

Tareas detalladas (T-01 a T-30) y criterio de salida concretado (C-1 a C-10): `docs/plan_etapa2.md`.

- [x] Criterio ZNSSD
- [x] IC-GN con funciones de forma de primer y segundo orden
- [x] Interpolación B-spline bicúbica y quíntica con prefiltrado
- [x] Estimación inicial por FFT o características
- [x] Propagación guiada por fiabilidad
- [x] Curvas de sesgo y desviación típica frente a desplazamiento subpíxel
- [x] Validación con DIC Challenge 1.0 y resolución espacial con 2.0

### 3. Calibración metrológica (evolución de richelieu\_calibration)

Tareas detalladas (T-01 a T-21) y criterio de salida concretado (C-1 a C-10): `docs/plan_etapa3.md`.

- [ ] Ajuste de haces conjunto con refinamiento de la geometría del patrón
- [ ] Selección del modelo de distorsión por criterios estadísticos
- [ ] Covarianzas de todos los parámetros
- [ ] Verificación de escala con longitudes de referencia
- [ ] Corrección de extrínsecos a partir del speckle durante el ensayo

Nota (2026-12-07, D-020): la calibración 2.4.1 ya exporta el `.npz` con `format_version`, pero sigue sin covarianza, con la escala ligada al paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente a un requisito de 100 ppm) y con referencias de longitud sin incertidumbre certificada. Las DMK 38UX541 no tienen dataset de calibración. Esta etapa no se puede cerrar hasta resolverlo. Cómo se trata, desde el 2026-12-23: la escala, en D-068, y la covarianza, en D-071.

### 4. Correlación estéreo y 3D

- [ ] Emparejamiento izquierda-derecha con restricción epipolar y forma de segundo orden
- [ ] Seguimiento temporal en ambas cámaras
- [ ] Triangulación óptima
- [ ] Propagación de incertidumbre de calibración y correlación a cada punto 3D
- [ ] Validación con traslaciones y rotaciones rígidas en mesa micrométrica
- [ ] Validación con el Stereo-DIC Challenge

### 5. Deformaciones y posprocesado

- [ ] Ajuste local de superficie y plano tangente
- [ ] Gradiente de deformación
- [ ] Tensores Green-Lagrange, Hencky e ingenieril; deformaciones principales
- [ ] Tamaño de VSG explícito y reportado
- [ ] Extensómetros virtuales
- [ ] Eliminación de movimiento de sólido rígido y alineación con la probeta

### 6. Robustez

- [ ] Actualización incremental de la referencia para grandes deformaciones
- [ ] Tratamiento de grietas y bordes
- [ ] Tolerancia a cambios de iluminación
- [ ] Métricas de calidad por punto y detección de atípicos
- [ ] Ensayos reales en CFRP, aluminio, acero y polímeros

### 7. Rendimiento

- [ ] Paralelización por subsets
- [ ] Gestión de memoria para series largas
- [ ] Evaluar GPU solo si no se alcanzan los objetivos

### 8. Adquisición

- [ ] Integración del SDK de The Imaging Source con trigger externo
- [ ] Lectura sincronizada de fuerza y desplazamiento de la máquina
- [ ] Ayudas en vivo: enfoque, exposición y calidad del speckle
- [ ] Medida de ruido estático previa al ensayo

### 9. GUI y flujo de trabajo

- [ ] Flujo guiado: proyecto, calibración, ROI y máscaras, parámetros, cálculo
- [ ] Mapas 3D y curvas
- [ ] Exportación e informes
- [ ] Interfaz de scripting y procesamiento por lotes

### 10. Validación e incertidumbre

- [ ] Ruido de fondo con imágenes estáticas
- [ ] Movimientos rígidos conocidos
- [ ] Comparación con extensómetro y galgas (clases ISO 9513 como referencia)
- [ ] Comparación con OpenCorr y DICe sobre los mismos datos
- [ ] Comparación con ARAMIS o VIC-3D, si hay acceso
- [ ] Presupuesto de incertidumbre según GUM
- [ ] Suite de regresión ejecutada en cada cambio

## Dependencias y datos de validación

- Las etapas 2 y 3 pueden avanzar en paralelo.
- La etapa 8 puede adelantarse para generar datos reales pronto.
- La etapa 4 necesita las etapas 2 y 3 cerradas; la 5 necesita la 4.
- La validación es continua: cada etapa tiene su criterio de salida.

| Conjunto de datos | Uso | Disponible |
| --- | --- | --- |
| DIC Challenge 1.0 (iDICs) | Sesgo y ruido del núcleo 2D | Sí |
| DIC Challenge 2.0 (iDICs) | Resolución espacial y gradientes | Sí |
| Stereo-DIC Challenge (iDICs) | Validación de la etapa 4 | Pendiente de descargar |
| Imágenes sintéticas propias | Tests de regresión | Etapa 1 |
| Ensayos propios | Robustez y validación final | Etapas 6 y 10 |

## Registro de avance

Añade una fila por hito o decisión, la más reciente arriba.

| Fecha | Etapa | Hito o decisión |
| --- | --- | --- |
| 25-12-2026 | 3 | **T-15 hecha:** corrección del giro de las cámaras con el speckle del ensayo (`stereo.correct_extrinsics`, D-080). En sintéticas a campo lleno, el error de escala pasa de ≈ 930 a ≈ 9 ppm con 0,5 mrad; en una franja de 40 × 240 mm un par de imágenes no basta, y la función lo dice. Falta comprobarla con imágenes reales (T-19). Lo que queda de la etapa depende de la toma de prueba, de la máquina y de richelieu\_calibration |
| 25-12-2026 | 3 | **T-14 hecha:** `correlate`, sin cambios, empareja las imágenes izquierda y derecha a 25° (D-079). En sintéticas, 100 % de puntos válidos y sesgo del residuo epipolar ≤ 0,0006 px; en tres pares reales a ≈ 21°, todos los puntos válidos. Generador nuevo de superficies con speckle vistas por una cámara (`SurfaceView`). Siguiente: T-15 |
| 25-12-2026 | 3 | **T-08 hecha:** conjuntos sintéticos con verdad para aceptar la calibración con círculos (200 imágenes y 50 realizaciones de centros) y un evaluador que juzga su `.npz` (`validacion/aceptacion_calibracion.py`, D-078). Las vistas siguen a ±30°: el desenfoque apenas cambia la incertidumbre en longitud. Protocolo de la toma de prueba (T-03) escrito; la toma, pendiente. Siguiente: T-14 aquí y T-09 en richelieu\_calibration |
| 24-12-2026 | 3 | **T-07 hecha:** generador sintético de la placa de círculos vista por las dos cámaras (`synthetic/plate.py`, D-077), con distorsión, desenfoque según la profundidad y el ruido medido de las DMK. Su error en el centro de los círculos es ≤ 1,4e-5 px, frente a un límite de 0,002 px (E-17). Siguiente: T-08 |
| 23-12-2026 | 3 | **T-05 hecha:** richelieu\_dic lee y valida la calibración (`stereo.load_calibration`), aplica el factor de escala de la máquina con su incertidumbre y la guarda sin modificar en el `.rdic.h5` 0.3 (D-076). Probada con un fichero real de formato 1; el formato 2, con covarianza, solo con sintéticos, porque la calibración no lo exporta todavía. Siguiente: T-07 |
| 23-12-2026 | 3 | **T-06 hecha:** marco y numeración de la placa de círculos en código (`stereo.CirclePattern`), contrastados con el SVG de producción. `cornerSubPix` usa el mismo centro de píxel que richelieu\_dic (sesgo + 2u ≤ 0,0033 px). Una numeración reflejada no la detectan ni el determinante ni el RMS: se comprueba la cara visible (D-075). Siguiente: T-05 y T-07 |
| 23-12-2026 | 3 | **T-04 hecha:** modelo de cámara, triangulación con sus sensibilidades y residuo epipolar de referencia en NumPy (`richelieu_dic.stereo`, D-074). Coincide con OpenCV a 2e-12 px y la dispersión con ruido coincide con la covarianza propagada (0,991–1,007). Siguiente: T-05 y T-06 |
| 23-12-2026 | 3 | **T-01 hecha:** decisiones D-067 a D-073 y `docs/requisitos_calibracion.md`, la especificación para richelieu\_calibration. El `.npz` pasa a formato 2, con covarianza; la escala la fija la máquina con un factor aparte; el marco del patrón queda fijado y las marcas de Ø 6 mm solo orientan. Solo documentación. Siguiente: T-04, y T-02 y T-03 del usuario |
| 23-12-2026 | 3 | **Aprobado `docs/plan_etapa3.md`:** tareas T-01 a T-21, criterio de salida C-1 a C-10, decisiones previas DE-1 a DE-9 y avisos A-1 a A-9. La calibración (detector, ajuste, covarianza y modelo) se hace en richelieu\_calibration, y aquí la lectura, las sintéticas con verdad, la verificación de la escala y la corrección de extrínsecos con speckle. La escala saldrá de desplazamientos de un centro de mecanizado cuya incertidumbre hay que comprobar primero (T-02). Solo documentación |
| 23-12-2026 | 2 | **Etapa 2 completada; versión 0.3.0.** Criterio de salida C-1 a C-10 cumplido, con evidencia en `docs/plan_etapa2.md` §10. En sintéticas, ruido de 0,0051 px y sesgo ≤ 0,0007 px (R-U1 y R-U3); deformación, 102 µε con VSG 73 px y 414 µε con VSG 37 px (R-E1 y R-E2); con speckle real en pares estáticos, ruido ≤ 0,0089 px. DIC Challenge 1.0 y 2.0, dentro del intervalo de los códigos publicados (con las condiciones de D-059). La línea base de R-T3 se ha repetido con el código final. Siguiente: etapa 3 (calibración) |
| 23-12-2026 | 2 | **T-26 hecha:** ruido real de las dos DMK 38UX541 (≈ 0,415 DN/e⁻ y 2,1 e⁻ de lectura, D-065) y umbral definitivo de R-S5, `MIG/σ_ruido ≥ 3,9` (D-066). Ruido estático con speckle real ≤ 0,0089 px. Hallazgo: las cámaras no son lineales por encima de ≈ 2700 DN. Siguiente: T-28 (cierre de la etapa) |
| 13-12-2026 | 2 | **T-30 hecha:** el paquete lee los TIFF Mono16 de la cámara y los normaliza a 0–4095 (`io.load_camera_tiff`). Corregida D-064: la cámara satura en 4094 (P-14 resuelto, a confirmar en la T-26). Siguiente: T-26, con las series del usuario |
| 13-12-2026 | 2 | **D-064:** analizado un TIFF Mono16 de la cámara. Es LZW, sin pérdidas, y big-endian, con los 12 bit en los bits altos. P-12 y P-13 resueltos; P-14 nuevo (nivel de saturación). Tarea de código T-30 planificada en `docs/plan_etapa2.md`, requisito previo de la T-26. Solo documentación |
| 13-12-2026 | 0 (afecta a la 8) | **D-063:** formato de píxel Mono16 e imágenes TIFF de 16 bit sin pérdidas; el `.rdic.h5` las referenciará por ruta y SHA-256, sin duplicarlas. Pendientes P-12 (alineación de los bits en Mono16) y P-13 (compresión), que se comprobarán con un TIFF de la cámara. Solo documentación |
| 10-12-2026 | 2 | **Casilla «Criterio ZNSSD» marcada.** T-04 a T-08 hechas: B-spline cúbica y quíntica en NumPy y C++ (D-039, D-040), error de interpolación medido (E-11) y margen al borde (D-041), funciones de forma (D-042) e IC-GN de referencia con ZNSSD (`icgn_ref`, D-043), cuya ZNSSD coincide con `core.znssd_ref` (1e-12). Detalle y evidencia en `docs/plan_etapa2.md` §10 |
| 09-12-2026 | 2 | **Etapa 2 en curso: T-01 a T-03 hechas.** T-01: documentación heredada de la etapa 1 al día (`api.md` §0, §6 y §7; `convenciones.md` §8; `instrucciones_proyecto.md`; `CLAUDE.md`). T-02: DIC Challenge 2D 1.0 y 2.0 en `datasets/` (fuera de git), inventario de 267 imágenes (todas de 8 bit) en `validacion/inventario_datasets.json`, lector con la verdad de referencia en la convención propia (`validacion/datos.py`) y 18 tests con el marcador `data` (pasan en Linux con los datos; Windows y CI sin probar). Hallazgos en `docs/validacion_etapa2.md` §1: signos de TexGen y de la mesa, escalón en y de la 3b, centro de rotación (256, 256), anchuras distintas en la muestra 14 y resultados por código del 2.0 disponibles. T-03: decisiones D-030 a D-038 (criterio frente a los códigos publicados, datos, funciones de forma, dependencias, formato 0.2, regla k = 2, versión 0.3.0, T-26 sí, diseño del núcleo 2D); P-4 y P-7 resueltos; API propuesta en `api.md` §9. Sin código del paquete. Ninguna casilla de la etapa 2 se marca todavía |
| 09-12-2026 | 2 | Creado y revisado `docs/plan_etapa2.md`: tareas T-01 a T-29 (la T-29 verifica el error del propio generador sintético antes de las campañas), criterio de salida concretado en C-1 a C-10 (interpolación, IC-GN, estimación inicial y propagación, R-U1/R-U3, R-E1/R-E2/R-E6, R-S5, DIC Challenge 1.0 y 2.0, R-D4/R-D5, CI y documentación), decisiones previas DE-1 a DE-8 y avisos A-1 a A-9 (entre ellos: R-E1 exige en la práctica σ_u ≈ 0,01 px; «a nivel de códigos publicados» no es medible sin concretar, datos del Challenge en 8 bit frente a R-D1, umbral de R-S5 sin imágenes reales). Solo documentación |
| 08-12-2026 | 1 y 2 | **Etapa 1 completada; versión 0.2.0.** Criterio de salida C-1 a C-7 cumplido con evidencia en `docs/plan_etapa1.md` §9: núcleo C++ con MSVC de VS 2026 (D-021) y CMake, 0 avisos, `ctest` OK; extensión pybind11 compilada (D-022); 82 tests pytest en Windows con `RDIC_REQUIRE_CORE=1` y 0 omitidos; CI en verde en Ubuntu y Windows con Python 3.10–3.13 (D-025); `Project` con h5py, `append_frames` atómico (D-024) y `new_result` sin colisiones; serie sintética completa en `.rdic.h5`; R-D5 con doble ejecución en procesos distintos. Decisiones D-021 a D-029; P-1, P-6 y P-10 resueltos. Cambios de API: `append_frames`, `new_result` y ángulos en radianes en `synthetic` (incompatible, D-026). La etapa 2 pasa de «En curso» a «Pendiente»: ZNSSD existe en NumPy y C++ y coincide con `rel = 1e-12`, pero ninguna tarea de la etapa 2 está hecha. T-16 (opcional) no se ha hecho |
| 07-12-2026 | 1 | Creado `docs/plan_etapa1.md`: tareas T-01 a T-16, criterio de salida concretado en C-1 a C-7 y decisiones previas DE-1 a DE-7. Solo documentación |
| 07-12-2026 | 1 y 3 | Copias de la calibración actualizadas en el Contexto (2.4.1, con la 2.5.0 en desarrollo; ahora también `decisiones.md`). `docs/` actualizado: `api.md` §5 (claves `format_version`, `image_set_sha256` y `richelieu_version`; limitaciones vigentes), `convenciones.md`, `decisiones.md` (D-020 propuesta y P-11) y el Plan. Conflicto señalado con R-C2 (escala y referencias de longitud). Solo documentación: sin cambios de código ni ejecución de nada |
| 23-11-2026 | 1 | Tests Python movidos de `tests/` a `src/tests/` (D-019); actualizados `pyproject.toml`, la CI, el README y la documentación. Verificado: 36 tests pasan y 4 se omiten, con el mismo resultado que antes (Linux, Python 3.13). La CI no se ha ejecutado con la nueva ruta. Documentos de `docs/` solo en el repositorio, con `decisiones.md` nuevo; en el Contexto quedan las copias de la calibración y los SVG del patrón |
| 22-11-2026 | 1 | Código 0.1.0 integrado en el repositorio (sin commitear). Verificado en Linux: test C++ compilado con g++ (OK) y 36 tests pytest con Python 3.13, con 4 omitidos por falta de la extensión compilada y de h5py. Sin verificar: extensión pybind11, HDF5 con h5py, CI, Windows/MSVC. ZNSSD existe en NumPy y C++, pero la comparación C++–NumPy no se ha ejecutado. Convención del centro del píxel fijada en el código (centro del píxel de la fila r y la columna c en x = c, y = r); pendiente de verificar con richelieu\_calibration. Tests en `tests/` (raíz) |
| 15-11-2026 | 1 | Código de la etapa 1 entregado (richelieu\_dic 0.1.0). Verificado: núcleo C++ con ctest, generador sintético, 36 tests pytest. Pendiente en el PC local: compilar la extensión pybind11, probar el formato HDF5 con h5py y primera ejecución de la CI |
| 15-11-2026 | 0 | Etapa 0 cerrada: documento de requisitos con campo de 340 mm (0,0755 mm/px), especificación y SVG del patrón de calibración |
| 14-11-2026 | — | Plan aprobado; motor propio en C++ con pybind11 |

## Fuentes

- [OpenCorr (GitHub)](https://www.github.com/vincentjzy/OpenCorr)
- [DICe releases (GitHub)](https://github.com/dicengine/dice/releases)
