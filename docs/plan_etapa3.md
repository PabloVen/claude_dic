# Plan de la etapa 3 — Calibración metrológica

**Fecha:** 2026-12-23 · **Etapa:** 3 · **Estado:** en curso; T-01 y T-04 a T-06 hechas (2026-12-23), T-07 (2026-12-24), T-08, T-14 y T-15 (2026-12-25) ·
**Código de partida:** 0.3.0 (commit `84a94cc`, árbol de trabajo limpio)

Documento de trabajo para ejecutar y cerrar la etapa 3 con Claude Code. Concreta la fila de la etapa 3 del
`Plan de desarrollo — Aplicación DIC 3D.md` (duración estimada allí: 6–8 semanas; no se ha vuelto a estimar). Su criterio
de salida, «incertidumbre de parámetros y escala verificada», se concreta aquí en las condiciones medibles C-1 a C-10 (§4).

- Requisitos: `Etapa 0 — Requisitos metrológicos DIC 3D.md`, R-C1 a R-C8, R-G1 a R-G4, R-D4 y R-D5.
- Decisiones: `decisiones.md`. Las de esta etapa empiezan en D-067 (§5); la siguiente libre es **D-081**. Afectan a D-012,
  D-016, D-017 y D-020 y a los pendientes P-2, P-5, P-8 y P-11.
- API: `api.md` (§5, contrato de entrada de la calibración; §8, registro de cambios).
- Formato: `formato_proyecto.md` (0.3 desde la T-05).
- Convenciones: `convenciones.md` (§2.2 centro del píxel, §2.3 marco global, §2.4 patrón, §3 modelo de cámara).
- Dependencia externa: richelieu_calibration, commit `4dbd5be` (2026-12-14; 2.4.1 publicada y 2.5.0 en desarrollo). El
  usuario ha confirmado que sus `api.md`, `convenciones.md` y `decisiones.md` (hasta su D30) son los vigentes. En este
  documento, «D30 de la calibración» es una decisión de aquel registro, y «D-030», una de este.

## 1. Cómo usar este documento

- Cada tarea tiene un identificador `T-NN`, las condiciones que cubre (`C-N`), sus dependencias, los ficheros que toca, el
  criterio de aceptación y cómo se verifica. Los identificadores T, C, A y DE son **de esta etapa**: no son los de
  `plan_etapa2.md`. Las campañas siguen la numeración común (desde E-17).
- El criterio de aceptación está escrito **antes** del cambio. Si hay que afinarlo, se afina antes de cambiar código y se
  anota en §10.
- Las cifras marcadas **(p)** son provisionales: propuestas razonadas, no requisitos de la Etapa 0. Se pueden endurecer
  con la primera medida; **no se relajan sin una entrada D-NNN**.
- Una tarea = una sesión de Claude Code en modo Plan = uno o varios commits pequeños que citan el `T-NN`.
- **[usuario]**: necesita una acción o una decisión del usuario. **[calibración]**: se hace en el repositorio de
  richelieu_calibration, en sus sesiones y con sus reglas, no desde aquí (D-017).
- Si una tarea choca con un requisito o con una decisión vigente, se para y se avisa antes de seguir.

## 2. Estado de partida (23-12-2026)

| Elemento | Estado | Fuente |
| --- | --- | --- |
| Lectura de la calibración en richelieu_dic | **No existe.** El grupo `/calibration` del `.rdic.h5` se crea vacío | `api.md` §5; `io/project.py` |
| Proyección, distorsión y triangulación | **No existen.** El generador sintético solo trabaja en el plano de la imagen | `convenciones.md` §3 |
| richelieu_calibration: ajuste de haces con tablero estimado | Hecho, **solo con tablero de ajedrez** completo. Modelo fijo de 5 coeficientes | `StereoBundle`, su `api.md` §1.5 |
| Covarianza | Se calcula dentro del ajuste, pero no se exporta. Formato decidido: submatriz 24 × 24 (su D7). El bloque de `T` está sin escalar | Su `api.md` §1.5 y §4 |
| Detector de círculos | No existe en richelieu_calibration. En richelieu_estimation hay uno con polaridad oscura y modo sobre la imagen original, solo de 8 bits, sin probar con imágenes reales de la placa | `estimation_core.detection` |
| Corrección de excentricidad, selección de modelo, vistas parciales | No existen; previstas en sus fases 2 y 3, sin empezar | Su auditoría, «Plan de actualización» |
| Lectura de Mono16 | Hecha en la 2.5.0 en desarrollo (su D30), sin probar con las DMK | Su `CLAUDE.md` |
| Placa de círculos (21 × 17, paso 12 mm) | Impresa a tamaño real sobre CFRP y verificada con calibre. **Sin certificar** | Su D27; el usuario |
| Referencia de longitud | Centro de mecanizado con certificado (incertidumbre **por comprobar**) y LVDT calibrados con su incertidumbre | El usuario, 23-12-2026 |
| Imágenes de calibración con las DMK | Ninguna. El usuario puede hacerlas ya | — |
| Imágenes estáticas de speckle con las dos DMK | Series B1 a B5 del 22-12-2026, con base de 36,5 cm y a 1 m | `validacion_etapa2.md` §13 y §14 |

## 3. Avisos antes de empezar

| # | Aviso | Cómo se trata |
| --- | --- | --- |
| A-1 | **La escala depende de la referencia, no del número de vistas.** Si los errores de posición de los círculos son independientes, ±10 µm por círculo dan ≈ 6 ppm en 250 mm (§3.1). Un error de escala común de la impresión, en cambio, pasa entero, y el RMS no lo ve. Un calibre de 0,01–0,02 mm sobre los 240 mm de la rejilla deja 40–80 ppm | La placa no fija la escala; la fija la máquina (DE-2) |
| A-2 | **No se conoce la incertidumbre de la máquina.** R-C2 son 25 µm en 250 mm. Para demostrarlo hace falta U ≤ 8 µm (k = 2), un tercio del límite. Con escalas de acero, 1 K de duda son ≈ 11 ppm | T-02 es lo primero. Si no alcanza: medir los ejes con una referencia trazable o llevar la placa a un laboratorio. **R-C2 no se relaja** |
| A-3 | **R-C5 (±30°) choca con la profundidad de campo.** La placa inclinada 30° ocupa ±60 mm y, sumada al volumen de R-C4, ±90 mm. A f/8 el desenfoque es de ≈ 3,3 y 4,8 px, frente a los 2 px del límite de ±35 mm. R-G3 solo obliga a la probeta, no a la placa | El efecto se mide en sintéticas (T-08) antes de la sesión real. Si pesa, se baja la inclinación con una entrada D-NNN. **Medido (T-08, D-078):** el desenfoque llega a 8,5 px, pero la incertidumbre en longitud apenas cambia (6,2 → 6,3 ppm) y la de la focal baja a la mitad. Se mantienen ±30° |
| A-4 | **Excentricidad.** El centro de la elipse no es la proyección del centro del círculo. A 30° y 1 m se desvía ≈ 0,012 px (Ø 3 mm) y ≈ 0,050 px (Ø 6 mm) | Se corrige en el ajuste, y los Ø 6 mm solo orientan (DE-4). La Etapa 0 decía que también se usan como puntos de calibración |
| A-5 | **Corregir los extrínsecos con speckle puede estropear la escala.** Con 2025 puntos a 0,02 px, la corrección libre añade ≈ 14 ppm a campo lleno, pero ≈ 105 ppm en una probeta de 40 × 240 mm: más que R-C2 | Corrección con información previa y desactivada por defecto (DE-6) |
| A-6 | **La cruz PONTOS sí tiene una incertidumbre declarada.** Los certificados de 2012 y 2014 son del sistema de cámaras PONTOS, que usa la cruz como patrón. En los dos, la cruz figura con 0,01 mm (sin factor k), y el de 2012 da como última calibración de la cruz junio de 2006. La D28 de la calibración atribuye las distancias al certificado de 2012 y dice que no hay incertidumbre | Solo sirve para medir acuerdo: 20 años sin calibrar y k desconocido. La distancia 13-14 (199,247 mm) cabe en el campo. Sus dianas (Ø 32 mm) tienen ≈ 1,4 px de excentricidad a 30°. La D28 se corrige allí |
| A-7 | Las cámaras dejan de ser lineales por encima de ≈ 2700 DN (D-065), y el fondo de la placa es blanco | Exponer con el blanco ≤ 2700 DN (DE-8) |
| A-8 | **El camino crítico está en otro repositorio.** El detector, el ajuste con círculos y la covarianza no existen todavía | Se especifican en la T-01 y se aceptan con los conjuntos de la T-08. Los bloques B, C y E avanzan sin ellos |
| A-9 | Las series de speckle del 22-12-2026 se hicieron con una base de 36,5 cm (≈ 21°), no con la de referencia | Valen para la viabilidad de la T-14, no para cerrar C-8 |

### 3.1 Cálculo previo

Covarianza formal del ajuste estéreo con los parámetros verdaderos (jacobiano de `cv2.projectPoints`), hecha el 23-12-2026
para dimensionar el plan. Supuestos: 35 mm y 2,74 µm, 1 m, 25 vistas con giros de hasta ±30°, 5 coeficientes de distorsión
y errores de detección y de placa independientes entre puntos. **No simula imágenes ni el detector**, el código no se ha
conservado y las cifras solo ordenan casos; la T-08 las repite con scripts en git.

| Base | σ de detección | u por coordenada de la placa | u(fx) | u(L)/L en 250 mm |
| --- | --- | --- | --- | --- |
| 440 mm (25°) | 0,02 px | 1 µm | 0,09 px | 0,6–2,3 ppm |
| 440 mm (25°) | 0,02 px | 10 µm | 0,09 px | 5,7–6,1 ppm |
| 440 mm (25°) | 0,02 px | 30 µm | 0,09 px | 17 ppm |
| 440 mm (25°) | 0,05 px | 10 µm | 0,23 px | 5,7–8,0 ppm |
| 365 mm (21°) | 0,02 px | 10 µm | 0,09 px | 5,7–6,2 ppm |

**Centro del píxel.** En 12 esquinas sintéticas con la convención de D-016, `cornerSubPix` da un sesgo medio de 0,004 y
0,003 px (máximo, 0,017 px). Apunta a que OpenCV usa el mismo origen, `(0, 0)`; falta el test formal (T-06).

## 4. Criterio de salida

La etapa 3 se cierra cuando se cumplen **todas** estas condiciones, con la evidencia en §10. La regla de decisión es la de
D-035: valor + 2u ≤ límite.

| ID | Condición | Cómo se verifica | Tareas |
| --- | --- | --- | --- |
| C-1 | **Lectura.** El `.npz` se lee y se valida (claves, formas, `format_version`, `T_x < 0`), se guarda en `/calibration` del `.rdic.h5` 0.3 y se recupera bit a bit. La proyección propia coincide con `cv2.projectPoints` a ≤ 1e-9 px | `pytest` | T-04, T-05 |
| C-2 | **Convenciones.** D-016 comprobada con `cornerSubPix` y con el detector de círculos (sesgo medio ≤ 0,01 px). Marco del patrón fijado, sin reflexión y con test (P-2) | `pytest` y E-18 | T-06, T-13 |
| C-3 | **Detector.** En sintéticas con el ruido de las DMK e inclinaciones de hasta ±30°: sesgo del centro ≤ 0,01 px y σ ≤ 0,02 px (p); numeración correcta en el 100 % de las vistas, también con la placa cortada. En estáticas reales, σ ≤ 0,02 px (p) | E-18; estáticas de T-03 y T-16 | T-09, T-13, T-17 |
| C-4 | **Ajuste y covarianza en sintéticas.** Error de longitud en 250 mm ≤ 30 ppm (p) en todo el volumen, con la escala conocida. Covarianza coherente: el error normalizado de los parámetros de cámara cae en el intervalo χ² del 95 % con ≥ 50 realizaciones | E-19 | T-10 a T-13 |
| C-5 | **Calibración real (R-C1, R-C4, R-C5).** RMS ≤ 0,05 px con todas las vistas y las dos cámaras, ≥ 25 vistas, volumen de 340 × 340 × 60 mm y esquinas cubiertas. Ninguna vista descartada por su RMS. Modelo de distorsión elegido por criterio estadístico y validación cruzada | E-21 | T-16, T-17 |
| C-6 | **Covarianza real (R-C6).** Matriz 24 × 24 exportada. Con ≥ 5 calibraciones independientes (p), la incertidumbre declarada cubre la dispersión observada de parámetros y longitudes; si no, se amplía y se documenta el factor | E-21 | T-12, T-17 |
| C-7 | **Escala (R-C2).** ≥ 12 desplazamientos de 250 mm (p) en X, Y y diagonal, a tres profundidades, **no usados para fijar la escala**: \|error\| + U ≤ 25 µm en todos, con la máquina y la temperatura dentro de U. En Z (≥ 60 mm) se informa el error | E-22 | T-02, T-16, T-18 |
| C-8 | **Extrínsecos con speckle.** En sintéticas, con giros de hasta 0,5 mrad: residuo epipolar medio ≤ 0,01 px (p) tras corregir y ≤ 20 ppm (p) añadidos a la escala; si los datos no bastan, lo dice y no corrige. En real, reduce el residuo tras un movimiento provocado y coincide con una recalibración dentro de 2u | E-20, E-23 | T-14, T-15, T-19 |
| C-9 | **Estabilidad (R-C7, R-C8).** Comprobación del ruido estático y de los extrínsecos antes y después, con el umbral escrito antes de medir. Ópticas bloqueadas y enfoque, diafragma y distancia sin tocar | E-23 | T-16, T-19 |
| C-10 | **Calidad.** Trazabilidad (R-D4) y reproducibilidad bit a bit (R-D5); CI en verde en Ubuntu y Windows, 0 omitidos salvo los `data`; `ruff` sin avisos; línea base de la etapa; documentación al día; versión 0.4.0 | Revisión del diff de cierre | T-01, T-20, T-21 |

C-5 a C-9 dependen del montaje y pueden **no cumplirse** aunque el código sea correcto. Si pasa, se avisa, se analiza la
causa y se propone un remedio con una entrada D-NNN; no se cambia el requisito para pasar.

**Correspondencia con el Plan de desarrollo.** Cada casilla de la etapa 3 se marca cuando se cumple lo indicado:

| Casilla del Plan | Se marca cuando | Tareas |
| --- | --- | --- |
| Ajuste de haces conjunto con refinamiento de la geometría del patrón | C-4 y C-5 | T-10, T-13, T-17 |
| Selección del modelo de distorsión por criterios estadísticos | C-5 | T-11, T-17 |
| Covarianzas de todos los parámetros | C-4 y C-6 | T-10, T-12, T-17 |
| Verificación de escala con longitudes de referencia | C-7 | T-02, T-18 |
| Corrección de extrínsecos a partir del speckle durante el ensayo | C-8 | T-14, T-15, T-19 |

## 5. Decisiones previas

Decididas el 2026-12-23 al aprobar el plan. En `decisiones.md` (T-01): DE-1 es D-067; DE-2, D-068; DE-3, DE-4 y DE-5, D-069;
DE-6, D-070; DE-7, D-071; DE-8, D-072, y DE-9, D-073. Si hay diferencias, vale la entrada D-NNN.

| ID | Cuestión | Decisión |
| --- | --- | --- |
| DE-1 | Qué se hace en cada repositorio | **En richelieu_calibration:** detector, ajuste, covarianza, selección de modelo e informe de calibración, en paralelo y sin esperar a su dataset f12b. **Aquí:** contrato de entrada, sintéticas estéreo con verdad, aceptación, verificación de la escala y extrínsecos con speckle. Aquel repositorio no se edita desde aquí (D-017) |
| DE-2 | Escala (P-11) | La fija un subconjunto de los desplazamientos de la máquina y la verifican otros, de otros ejes y profundidades. Se aplica aquí como un factor sobre `T`, con su incertidumbre y su origen registrados. El LVDT comprueba los desplazamientos cortos, y la cruz, el acuerdo. Sustituye en esta etapa a la barra de D-012 |
| DE-3 | Patrón (P-8) | La placa impresa, con su geometría estimada en el ajuste. La placa certificada queda como salida de A-2 |
| DE-4 | Círculos de Ø 6 mm | Solo orientan; no entran en el ajuste. Corrige la Etapa 0 |
| DE-5 | Marco del patrón (P-2) | Origen en el centro del primer círculo (arriba a la izquierda), X hacia la marca X, Y hacia abajo (contrario a la marca Y) y Z hacia dentro de la placa. Índice = fila · 21 + columna, desde 0. Es dextrógiro y sigue el criterio del marco del tablero. Las coordenadas del plano, con origen en la esquina de la placa, se llevan a este marco restando (30, 29) mm |
| DE-6 | Corrección de extrínsecos | 5 grados de libertad con `‖T‖` fija. Información previa: la covarianza de la calibración más la deriva admitida. Desactivada por defecto y registrada siempre en el resultado |
| DE-7 | Contrato del `.npz` (confirma D-020) | Claves nuevas: covarianza 24 × 24 con el orden documentado y `T` ya escalada, origen e incertidumbre de la escala, y modelo de cámara y óptica. Sin covarianza, el fichero se lee con aviso y no se propaga incertidumbre. Los números de serie no van a git |
| DE-8 | Montaje | Base ≈ 440 mm (25°), 1 m, 35 mm, f/8, Mono16, ganancia 0 dB, gamma 1 y blanco ≤ 2700 DN |
| DE-9 | Lenguaje y versiones | Solo NumPy y SciPy; la triangulación en C++ es de la etapa 4. Al cerrar, versión 0.4.0 y formato 0.3 |

## 6. Tareas

### Bloque A — Preparación

#### [x] T-01 · Decisiones y especificación para richelieu_calibration
- **Cubre:** C-10 · **Depende de:** nada.
- **Ficheros:** `decisiones.md` (D-067 y siguientes; D-020 confirmada; P-2 y P-11 resueltos o acotados), `api.md` §5,
  `convenciones.md` §2.4, `Etapa 0` (DE-4) y `docs/requisitos_calibracion.md` (nuevo).
- **Contenido de `requisitos_calibracion.md`:** lo que el usuario lleva a las sesiones de richelieu_calibration: las tareas
  T-09 a T-12 con su aceptación, las claves del `.npz` (nombre, forma, unidad y orden), el marco del patrón y el aviso A-6.
- **Aceptación:** cada clave nueva tiene nombre, forma, tipo, unidad y comportamiento si falta; ningún documento contradice
  DE-1 a DE-9.
- **Hecho (23-12-2026):** D-067 a D-073 y `docs/requisitos_calibracion.md`. Concretado al hacerla, y aprobado por el usuario:
  el `.npz` pasa a formato 2 y se sigue leyendo el 1 con aviso; la incertidumbre de la escala va fuera de la covarianza; y se
  añaden claves para el patrón, los puntos usados, el modelo de distorsión y la excentricidad.

#### [ ] T-02 · Incertidumbre de la referencia de longitud **[usuario]**
- **Cubre:** C-7 · **Depende de:** nada. **Es lo primero, junto con la T-01.**
- **Qué aporta el usuario:** del certificado de la máquina, exactitud e incertidumbre por eje, fecha, temperatura de
  referencia y si las escalas compensan la temperatura; recorridos; y el rango e incertidumbre de los LVDT.
- **Aceptación:** presupuesto de incertidumbre de un desplazamiento de 250 mm por eje y en diagonal (certificado,
  temperatura, repetibilidad, perpendicularidad entre ejes y posicionamiento). Resultado escrito: U (k = 2) y si es ≤ 8 µm.
- **Si no llega a 8 µm:** se avisa y se elige entre las salidas de A-2 antes de preparar la T-16. Con U entre 8 y 25 µm la
  verificación es posible, pero con poco margen para el error del sistema: lo decide el usuario.
- **En git:** solo las cifras. Ni números de serie, ni empresa, ni nombres.

#### [ ] T-03 · Protocolo de adquisición y toma de prueba **[usuario]**
- **Cubre:** C-3 · **Depende de:** T-01 (DE-8).
- **Ficheros:** `docs/adquisicion_calibracion.md` (nuevo). Imágenes en `datasets/` (fuera de git), con su inventario de
  huellas en `validacion/`.
- **Toma de prueba en banco, no en la máquina:** 5–8 pares con la placa (frontal, ±15° y ±30° en los dos ejes, una cortada
  por el borde) y 20 estáticas de una misma pose.
- **Aceptación:** nivel del blanco ≤ 2700 DN, 0 píxeles saturados y las tres marcas visibles; ancho del borde medido en el
  centro y en los extremos de profundidad; protocolo revisado con lo aprendido.
- Aprovecha la guía de adquisición de richelieu_calibration, que hoy supone ópticas de 12 mm y no las de 35 mm.
- **Protocolo escrito (25-12-2026), toma pendiente del usuario:** `adquisicion_calibracion.md`. Son 12 posiciones y no 5–8,
  porque las pedidas arriba ya suman 10; las otras dos, de frente a ± 30 mm, miden el borde en los extremos de profundidad.

### Bloque B — Geometría y lectura (C-1, C-2)

#### [x] T-04 · Modelo de cámara y triangulación de referencia
- **Cubre:** C-1 · **Depende de:** nada.
- **Ficheros:** `src/richelieu_dic/stereo/geometry.py` (nuevo) y `src/tests/test_stereo_geometry.py`.
- **Contenido (`_ref`, NumPy, `float64`):** proyección Brown-Conrady con sus derivadas, corrección de la distorsión,
  triangulación lineal y refinada por mínimos cuadrados de reproyección, y residuo epipolar.
- **Aceptación:** proyección = `cv2.projectPoints` a ≤ 1e-9 px; ida y vuelta de la distorsión ≤ 1e-9 px en toda la imagen;
  triangulación sin ruido ≤ 1e-8 mm; derivadas = diferencias finitas a 1e-6 relativo; con ruido, dispersión = covarianza
  propagada al 5 %.
- **Hecho (23-12-2026):** `richelieu_dic.stereo`, con 76 tests (D-074; cifras en §10). Añadido al plan, con el visto bueno
  del usuario: las sensibilidades de la triangulación a las observaciones y a los 24 parámetros, que necesita la T-18.

#### [x] T-05 · Lectura de la calibración y formato 0.3
- **Cubre:** C-1, C-10 · **Depende de:** T-01, T-04.
- **Ficheros:** `stereo/calibration.py` (`StereoCalibration`, `load_calibration`), `io/project.py`, `formato_proyecto.md`,
  `test_calibration_io.py`.
- **Aceptación:** `allow_pickle=False`; error claro si falta una clave, si una forma no es la del contrato o si
  `format_version` no es 1 ni 2 (D-071); aviso si `T_x > 0` o si no hay covarianza; se comprueba que `R` es una rotación y que
  la covarianza es simétrica y semidefinida positiva; ida y vuelta por `/calibration` bit a bit; se guardan la huella del
  `.npz`, `image_set_sha256` y `richelieu_version`; los ficheros 0.1 y 0.2 se siguen abriendo.
- **Escala (DE-2):** el factor aplicado, su incertidumbre y su origen quedan registrados, y la calibración original se
  conserva sin modificar.
- **Se prueba** con `.npz` sintéticos en la CI y, con el marcador `data`, con uno real de richelieu_calibration.
- **Hecho (23-12-2026):** `load_calibration`, `StereoCalibration` con `with_scale`, y `Project.set_calibration` y
  `calibration`, con 164 tests (cifras en §10; D-076). **El formato 2 solo está probado con ficheros sintéticos** hasta que
  richelieu_calibration lo exporte (T-12); con uno real lo comprueba la T-13.

#### [x] T-06 · Marco del patrón y centro del píxel
- **Cubre:** C-2 · **Depende de:** T-01.
- **Ficheros:** `stereo/pattern.py` (coordenadas nominales, numeración y marcas) y `test_pattern.py`.
- **Aceptación:** 357 centros que coinciden con el SVG de producción; marcas O, X e Y en (columna, fila) = (10, 8), (13, 8) y
  (10, 6) desde 0; determinante +1 en la pose recuperada de una vista sintética y error si se refleja; sesgo medio de
  `cornerSubPix` sobre esquinas sintéticas ≤ 0,01 px con el origen en (0, 0).
- **Hecho (23-12-2026):** `CirclePattern` y `check_visible_side`, con 27 tests (cifras en §10). Corregido, con el visto bueno
  del usuario: un reflejo no se detecta por el determinante, sino porque la placa se ve por detrás (D-075).

### Bloque C — Sintéticas estéreo (C-3, C-4)

#### [x] T-07 · Generador de la placa vista por las dos cámaras
- **Cubre:** C-3, C-4 · **Depende de:** T-04, T-06.
- **Ficheros:** `synthetic/plate.py` (nuevo), `test_plate.py` y campaña E-17 (`validacion/error_generador_placa.py`).
- **Contenido:** cada subpíxel se lleva al plano de la placa con el modelo completo (distorsión incluida); desenfoque según
  la profundidad, integración en el píxel y ruido de `Camera` con los valores de D-065. Placa con errores de posición, de
  escala y de planitud opcionales. La verdad (parámetros, poses, centros proyectados y placa) va en JSON.
- **Aceptación:** error del propio generador ≤ 0,002 px en el centro proyectado, medido con una malla más fina, **antes** de
  usarlo; mismas imágenes bit a bit con la misma semilla; una imagen de 4504 × 4504 px sin agotar la memoria (por teselas,
  como en `validacion/tiempos.py`).
- **Hecho (24-12-2026):** los criterios, sin cambios. El método es otro, con el visto bueno del usuario: se integra por el
  contorno de cada círculo, sin subpíxeles ni teselas, y la malla fina solo comprueba (D-077).

#### [x] T-08 · Conjuntos de aceptación y evaluador
- **Cubre:** C-3, C-4 · **Depende de:** T-05, T-07.
- **Ficheros:** `validacion/aceptacion_calibracion.py` y sus tests.
- **Contenido:**
  - conjuntos de imágenes con verdad (nominal; placa con flecha y anisotropía; distorsión nula y con cinco coeficientes);
  - conjuntos de centros con ruido, sin imágenes, para las ≥ 50 realizaciones de la covarianza;
  - evaluador que recibe un `.npz` y su verdad y da el error de los parámetros, el error de longitud en el volumen y el
    error normalizado.
- **Aceptación:** el evaluador da cero con los parámetros verdaderos y detecta errores puestos a propósito (escala de
  100 ppm, medio píxel, `T` sin escalar, placa reflejada).
- **Responde a A-3 y A-4:** efecto de inclinar ±15°, ±20° y ±30° con el desenfoque real, y de la excentricidad sin corregir.
- **Hecho (25-12-2026):** los criterios, sin cambios. Una placa reflejada solo se detecta en el `.npz` si la placa no es
  perfectamente nominal (D-078).

### Bloque D — En richelieu_calibration (C-3 a C-6) **[calibración]**

Las ejecuta el usuario en las sesiones de aquel repositorio, con sus reglas, su registro de decisiones y su versión. Aquí
solo constan lo que se pide y cómo se acepta.

#### [ ] T-09 · Detector de círculos **[calibración]**
- **Depende de:** T-01; la toma de T-03 sirve de primera prueba real.
- **Se pide:** círculos oscuros sobre blanco, en la imagen original sin calibración previa; Mono16 sin reducir a 8 bits en el
  refinado; orientación por las tres marcas; numeración de DE-5; vistas con la placa cortada; σ estimada por círculo.
- **Por decidir allí:** dónde vive el detector común con richelieu_estimation (su D6).

#### [ ] T-10 · Ajuste con círculos y covarianza **[calibración]**
- **Depende de:** T-09.
- **Se pide:** corrección de la excentricidad dentro del ajuste, geometría de la placa estimada, pesos por σ de detección,
  tratamiento de atípicos sin descartar vistas y covarianza completa. La escala se conserva como un factor común explícito,
  para poder aplicarle la referencia de la máquina.

#### [ ] T-11 · Selección del modelo de distorsión **[calibración]**
- **Depende de:** T-10.
- **Se pide:** comparar al menos sin distorsión, `k1`, `k1 k2`, `k1 k2 p1 p2` y los cinco coeficientes, con un criterio de
  información y con validación cruzada por vistas. Con la distorsión nominal de la óptica (≈ 0,01 %, unos 0,2 px en el
  borde), los cinco pueden sobrar.
- Un modelo reducido se exporta con ceros en los coeficientes no usados, y así consta en la covarianza.

#### [ ] T-12 · Exportación y versión publicada **[calibración]**
- **Depende de:** T-10, T-11. **Se pide:** las claves de DE-7 y una versión publicada con su huella.

#### [ ] T-13 · Aceptación de la versión entregada (aquí)
- **Cubre:** C-2 a C-4 · **Depende de:** T-08, T-12. Se puede hacer por partes, con cada entrega.
- **Aceptación:** campañas E-18 (detector) y E-19 (ajuste) con la versión publicada; C-3 en sintéticas y C-4 cumplidas. Un
  fallo se devuelve a richelieu_calibration con el conjunto que lo reproduce; no se corrige aquí.

### Bloque E — Extrínsecos con speckle (C-8)

#### [x] T-14 · Correspondencias izquierda-derecha: viabilidad
- **Cubre:** C-8 · **Depende de:** T-04.
- **Ficheros:** `validacion/correspondencias_estereo.py`; generador de speckle sobre una superficie vista por dos cámaras.
- **Aceptación:** con `dic2d.correlate` de orden 2 y semillas automáticas, a 25°, en sintéticas: ≥ 95 % de POI válidos y
  sesgo del residuo epipolar ≤ 0,01 px (p). En los pares reales B1, porcentaje de válidos y mapa del residuo (información).
- **Si no se cumple:** se avisa; el emparejamiento pasa a la etapa 4 y C-8 se revisa con el usuario.
- **Hecho (25-12-2026):** cumplido con los criterios sin cambios y `correlate` tal cual. Para la T-15 se recomienda el
  orden 1, que da la mitad de ruido en el residuo epipolar (D-079).

#### [x] T-15 · Corrección de extrínsecos
- **Cubre:** C-8 · **Depende de:** T-05, T-14.
- **Ficheros:** `stereo/extrinsics.py`, `test_extrinsics.py` y campaña E-20.
- **Contenido:** minimiza el residuo epipolar en 5 grados de libertad con la información previa de DE-6. Da la corrección, su
  covarianza, el residuo antes y después y el aumento de incertidumbre de la escala.
- **Aceptación:** la parte sintética de C-8, a campo lleno y en una probeta de 40 × 240 mm (A-5). Sin perturbación, no
  introduce una corrección significativa. Con datos insuficientes devuelve los extrínsecos originales y lo dice.
- **Aviso (T-04, D-074):** el residuo epipolar casi no ve el giro alrededor del eje vertical (0,1 mrad deja 0,003 px de
  media). El límite de residuo de C-8 no basta para darlo por corregido: hay que comprobar el de escala (≤ 20 ppm) y
  comparar el giro con la verdad.
- **Hecho (25-12-2026):** la parte sintética de C-8 se cumple a campo lleno. En la franja, un par de imágenes no basta y la
  función lo dice; con cuatro pares suele bastar (D-080). **Para la T-16 y la T-19:** tomar varios pares estáticos por estado.

### Bloque F — Ensayo real (C-5 a C-9)

#### [ ] T-16 · Sesión en el centro de mecanizado **[usuario]**
- **Cubre:** C-5 a C-9 · **Depende de:** T-02 (U suficiente), T-03 y T-13 superada. T-15 recomendada.
- **Todo en una sesión, sin tocar cámaras, ópticas ni base entre los pasos 1 y 7:**
  1. Calentamiento de las cámaras y 20 pares estáticos.
  2. ≥ 5 calibraciones independientes de ≥ 25 vistas cada una, recolocando la placa.
  3. Desplazamientos con la placa o un target fijo a la mesa: X, Y, diagonal y Z, a tres profundidades, con esperas, varias
     imágenes por posición y retornos al origen. LVDT en los tramos cortos.
  4. Opcional: la distancia 13-14 de la cruz, con su temperatura.
  5. Speckle estático (hoja o probeta) a campo lleno y en una franja estrecha.
  6. Repetición de las estáticas y de una calibración.
  7. Cierre de la comprobación de estabilidad.
  8. Movimiento provocado de una cámara, speckle y recalibración completa.
- **Registro:** temperatura de la máquina, la placa y la sala al principio y al final de cada bloque; humedad; posiciones
  programadas; fecha y hora.
- **Aceptación:** inventario con huellas, 0 píxeles saturados en la placa y ficha completa.

#### [ ] T-17 · Calibración real y repetibilidad
- **Cubre:** C-3 (parte real), C-5, C-6 · **Depende de:** T-16 · **Campaña:** E-21.
- **Aceptación:** C-5 y C-6. Se informan también la geometría estimada de la placa y su acuerdo entre calibraciones, los
  mapas de residuos y el modelo elegido.

#### [ ] T-18 · Verificación de la escala
- **Cubre:** C-7 · **Depende de:** T-02, T-17 · **Ficheros:** `validacion/escala.py`, con sus tests · **Campaña:** E-22.
- **Reparto escrito antes de medir:** qué desplazamientos fijan la escala y cuáles la verifican. No comparten posiciones.
- **Aceptación:** C-7, con el error frente a la longitud, el eje y la profundidad. El error común de la máquina entra entero
  en U, porque afecta igual a los dos subconjuntos. Aparte, el acuerdo con el LVDT y con la cruz.

#### [ ] T-19 · Extrínsecos y estabilidad reales
- **Cubre:** C-8, C-9 · **Depende de:** T-15, T-17 · **Campaña:** E-23.
- **Aceptación:** la parte real de C-8 y C-9. El umbral de estabilidad se escribe antes de abrir los datos.

#### [ ] T-20 · Presupuesto de incertidumbre e informe
- **Cubre:** C-6, C-7, C-10 · **Depende de:** T-17 a T-19.
- **Ficheros:** `docs/validacion_etapa3.md` (se crea con la primera campaña).
- **Aceptación:** contribuciones de la detección, la placa, el modelo, la escala, la temperatura y la repetibilidad a una
  longitud de 250 mm y a un punto 3D, con lo que hereda la etapa 4. Informe de la calibración archivado (R-C6).

### Bloque G — Cierre

#### [ ] T-21 · Documentación, versión y cierre
- **Cubre:** C-10 · **Depende de:** todas.
- **Contenido:** como la T-28 de la etapa 2: Plan de desarrollo, `api.md`, `convenciones.md`, `formato_proyecto.md`,
  `decisiones.md`, `CLAUDE.md`, README, `retomar.md` y este documento; línea base de la etapa; versión 0.4.0 en los tres
  sitios y etiqueta.
- **Aceptación:** C-1 a C-10 con evidencia en §10, CI en verde y diff revisado por el usuario.

## 7. Orden recomendado

```
T-01, T-02, T-03 (T-02 decide si C-7 es alcanzable)
T-04 → T-05 ; T-01 → T-06 ; T-04, T-06 → T-07 → T-08 (con T-05)
T-01 → T-09 → T-10 → T-11 → T-12   [calibración, en paralelo]
T-08, T-12 → T-13
T-04 → T-14 → T-15 (con T-05)      [no espera a la calibración]
T-02, T-03, T-13 → T-16 → T-17 → T-18, T-19 → T-20 → T-21
```

- **Camino crítico:** T-09 a T-12, en el otro repositorio, y la sesión T-16.
- **La sesión en la máquina no se hace** hasta que la T-02 dé una cifra suficiente y la T-13 esté superada: repetirla cuesta
  más que esperar.
- La T-08 ha confirmado para la T-16 la inclinación máxima de la placa, ±30° (A-3, D-078).

## 8. Riesgos y fuera de alcance

| Riesgo | Respuesta |
| --- | --- |
| La máquina no alcanza U ≤ 8 µm | Salidas de A-2. Sin longitud trazable, la etapa no se cierra |
| Retraso en richelieu_calibration | Los bloques B, C y E avanzan; con los conjuntos de la T-08 se acepta cada entrega por separado |
| Vibraciones o deriva térmica en el taller | Esperas, varias imágenes por posición, estáticas intercaladas y retornos al origen |
| La placa impresa no es estable (humedad, pegado, temperatura) | Condiciones anotadas y geometría comparada entre calibraciones |
| ~~`correlate` no empareja izquierda y derecha a 25°~~ | Descartado en la T-14 con sintéticas (D-079); con imágenes reales, comprobado a ≈ 21° |
| El error común de la máquina afecta igual a la escala y a su verificación | Entra entero en U; LVDT y cruz como contraste |
| Reflejos en la placa inclinada | Se ven en la toma de prueba (T-03); se cambia la luz antes de la sesión |

**Fuera de alcance:**
- Correlación estéreo completa, triangulación en C++ y propagación de la incertidumbre a cada punto (etapa 4). La
  triangulación en NumPy de la T-04 es la referencia.
- Imágenes TIFF externas en el `.rdic.h5` (el resto de P-5) y marco de la probeta (P-3, etapa 5).
- Compra de la placa y de la barra certificadas (P-8), salvo que las exija A-2.
- Interfaz gráfica, y cualquier cambio en richelieu_calibration o richelieu_estimation hecho desde este repositorio.

## 9. Reglas para la ejecución con Claude Code

- Valen las de `plan_etapa2.md` §9 y el flujo de `retomar.md` §4.
- Empezar por la tarea y sus avisos, en modo Plan. En cada test importante, introducir un error a propósito.
- Primero el commit del código y después la campaña, con el árbol limpio. Salidas en `salida/`, resumen en
  `docs/validacion_etapa3.md`.
- **El repositorio es público (D-061):** ni números de serie, ni nombres, ni empresa, ni rutas personales, tampoco en los
  inventarios ni en los metadatos copiados de un certificado.
- Lo que se necesite de richelieu_calibration se pide en `requisitos_calibracion.md`; no se edita desde aquí.
- Decir siempre qué se ha probado y qué no, y separar lo medido de lo supuesto.

## 10. Registro de ejecución

| Fecha | Tarea | Resultado y evidencia |
| --- | --- | --- |
| 23-12-2026 | — | Plan aprobado por el usuario, con DE-1 a DE-9. Sin código y sin entradas nuevas en `decisiones.md` (T-01) |
| 23-12-2026 | T-01 | D-067 a D-073 y `requisitos_calibracion.md`; `api.md` §5, `convenciones.md` §2.4 y Etapa 0 al día. P-2 resuelto, P-11 y P-5 acotados, D-020 vigente. Comprobado: las 357 coordenadas y las tres marcas coinciden con el SVG; el orden de los 24 parámetros, con el código de la calibración (`4dbd5be`); las 13 claves nuevas tienen forma, tipo, unidad y comportamiento si faltan. Simulado con el ajuste actual que basta escalar el bloque de `T` (D-071). Solo documentación: el formato 2 no existe todavía en ningún repositorio |
| 23-12-2026 | T-04 | `stereo/geometry.py` y 76 tests. Montaje de las DMK y focal corta con distorsión fuerte (el peor de los dos): proyección = `cv2.projectPoints` a 2,3e-12 px; ida y vuelta de la distorsión, 9e-13 px en toda la imagen; triangulación sin ruido, 5e-13 mm; derivadas frente a diferencias finitas, 1e-8 relativo, y sensibilidades de la triangulación, 5e-8; dispersión / covarianza propagada, 0,991–1,007 con 20 000 realizaciones; residuo epipolar sin ruido, 5e-13 px. A 0,02 px, un punto en el centro del campo tiene u = 1,6, 1,1 y 5,1 µm en X, Y y Z (formal, solo ruido). 17 errores introducidos a propósito, todos detectados. Batería completa en Windows: 924 pasan, 0 omitidos; `ruff` sin avisos |
| 23-12-2026 | T-06 | `stereo/pattern.py`, SVG de producción en `docs/patron/` y 27 tests. Los 357 centros y diámetros coinciden con el SVG; pose recuperada con error de giro ≤ 2,3e-11 rad en 10 vistas; la numeración reflejada se rechaza y la correcta se acepta en 1000 poses de hasta 80° con la placa cortada (D-075). `cornerSubPix` (OpenCV 5.1.0 y, con las mismas cifras, la 5.0.0 del entorno de la calibración): sesgo + 2u ≤ 0,0029 px sin ruido y ≤ 0,0033 px con 20 DN; σ por esquina, 0,017 px; con otro origen, 0,50 px. 14 errores introducidos a propósito, todos detectados. Batería completa en Windows: 951 pasan, 0 omitidos; `ruff` sin avisos. De C-2 falta el detector de círculos (T-13) |
| 23-12-2026 | T-05 | `stereo/calibration.py`, formato `.rdic.h5` 0.3 y 164 tests. Cada comprobación del contrato se provoca por separado. Covarianza sintética de 24 parámetros (σ de 4e-6 a 0,2): se acepta (autovalor mínimo de la correlación, 2,0e-6) y se rechaza con un solo término un 20 % mayor (−0,086). Ida y vuelta bit a bit por el proyecto; fórmula de `λ` frente a 200 000 muestras, dentro de ± 2 % en σ y ± 0,02 en correlación. Fichero real de formato 1 (2.4.1, tablero, 2448 × 2048 px): se lee con aviso y la proyección coincide con `cv2.projectPoints` a 9,1e-13 px; el real de la 2.3.0, sin versión, se rechaza. 26 errores introducidos a propósito, todos detectados. Batería completa en Windows: 1115 pasan, 0 omitidos; `ruff` sin avisos. C-1 cubierto, salvo un formato 2 real (T-13). **No basta con la CI para los ficheros reales:** están en `datasets/calibracion/`, fuera de git |
| 24-12-2026 | T-07 | `synthetic/plate.py`, campaña E-17 y 31 tests (D-077). E-17 con las dos cámaras, 0, ±15 y ±30°, 900, 1000 y 1100 mm y distorsión nula y de cinco coeficientes (60 vistas): error frente al centroide analítico, ≤ 5,3e-6 px en los 357 círculos; frente a la malla, en cuatro círculos por vista, 6,7e-4, 7,4e-5 y 1,4e-5 px con 3, 9 y 27 subpíxeles por lado (límite, 0,002 px). Excentricidad, hasta 0,071 px; el desenfoque que varía dentro del círculo lo mueve hasta 0,0076 px, y por eso se incluye. 4504 × 4504 px con ruido: ≈ 4 s por imagen y pico de 371 MB por par (límite, 500 MB). Mismos bits en otro proceso y con 1, 2 y 8 hilos; niveles y ruido dentro de ± 2 %; la verdad sobrevive al JSON y repite la imagen. 31 errores introducidos a propósito, todos detectados. Batería completa en Windows: 1146 pasan, 0 omitidos; `ruff` sin avisos. **Corregido de la T-05:** en el montaje sintético de `test_calibration_io.py` la cámara 2 miraba hacia fuera (signo del giro); solo afectaba a los datos del test. Sin comprobar: el generador frente a una imagen real de la placa (T-03) |
| 25-12-2026 | T-08 | `validacion/aceptacion_calibracion.py`, su inventario y 30 tests (D-078). Cuatro conjuntos de 25 pares de 4504 × 4504 px (200 TIFF, ≈ 5 GB, 312 s con 4 procesos) y uno de 50 realizaciones de centros. Releídas todas las huellas (14 s) y regenerados cuatro pares, idénticos. **Evaluador:** con la verdad, 1,2e-9 ppm y error normalizado de 1e-17; `T` + 100 ppm, 100 ppm; placa escalada y `T` no, detectado; medio píxel, solo por el error normalizado; tres numeraciones equivocadas, identificadas. Con un ajuste lineal de referencia, 50 realizaciones suman 1180, en [1106; 1298], y el error de longitud máximo es de 10,9 ppm; con σ un 10 % optimista o pesimista, rechazado. Doce errores puestos a propósito en el código: once detectados a la primera y el otro, la escala en la covarianza de `T`, con un test nuevo. 1176 tests, 0 omitidos; `ruff` sin avisos. **Sin probar:** con una calibración de richelieu_calibration, que aún no exporta el formato 2 |
| 25-12-2026 | T-14 | `synthetic/surface.py` (`SurfaceView`), `validacion/correspondencias_estereo.py` y 49 tests (D-079). **Sintéticas** a 25° (diez superficies, planas de 0 a 45°, cilindros de 100 mm de radio y esfera de 150 mm, en el centro y en la esquina; 58 869 POI con orden 2): 100 % de POI válidos en los 20 casos (límite, 95 %) y sesgo del residuo epipolar ≤ 0,0006 px, 0,0021 px con 2u (límite, 0,01 px). Con orden 1, también 100 %, la mitad de ruido y hasta 0,016 px de sesgo a lo largo de la línea epipolar en las curvas. A 52° empareja; a 60° no encuentra semilla. Error propio del generador, 3e-12 px. **B1** (pares 0, 12 y 24; información): 6853 de 6853 POI válidos, ZNCC mediana 0,998, disparidad de 104 a 167 px, 13 s por par; posición relativa ajustada con intrínsecos nominales, 21,2°. Mapa del residuo del par 0 (px; zonas 1 a 3 de arriba abajo, cinco columnas de izquierda a derecha): 0,000, −0,004, 0,005, 0,001, −0,010; −0,003, 0,001, 0,004, 0,002, 0,006; 0,008, 0,002, −0,011, −0,010, 0,012. Se repite en los otros dos pares a ≤ 0,0025 px. 20 errores introducidos a propósito: 18 detectados a la primera y los otros dos (superficie detrás de la cámara y origen de la segunda ventana), con casos nuevos. 1225 tests, 0 omitidos; `ruff` sin avisos. **Sin probar:** desenfoque, brillos, luz distinta entre cámaras y pares reales a 25° |
| 25-12-2026 | T-15 | `stereo/extrinsics.py` (`correct_extrinsics`), campaña E-20 (`validacion/correccion_extrinsecos.py`) y 32 tests (D-080). **Campo lleno**, 1300 repeticiones con giros de 0, 0,1, 0,25 y 0,5 mrad por cámara y una calibración errónea al azar en cada una: residuo epipolar medio ≤ 0,0022 px (límite, 0,01), incertidumbre añadida a la escala ≤ 11,0 ppm (límite, 20) y error real de 8,8 ppm (RMS del peor de cada repetición; máximo, 35), frente a una mediana de 930 ppm sin corregir con 0,5 mrad. Falsas alarmas, 4,5 % de 400. Con un 3 % de puntos malos o con sesgo local, igual. **Franja de 40 × 240 mm:** con un par añadiría 33 ppm y no se aplica nunca; con cuatro, 18 ppm y se aplica en el 90 %. **Con imágenes** y `correlate` de orden 1: campo lleno, 487 → 1,9 ppm; franja, no se aplica con un par y 1834 → 1,7 ppm con cuatro. Error²/u²: 0,91 ± 0,07; se juzga con una tolerancia de 0,8 a 1,2, y no con el intervalo de 2u previsto, que no se cumplía por 0,02 (D-080). **No lo ve:** 10 µm más de base (24 ppm) y medio píxel en el punto principal (72 ppm tras corregir). 41 errores introducidos a propósito, todos detectados; ocho, después de añadir casos. 1257 tests, 0 omitidos; `ruff` sin avisos. **Sin probar:** con una covarianza de richelieu_calibration y con imágenes reales (T-19) |

## Anexo A — Campañas de validación

| ID | Qué mide | Datos | Criterio | Tarea |
| --- | --- | --- | --- | --- |
| E-17 | Error del generador de la placa | Render frente al centroide analítico y a mallas de 3, 9 y 27 subpíxeles | ≤ 0,002 px | T-07 |
| E-18 | Detector de círculos | Sintéticas: 0 a ±30°, tres profundidades, placa cortada, ruido de D-065 | C-3 | T-13 |
| E-19 | Ajuste y covarianza | Conjuntos de la T-08 (`validacion/aceptacion_calibracion.py evaluar`); ≥ 50 realizaciones | C-4 | T-13 |
| E-20 | Corrección de extrínsecos | Sintéticas con giros de 0 a 0,5 mrad; campo lleno y franja de 40 × 240 mm | C-8 | T-15 |
| E-21 | Calibración real y repetibilidad | ≥ 5 calibraciones de la T-16 | C-5, C-6 | T-17 |
| E-22 | Escala | Desplazamientos de la T-16 | C-7 | T-18 |
| E-23 | Extrínsecos y estabilidad reales | Antes, después y tras el movimiento provocado | C-8, C-9 | T-19 |

## Anexo B — Requisitos de calibración y dónde se cubren

| Requisito | Condición | Tareas |
| --- | --- | --- |
| R-C1, RMS de reproyección ≤ 0,05 px | C-5 | T-17 |
| R-C2, error de longitud ≤ 0,01 % | C-7 | T-02, T-18 |
| R-C3, patrón | C-5, C-6 y DE-3. La placa impresa **no cumple** la especificación de compra (sin certificar); se compensa estimando su geometría y tomando la escala de la máquina | T-10, T-17 |
| R-C4, volumen calibrado | C-5 | T-16, T-17 |
| R-C5, vistas | C-5, con el aviso A-3 | T-08, T-16 |
| R-C6, covarianza e informe | C-4, C-6 | T-10, T-12, T-17, T-20 |
| R-C7, estabilidad | C-9 | T-16, T-19 |
| R-C8, condiciones fijas | C-9 | T-03, T-16 |
