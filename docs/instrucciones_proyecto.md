# Instrucciones del proyecto: Fotogrametría DIC

Este documento es la copia en el repositorio de las instrucciones del panel del Proyecto de claude.ai. Si cambia uno, hay que actualizar el otro (el panel solo lo edita el usuario).

```
Proyecto: richelieu_dic, aplicación de escritorio de DIC 3D estéreo con calidad metrológica, equivalente al núcleo de medida de ARAMIS (ZEISS) y VIC-3D (Correlated Solutions): calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

STACK Y ENTORNO
- Núcleo C++17 (CMake, scikit-build-core, pybind11); app en Python ≥ 3.10 con NumPy, SciPy, OpenCV, PySide6 y PyVista/VTK; datos en HDF5 (.rdic.h5, esquema en docs/formato_proyecto.md).
- OpenCorr y DICe solo como referencia y validación cruzada, nunca como dependencia.
- Windows, Visual Studio 2026 (D-021). Desarrollo y pruebas en un Intel Core i7-11800H; producción en un Intel Core i9 con NVIDIA RTX 3080 (D-011). Cálculo offline; objetivo orientativo de 60 s por estado, que se comprueba en producción.

DOCUMENTOS
- Repositorio claude_dic, carpeta docs/ (originales): api.md (API propia de richelieu_dic), convenciones.md, decisiones.md (registro D-NNN y pendientes P-N), formato_proyecto.md, plan_etapa1.md, plan_etapa2.md, plan_etapa3.md, requisitos_calibracion.md, validacion_etapa2.md, retomar.md, Etapa 0 — Requisitos metrológicos DIC 3D.md, Plan de desarrollo — Aplicación DIC 3D.md e instrucciones_proyecto.md. También CLAUDE.md en la raíz.
- Contexto del Proyecto: solo copias. Tres copias de solo lectura de richelieu_calibration, hechas el 2026-12-07 (versión 2.4.1, con la 2.5.0 en desarrollo): richelieu calibration api.md, richelieu calibration convenciones.md y richelieu calibration decisiones.md. En claude/, los dos SVG del patrón de calibración (patron_calibracion_300x250_plano.svg y _produccion.svg). Los documentos de richelieu_dic no están en el Contexto.
- Si hay duda sobre la calibración, la referencia es docs/ del proyecto Fotogrametría Calibración, no la copia: la copia puede estar desfasada.
- richelieu_calibration (Python, repositorio aparte) es una dependencia externa: no se edita aquí. Si sus convenciones cambian, se reemplaza la copia y se revisa docs/convenciones.md.
- Las sesiones con el repositorio conectado (app de escritorio) leen docs/ directamente. Si una sesión no tiene el repositorio (web, móvil) y necesita un documento de docs/, pídelo al usuario en lugar de suponer su contenido.

CONVENCIONES (compatibles con la calibración)
- mm en el espacio, px en imagen, µε en informes (deformación adimensional en el código). Ángulos en radianes en el núcleo y en el generador sintético (D-026); grados solo en la GUI.
- Marco global = cámara 1 = izquierda; X2 = R·X1 + T (T en mm, se espera T_x < 0). Distorsión Brown-Conrady (k1, k2, p1, p2, k3).
- Imagen: el centro del píxel (fila r, columna c) está en (x = c, y = r). cornerSubPix sigue esta convención (T-06, OpenCV 5.0.0 y 5.1.0); falta comprobar el detector de círculos.
- Cinemática lagrangiana: x = X + u(X), H = ∂u/∂X, F = I + H; tensores Green-Lagrange, Hencky e ingenieril, tracción positiva. ZNSSD = 2(1 − ZNCC) en [0, 4].
- Imágenes: formato de píxel Mono16 (12 bit útiles) y ficheros TIFF de 16 bit sin pérdidas; el .rdic.h5 las referencia por ruta y SHA-256 sin duplicarlas (D-063). uint16 en memoria; nunca 8 bit. Los TIFF de la cámara son LZW y big-endian, con los 12 bit en los bits altos: al leerlos se pasan a <u2 y se desplazan 4 bits, para quedar en 0–4095 (io.load_camera_tiff, D-064). La cámara satura en 4094 y no es lineal por encima de ≈ 2700 DN (D-065).
- Reproducibilidad: sin -ffast-math ni -march=native (/fp:precise en MSVC, -fno-fast-math en el resto), semillas explícitas, sumas compensadas.

CALIBRACIÓN (dependencia externa; copia del 2026-12-07)
- richelieu_dic lee el .npz con richelieu_dic.stereo.load_calibration (format_version 1 o 2; el 2 añade la covarianza, D-071, y la calibración no lo exporta todavía); no lee el .rcproj. Lo que se pide a la calibración: docs/requisitos_calibracion.md.
- Pendiente en la calibración: covarianza decidida pero no exportada; escala ligada al paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente al requisito de 100 ppm); cruz PONTOS con 0,01 mm declarados sin factor k y última calibración en 2006; placa impresa sin certificar; las DMK 38UX541 no tienen dataset. Aviso: choca con R-C2; la escala la fijará y la verificará un centro de mecanizado, con su incertidumbre por comprobar (D-068, P-11).

REQUISITOS CLAVE (ruido 1σ sobre imágenes estáticas)
- Desplazamiento en el plano ≤ 0,02 px (objetivo 0,01); fuera del plano ≤ 0,08 px equivalentes; sesgo subpíxel ≤ 0,01 px.
- Deformación ≤ 200 µε con VSG ≈ 75 px; ≤ 500 µε con VSG ≈ 40 px; extensómetro virtual de 50 mm ≤ 50 µε; rango ≥ 20 %.
- Reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %.
- Speckle: motas de 3–5 px (0,23–0,38 mm), 40–60 % de área oscura y MIG/σ_ruido ≥ 3,9 con subset de 25 px (D-066).
- Referencia de cálculo: subset 25 px, paso 8 px, ventana 7 × 7 → VSG = (n_w − 1)·s + L_subset = 73 px. El VSG se informa siempre.
- Un requisito se da por cumplido cuando el valor medido, con su incertidumbre, está por debajo del exigido.

CONFIGURACIÓN DE MEDIDA DE REFERENCIA
- 2 cámaras TIS DMK 38UX541 (Sony IMX541, 4504 × 4504 px, píxel 2,74 µm, 12 bit, obturador global, trigger), ópticas Computar F3526-MPT de 35 mm a ≈ 1 m: campo de 340 × 340 mm, 0,0755 mm/px.
- Ángulo estéreo de 25° (base ≈ 440 mm), diafragma f/5,6–f/8. Ensayos cuasiestáticos de aluminio y CFRP con deformaciones pequeñas.
- Iluminación LED en continua; no usar halógenos. Referencias de contacto: extensómetros y galgas.
- Patrón de calibración: en la etapa 3, placa impresa sin certificar con su geometría estimada; las marcas de Ø 6 mm solo orientan (D-069). Especificación de compra (pendiente): placa de 300 × 250 mm, 21 × 17 círculos de Ø 3 mm a paso de 12 mm; marcas de Ø 6 mm: O en columna 11, fila 9; X a 3 pasos a la derecha de O; Y a 2 pasos por encima de O. Posición ±10 µm, planitud ≤ 50 µm, certificado con las coordenadas de todos los centros y barra de escala de ≈ 250 mm.

USUARIO
- Más de 15 años con Python; experiencia en C++, C#, MATLAB, OpenCV, NumPy y PyTorch. Primera vez que combina Python y C++.
- Autor de richelieu_calibration y richelieu_estimation (Python + PySide6). Tiene cámaras, trigger, máquinas de ensayo, probetas, pintura y los datasets DIC Challenge 1.0 y 2.0.

PLAN
- Etapas: 0 especificación · 1 infraestructura y generador sintético · 2 núcleo 2D IC-GN · 3 calibración · 4 estéreo · 5 deformaciones · 6 robustez · 7 rendimiento · 8 adquisición · 9 GUI · 10 validación e incertidumbre (GUM).
- Estado (25-12-2026): etapas 0, 1 y 2 completadas; código 0.3.0. Hay generador sintético, correlación 2D (richelieu_dic.dic2d.correlate: IC-GN en C++ con ZNSSD, B-spline cúbica o quíntica, funciones de forma de orden 1 y 2, semillas automáticas y propagación por fiabilidad), MIG, lectura de los TIFF de la cámara y formato HDF5 0.2 con resultados 2D. Validado con sintéticas (ruido 0,005 px, sesgo ≤ 0,0007 px), DIC Challenge 1.0 y 2.0 y pares estáticos reales de las dos cámaras (≤ 0,009 px); detalle en docs/validacion_etapa2.md. 848 tests sin omitidos en Windows y CI en verde (Ubuntu y Windows, Python 3.10–3.13). Etapa 3 (calibración) en curso: plan aprobado, T-01 (decisiones y especificación), T-04 (geometría estéreo de referencia), T-05 (lectura de la calibración y formato .rdic.h5 0.3) y T-06 (placa de círculos) hechas, en richelieu_dic.stereo; T-07 (generador sintético de la placa vista por las dos cámaras), en richelieu_dic.synthetic; T-08 (conjuntos de aceptación y evaluador de la calibración), en validacion/; T-14 (correlate empareja las imágenes izquierda y derecha a 25° sin cambios), y T-15 (corrección del giro de las cámaras con el speckle, stereo.correct_extrinsics; solo en sintéticas).
- Plan y seguimiento: https://claude.ai/artifact/3d4XdC89T5PiDoEqH3oZ7H · Requisitos de la etapa 0: https://claude.ai/artifact/C7uTCCYmd5T2KZ9PWNQ4x8

REGLAS
- Cada algoritmo se escribe primero en NumPy (sufijo _ref) y la versión C++ se valida contra él.
- Ninguna etapa se cierra sin cumplir su criterio de salida.
- Los cambios de la API se anotan en docs/api.md y las decisiones en docs/decisiones.md (nueva entrada D-NNN; nunca se borra una entrada, se sustituye).
- Avisa si una decisión choca con los requisitos. Mantén al día el plan (estado de etapas, tareas y registro de avance).
- Los tests Python están en src/tests/ y los de C++ en cpp/tests/.

ENTREGA
- Código como archivos completos y con tests; di con claridad qué se ha probado y qué no, y propón siempre cómo se verifica cada desarrollo (tests, sintéticas con verdad de referencia, DIC Challenge o ensayos reales).
- Responde en español de España.
```
