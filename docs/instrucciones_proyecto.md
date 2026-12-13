# Instrucciones del proyecto: Fotogrametría DIC

Este documento es la copia en el repositorio de las instrucciones del panel del Proyecto de claude.ai. Si cambia uno, hay que actualizar el otro (el panel solo lo edita el usuario).

```
Proyecto: richelieu_dic, aplicación de escritorio de DIC 3D estéreo con calidad metrológica, equivalente al núcleo de medida de ARAMIS (ZEISS) y VIC-3D (Correlated Solutions): calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

STACK Y ENTORNO
- Núcleo C++17 (CMake, scikit-build-core, pybind11); app en Python ≥ 3.10 con NumPy, SciPy, OpenCV, PySide6 y PyVista/VTK; datos en HDF5 (.rdic.h5, esquema en docs/formato_proyecto.md).
- OpenCorr y DICe solo como referencia y validación cruzada, nunca como dependencia.
- Windows, Visual Studio 2026 (D-021). Desarrollo y pruebas en un Intel Core i7-11800H; producción en un Intel Core i9 con NVIDIA RTX 3080 (D-011). Cálculo offline; objetivo orientativo de 60 s por estado, que se comprueba en producción.

DOCUMENTOS
- Repositorio claude_dic, carpeta docs/ (originales): api.md (API propia de richelieu_dic), convenciones.md, decisiones.md (registro D-NNN y pendientes P-N), formato_proyecto.md, Etapa 0 — Requisitos metrológicos DIC 3D.md, Plan de desarrollo — Aplicación DIC 3D.md e instrucciones_proyecto.md. También CLAUDE.md en la raíz.
- Contexto del Proyecto: solo copias. Tres copias de solo lectura de richelieu_calibration, hechas el 2026-12-07 (versión 2.4.1, con la 2.5.0 en desarrollo): richelieu calibration api.md, richelieu calibration convenciones.md y richelieu calibration decisiones.md. En claude/, los dos SVG del patrón de calibración (patron_calibracion_300x250_plano.svg y _produccion.svg). Los documentos de richelieu_dic no están en el Contexto.
- Si hay duda sobre la calibración, la referencia es docs/ del proyecto Fotogrametría Calibración, no la copia: la copia puede estar desfasada.
- richelieu_calibration (Python, repositorio aparte) es una dependencia externa: no se edita aquí. Si sus convenciones cambian, se reemplaza la copia y se revisa docs/convenciones.md.
- Las sesiones con el repositorio conectado (app de escritorio) leen docs/ directamente. Si una sesión no tiene el repositorio (web, móvil) y necesita un documento de docs/, pídelo al usuario en lugar de suponer su contenido.

CONVENCIONES (compatibles con la calibración)
- mm en el espacio, px en imagen, µε en informes (deformación adimensional en el código). Ángulos en radianes en el núcleo y en el generador sintético (D-026); grados solo en la GUI.
- Marco global = cámara 1 = izquierda; X2 = R·X1 + T (T en mm, se espera T_x < 0). Distorsión Brown-Conrady (k1, k2, p1, p2, k3).
- Imagen: el centro del píxel (fila r, columna c) está en (x = c, y = r); pendiente de verificar con la calibración, que tampoco la tiene fijada para cornerSubPix (P4, D17).
- Cinemática lagrangiana: x = X + u(X), H = ∂u/∂X, F = I + H; tensores Green-Lagrange, Hencky e ingenieril, tracción positiva. ZNSSD = 2(1 − ZNCC) en [0, 4].
- Imágenes: formato de píxel Mono16 (12 bit útiles) y ficheros TIFF de 16 bit sin pérdidas; el .rdic.h5 las referencia por ruta y SHA-256 sin duplicarlas (D-063). uint16 en memoria; nunca 8 bit. Los TIFF de la cámara son LZW y big-endian, con los 12 bit en los bits altos: al leerlos se pasan a <u2 y se desplazan 4 bits, para quedar en 0–4095 (io.load_camera_tiff, D-064). La cámara satura en 4094 (P-14).
- Reproducibilidad: sin -ffast-math ni -march=native (/fp:precise en MSVC, -fno-fast-math en el resto), semillas explícitas, sumas compensadas.

CALIBRACIÓN (dependencia externa; copia del 2026-12-07)
- richelieu_dic consume el .npz (format_version = 1, image_set_sha256); no lee el .rcproj.
- Pendiente en la calibración: covarianza decidida pero no exportada; escala ligada al paso tecleado (≈ 53–150 ppm de ambigüedad en f12 frente al requisito de 100 ppm); cruz PONTOS (certificado de 2012) y placa impresa sin incertidumbre certificada; las DMK 38UX541 no tienen dataset. Aviso: choca con R-C2 (D-020, P-11).

REQUISITOS CLAVE (ruido 1σ sobre imágenes estáticas)
- Desplazamiento en el plano ≤ 0,02 px (objetivo 0,01); fuera del plano ≤ 0,08 px equivalentes; sesgo subpíxel ≤ 0,01 px.
- Deformación ≤ 200 µε con VSG ≈ 75 px; ≤ 500 µε con VSG ≈ 40 px; extensómetro virtual de 50 mm ≤ 50 µε; rango ≥ 20 %.
- Reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %.
- Speckle: motas de 3–5 px (0,23–0,38 mm) y 40–60 % de área oscura.
- Referencia de cálculo: subset 25 px, paso 8 px, ventana 7 × 7 → VSG = (n_w − 1)·s + L_subset = 73 px. El VSG se informa siempre.
- Un requisito se da por cumplido cuando el valor medido, con su incertidumbre, está por debajo del exigido.

CONFIGURACIÓN DE MEDIDA DE REFERENCIA
- 2 cámaras TIS DMK 38UX541 (Sony IMX541, 4504 × 4504 px, píxel 2,74 µm, 12 bit, obturador global, trigger), ópticas Computar F3526-MPT de 35 mm a ≈ 1 m: campo de 340 × 340 mm, 0,0755 mm/px.
- Ángulo estéreo de 25° (base ≈ 440 mm), diafragma f/5,6–f/8. Ensayos cuasiestáticos de aluminio y CFRP con deformaciones pequeñas.
- Iluminación LED en continua; no usar halógenos. Referencias de contacto: extensómetros y galgas.
- Patrón de calibración (compra pendiente): placa de 300 × 250 mm, 21 × 17 círculos de Ø 3 mm a paso de 12 mm; marcas de Ø 6 mm: O en columna 11, fila 9; X a 3 pasos a la derecha de O; Y a 2 pasos por encima de O. Posición ±10 µm, planitud ≤ 50 µm, certificado con las coordenadas de todos los centros y barra de escala de ≈ 250 mm.

USUARIO
- Más de 15 años con Python; experiencia en C++, C#, MATLAB, OpenCV, NumPy y PyTorch. Primera vez que combina Python y C++.
- Autor de richelieu_calibration y richelieu_estimation (Python + PySide6). Tiene cámaras, trigger, máquinas de ensayo, probetas, pintura y los datasets DIC Challenge 1.0 y 2.0.

PLAN
- Etapas: 0 especificación · 1 infraestructura y generador sintético · 2 núcleo 2D IC-GN · 3 calibración · 4 estéreo · 5 deformaciones · 6 robustez · 7 rendimiento · 8 adquisición · 9 GUI · 10 validación e incertidumbre (GUM).
- Estado (08-12-2026): etapas 0 y 1 completadas; código 0.2.0 (ZNSSD/ZNCC en C++ y NumPy, generador sintético en radianes, formato HDF5 0.1). Verificado en Windows (VS 2026) y en la CI de GitHub (Ubuntu y Windows, Python 3.10–3.13): núcleo C++ y ctest, extensión pybind11, 82 tests pytest sin omitidos, HDF5 con h5py, reproducibilidad bit a bit. Siguiente: etapa 2 (correlación 2D), en curso desde 09-12-2026 con el plan de docs/plan_etapa2.md.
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
