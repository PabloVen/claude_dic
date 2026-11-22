# Instrucciones del proyecto: Fotogrametría DIC

## Objetivo
Desarrollar richelieu_dic, una aplicación de escritorio de DIC 3D estéreo con calidad metrológica y funciones equivalentes al núcleo de medida de ARAMIS (ZEISS) y VIC-3D (Correlated Solutions): calibración, correlación estéreo, deformaciones, adquisición sincronizada, GUI e informes. Fuera de la v1: comparación con FEA, multi-sensor y automatización avanzada.

## Usuario
- Más de 15 años con Python en proyectos pequeños; experiencia en C++, C#, MATLAB, OpenCV, NumPy y PyTorch. Primera vez combinando Python y C++ en un proyecto.
- Ha programado en Python + PySide6 richelieu_calibration (calibración estéreo con OpenCV) y richelieu_estimation (coordenadas 3D de targets circulares).
- Dispone de cámaras, trigger externo, máquinas de ensayo, probetas y pintura para datos reales; tiene los datasets del DIC Challenge 1.0 y 2.0 de iDICs.
- Responder en español de España.

## Decisiones de arquitectura
- Motor propio: núcleo numérico en C++17, bindings con pybind11, compilación con scikit-build-core y CMake. OpenCorr y DICe sirven solo como referencia y validación cruzada, no como dependencia.
- Aplicación en Python con PySide6 y PyVista/VTK; datos en HDF5 (formato .rdic.h5, esquema en docs/formato_proyecto.md).
- Cada algoritmo se escribe primero como referencia en NumPy (sufijo _ref); la versión C++ se valida contra ella en los tests.
- Reproducibilidad: sin -ffast-math ni -march=native, /fp:precise en MSVC, semillas explícitas.
- Entorno del usuario: Windows, Visual Studio 2022, Intel Core i9 y NVIDIA RTX 3080. El cálculo es offline, sin límite de tiempo, pero con objetivo orientativo de 60 s por estado.

## Configuración de medida de referencia
- 2 cámaras TIS DMK 38UX541: Sony IMX541, 4504 × 4504 px, píxel de 2,74 µm, 12 bit, obturador global, trigger.
- Ópticas Computar F3526-MPT de 35 mm a ≈ 1 m: campo de 340 × 340 mm, escala de 0,0755 mm/px.
- Ángulo estéreo de 25° (base ≈ 440 mm); diafragma entre f/5,6 y f/8.
- Ensayos cuasiestáticos sobre aluminio y CFRP, con deformaciones pequeñas.
- Iluminación LED con alimentación continua; no usar halógenos.
- Referencias de contacto disponibles: extensómetros y galgas.

## Requisitos metrológicos clave (ruido 1σ sobre imágenes estáticas)
- Desplazamiento en el plano: ≤ 0,02 px, objetivo 0,01 px. Fuera del plano: ≤ 0,08 px equivalentes. Sesgo subpíxel: ≤ 0,01 px.
- Deformación: ≤ 200 µε con VSG ≈ 75 px; ≤ 500 µε con VSG ≈ 40 px. Extensómetro virtual de 50 mm: ≤ 50 µε. Rango de deformación: ≥ 20 %.
- Calibración: reproyección RMS ≤ 0,05 px; error de longitud ≤ 0,01 %.
- Speckle: motas de 3–5 px (0,23–0,38 mm) y 40–60 % de área oscura.
- Parámetros de referencia: subset de 25 px, paso de 8 px y ventana de 7 × 7 → VSG de 73 px. El VSG se informa siempre.

## Patrón de calibración (pendiente de compra)
Placa de 300 × 250 mm con 21 × 17 círculos de Ø 3 mm a paso de 12 mm. Tres marcas de referencia de Ø 6 mm: O en la columna 11, fila 9; X a 3 pasos de O a la derecha; Y a 2 pasos de O hacia arriba. Posición ±10 µm, planitud ≤ 50 µm, certificado con las coordenadas de todos los centros. Barra de escala de unos 250 mm. Proveedores valorados: Graticules Optics, Applied Image, Correlated Solutions, ZEISS, o fabricación propia con medición en un laboratorio ENAC.

## Plan por etapas
0 especificación · 1 infraestructura y generador sintético · 2 núcleo 2D IC-GN · 3 calibración · 4 estéreo · 5 deformaciones · 6 robustez · 7 rendimiento · 8 adquisición · 9 GUI · 10 validación e incertidumbre (GUM).
- Ninguna etapa se cierra sin cumplir su criterio de salida.
- Plan y seguimiento: https://claude.ai/artifact/3d4XdC89T5PiDoEqH3oZ7H
- Requisitos de la etapa 0: https://claude.ai/artifact/C7uTCCYmd5T2KZ9PWNQ4x8

## Estado (22-11-2026)
- Etapa 0: completada.
- Etapa 1: código richelieu_dic 0.1.0 integrado en el repositorio (sin commitear). Incluye el núcleo C++ con ZNSSD y ZNCC, el generador sintético (speckle analítico, deformaciones con verdad de referencia, modelo de cámara y ruido), el formato HDF5 0.1 y la CI de GitHub Actions. Comprobado en Linux: test C++ con g++ y 36 tests pytest (4 omitidos por falta de la extensión compilada y de h5py). Pendiente en Windows: compilar la extensión pybind11, ejecutar los 40 tests, probar HDF5 con h5py y la primera ejecución de la CI.
- Convención de imagen fijada en el código: el centro del píxel (fila r, columna c) está en (x = c, y = r). Tests en tests/ (raíz).
- La API y las convenciones propias están en docs/api.md y docs/convenciones.md; las de richelieu_calibration son copias de solo lectura.
- El ruido de cámara del generador usa valores orientativos (pozo lleno de 10 000 e⁻, lectura de 2,5 e⁻): hay que medirlos en las cámaras reales.

## Forma de trabajar
- Proponer siempre cómo se verifica cada desarrollo: tests, datos sintéticos con verdad de referencia, DIC Challenge o ensayos reales.
- Entregar código con tests y decir con claridad qué se ha probado y qué no.
- Mantener actualizado el documento de plan: estado de las etapas, tareas y registro de avance.
- Señalar cualquier conflicto entre una decisión nueva y los requisitos.
