# Etapa 0 — Requisitos metrológicos DIC 3D

Nov 14, 2026 · @Pablo

## Resumen

El sistema debe medir desplazamientos en el plano con un ruido ≤ 0,02 px (≈ 1,5 µm) y deformaciones con un ruido ≤ 200 µε para un VSG de unos 75 px (≈ 5,7 mm), en un campo de 340 × 340 mm. Son valores propios de un sistema comercial bien configurado sin buscar el límite del estado del arte. Los requisitos se expresan en píxeles, que no dependen de la configuración, y se traducen a mm para la configuración de referencia (0,0755 mm/px).

Todos los valores de ruido son desviación típica (1σ) medida sobre imágenes estáticas.

| ID | Requisito | Exigido | Objetivo |
| --- | --- | --- | --- |
| R-U1 | Ruido de desplazamiento en el plano | ≤ 0,02 px (1,5 µm) | 0,01 px (0,75 µm) |
| R-U2 | Ruido de desplazamiento fuera del plano | ≤ 0,08 px eq. (6,0 µm) | 0,04 px eq. (3,0 µm) |
| R-U3 | Sesgo en traslación subpíxel | ≤ 0,01 px | 0,005 px |
| R-E1 | Ruido de deformación, VSG ≈ 75 px (5,7 mm) | ≤ 200 µε | 100 µε |
| R-E2 | Ruido de deformación, VSG ≈ 40 px (3,0 mm) | ≤ 500 µε | 300 µε |
| R-E3 | Ruido del extensómetro virtual, base 50 mm | ≤ 50 µε | 20 µε |
| R-E4 | Rango de deformación medible | ≥ 20 % | ≥ 50 % |
| R-C1 | Error RMS de reproyección en calibración | ≤ 0,05 px | 0,03 px |
| R-C2 | Error de longitud en barra de escala | ≤ 0,01 % | 0,005 % |
| R-T1 | Tiempo de cálculo por estado (par estéreo) | Sin límite (offline) | ≤ 60 s |

## Configuración de referencia

Configuración decidida: óptica de 35 mm a unos 1 m, con un **campo de 340 × 340 mm**. Ensayos cuasiestáticos sobre aluminio y CFRP, con deformaciones pequeñas.

| Elemento | Dato | Fuente |
| --- | --- | --- |
| Cámara | [DMK 38UX541](https://www.theimagingsource.com/en-us/product/industrial/38u/dmk38ux541), monocroma, obturador global, USB 3.1, trigger | Fabricante |
| Sensor | Sony IMX541, 1.1", 4504 × 4504 px (20,3 MP), píxel 2,74 µm, 12,3 × 12,3 mm | Fabricante |
| Profundidad de bits | 12 bit; se adquiere en Mono16 (D-063) | Familia 38U |
| Velocidad máxima | 18 fps a resolución completa | Fabricante |
| Óptica | [Computar F3526-MPT](https://www.1stvision.com/lens/spec/CBC/F3526MPT), 35 mm, C-mount, formato 1.4" | Distribuidor |
| Diafragma | f/2,6 a f/16 | [Pyramid Imaging](https://pyramidimaging.com/Lenses/Computar/Megapixel-Monofocal/F3526-MPT__p-7584-8170-9607-75788.aspx) |
| Distorsión nominal | ≈ 0,01 % | Distribuidor |
| Enfoque mínimo | 0,15 m (diseño flotante) | Distribuidor |
| Campo de visión | 340 × 340 mm | Usuario |
| Distancia de trabajo | ≈ 1 m | Usuario |
| Base estéreo | 440–640 mm posible; ≈ 440 mm para 25° | Usuario |
| Equipo de cálculo | Intel Core i9, NVIDIA RTX 3080 | Usuario |
| Referencias de contacto | Extensómetros y galgas extensométricas | Usuario |

El formato 1.4" de la óptica cubre con margen el sensor de 1.1", así que el rendimiento en las esquinas no debería ser un factor limitante.

## Geometría resultante

La escala es de 0,0755 mm/px y conviene trabajar entre f/5,6 y f/8 con un ángulo estéreo de unos 25°. Valores calculados con modelo de lente delgada; la calibración dará los reales.

| Magnitud | Valor | Cálculo |
| --- | --- | --- |
| Aumento | 0,0363 | f / (d − f), d = 1 m |
| Escala | 0,0755 mm/px | 340 mm / 4504 px |
| Profundidad de campo a f/5,6 | ≈ 50 mm | círculo de confusión = 2 px |
| Profundidad de campo a f/8 | ≈ 70 mm | círculo de confusión = 2 px |
| Disco de Airy a f/5,6 (550 nm) | 7,5 µm ≈ 2,7 px | 2,44 λ N |
| Disco de Airy a f/8 (550 nm) | 10,7 µm ≈ 3,9 px | 2,44 λ N |
| Base estéreo para 25° a 1 m | ≈ 440 mm | 2 Z tan(θ/2) |
| Base estéreo para 30° a 1 m | ≈ 535 mm | 2 Z tan(θ/2) |

Profundidad de campo aproximada:

```latex
DOF \approx \frac{2\,N\,c\,(1+m)}{m^{2}}
```

Relación de ruido fuera y dentro del plano para cámaras simétricas con semiángulo α = θ/2:

```latex
\frac{\sigma_z}{\sigma_x} \approx \frac{1}{\tan\alpha}
```

Con θ = 25° la relación es ≈ 4,5 y con θ = 30° es ≈ 3,7. Por eso R-U2 admite unas 4 veces el ruido en el plano.

Requisitos de configuración:

- **R-G1**: ángulo estéreo entre 20° y 35°; recomendado 25–30°.
- **R-G2**: diafragma entre f/5,6 y f/8. Por encima de f/11 la difracción supera 5 px y degrada el speckle.
- **R-G3**: toda la superficie de la probeta, en todo el ensayo, dentro de la profundidad de campo.
- **R-G4**: la región de interés ocupa como máximo el 90 % central de ambas imágenes.

## Patrón de speckle e iluminación

A 0,0755 mm/px, las motas deben medir entre 0,23 y 0,38 mm (3 a 5 px). Si son más pequeñas aparece aliasing y sesgo; si son más grandes hacen falta subsets mayores y se pierde resolución espacial. Motas de este tamaño son difíciles de conseguir con spray; conviene probar aerógrafo o tampón de motas.

| ID | Requisito | Valor |
| --- | --- | --- |
| R-S1 | Tamaño medio de mota | 3–5 px (0,23–0,38 mm) |
| R-S2 | Cobertura de negro | 40–60 % |
| R-S3 | Contraste: rango de grises usado | ≥ 50 % del rango de 12 bit, sin saturación |
| R-S4 | Píxeles saturados en la ROI | 0 % |
| R-S5 | Gradiente medio de intensidad (MIG) | Se mide y se reporta; `MIG/σ_ruido ≥ 3,9` con subset de 25 px (D-066, confirmado con imágenes reales) |
| R-S6 | Iluminación | LED con alimentación continua estabilizada y difusor; uniforme, sin reflejos especulares en ninguna cámara |
| R-S7 | Estabilidad de la iluminación | Variación de intensidad media < 1 % durante el ensayo |
| R-S8 | Tiempo de exposición | Desenfoque por movimiento < 0,01 px durante la exposición |

**Iluminación disponible.** Se usarán los focos LED y no los halógenos. Los halógenos calientan la probeta y crean corrientes de aire caliente entre probeta y cámaras. Ese efecto de espejismo produce desplazamientos aparentes de varias centésimas de píxel, del mismo orden que R-U1. Los LED deben alimentarse en continua, no con reguladores PWM, para evitar parpadeo. Una mejora posterior barata: LED azules con filtro pasabanda en las ópticas y polarizadores cruzados para eliminar luz ambiente y brillos.

La pintura debe ser mate y lo bastante flexible para seguir la deformación sin agrietarse ni despegarse. Con polímeros muy deformables conviene validarla antes en una probeta de prueba.

## Desplazamientos y deformaciones

Los valores elegidos (0,02 px y 200 µε) son los de un sistema estéreo profesional bien configurado. El objetivo de 0,01 px es el que suelen alcanzar los códigos de referencia con imágenes de 12 bit y buen speckle.

### Parámetros de cálculo de referencia

| Configuración | Subset | Paso | Ventana de deformación | VSG |
| --- | --- | --- | --- | --- |
| Estándar (R-E1) | 25 px (1,9 mm) | 8 px | 7 × 7 puntos | 73 px (5,5 mm) |
| Fina (R-E2) | 21 px (1,6 mm) | 4 px | 5 × 5 puntos | 37 px (2,8 mm) |

```latex
VSG = (n_w - 1)\,s + L_{subset}
```

### Justificación del ruido de deformación

Ajustando un plano por mínimos cuadrados a n × n puntos con paso s y ruido σu, el ruido de la pendiente es:

```latex
\sigma_{\varepsilon} \approx \frac{\sigma_u}{s\,\sqrt{n^{2}\,(n^{2}-1)/12}}
```

Con σu = 0,01 px, s = 8 px y n = 7 sale ≈ 90 µε. Los subsets solapados están correlacionados, así que el valor real será aproximadamente el doble: unos 180 µε, dentro de R-E1.

En aluminio y CFRP las deformaciones de servicio son pequeñas (del orden de 1000 a 10 000 µε). Con 200 µε de ruido, los mapas de campo tendrán una relación señal/ruido de 5 a 50. Para módulos elásticos y coeficientes de Poisson se usa el extensómetro virtual (R-E3) o un promedio sobre una zona, y se comparan con las galgas.

### Requisitos adicionales

- **R-U4**: rotaciones en el plano de hasta ±10° entre estados consecutivos sin intervención del usuario.
- **R-U5**: desplazamientos de sólido rígido de cualquier magnitud dentro del campo, con estimación inicial automática.
- **R-E5**: tensores Green-Lagrange, Hencky (logarítmica) e ingenieril; deformaciones principales y equivalente de von Mises.
- **R-E6**: el VSG se calcula automáticamente y aparece en todos los resultados exportados.
- **R-E7**: grandes deformaciones (R-E4) mediante actualización incremental de la referencia, con acumulación trazable.
- **R-E8**: cada punto lleva una métrica de calidad (coeficiente de correlación, residuo, número de iteraciones) y una incertidumbre estimada.

## Calibración

La calibración tiene que bajar del error de reproyección actual de 0,12 px a ≤ 0,05 px. Con 0,12 px, el error de calibración domina el presupuesto de incertidumbre en forma, aunque apenas afecta a las deformaciones.

| ID | Requisito | Valor |
| --- | --- | --- |
| R-C1 | Error RMS de reproyección (todas las vistas, ambas cámaras) | ≤ 0,05 px; objetivo 0,03 px |
| R-C2 | Error de longitud sobre barra o distancias certificadas | ≤ 0,01 % (25 µm en 250 mm) |
| R-C3 | Patrón | Ver especificación de compra abajo |
| R-C4 | Volumen calibrado | 340 × 340 mm × profundidad de campo completa (≈ 60 mm) |
| R-C5 | Vistas | ≥ 20 posiciones, inclinaciones de hasta ±30° en ambos ejes, esquinas del campo cubiertas |
| R-C6 | Salida | Parámetros con covarianza completa, residuos por vista y por punto, informe archivado |
| R-C7 | Estabilidad | Comprobación del ruido estático y de los extrínsecos antes y después de cada ensayo |
| R-C8 | Condiciones | Enfoque, diafragma y distancia fijados antes de calibrar y no tocados después |

Un cambio en el enfoque o en el diafragma invalida la calibración. Las ópticas deben bloquearse mecánicamente.

### Especificación de compra del patrón

Nota (2026-12-23, D-068 y D-069): en la etapa 3 se usa una placa impresa con este mismo diseño, sin certificar, con su geometría estimada en el ajuste. Los desplazamientos de un centro de mecanizado sustituyen a la barra de escala. Los requisitos R-C1 a R-C8 no cambian. Esta especificación sigue vigente para la compra (P-8).

Una placa de unos 300 × 250 mm con una rejilla de círculos de 3 mm a paso de 12 mm, cuyas posiciones vengan medidas y certificadas. El patrón debe llenar la mayor parte del campo para que el modelo de distorsión quede bien determinado.

| Característica | Especificación |
| --- | --- |
| Tipo de patrón | Rejilla de círculos negros mates sobre fondo blanco mate (o a la inversa) |
| Marcas de referencia | 3 círculos de Ø 6 mm en disposición asimétrica (ver plano), compatibles con la detección de richelieu\_calibration |
| Área útil | ≈ 240 × 192 mm (≈ 70 % del campo de 340 mm) |
| Rejilla | 21 × 17 círculos, paso 12,00 mm |
| Diámetro de círculo | 3,0 mm (≈ 40 px en imagen) |
| Tamaño de placa | ≈ 300 × 250 mm, con margen sin patrón para sujetarla |
| Exactitud de posición | ≤ ±10 µm en toda el área |
| Planitud | ≤ 50 µm |
| Rigidez | No flecta al inclinarla a mano; vidrio ≥ 4 mm o aluminio ≥ 6 mm |
| Material | Preferente vidrio o vitrocerámica. Aluminio anodizado aceptable registrando la temperatura: dilata unos 5,5 µm/°C sobre 240 mm |
| Superficie | Mate y difusa, sin brillos con iluminación frontal |
| Certificado | Coordenadas medidas de todos los centros a 20 °C, con incertidumbre; trazable, preferiblemente de laboratorio ENAC (ISO/IEC 17025) |
| Formato de datos | Fichero de coordenadas en texto (CSV) con número de serie |
| Accesorio | Barra de escala de unos 250 mm, de fibra de carbono o invar, con dos marcas y longitud certificada (para R-C2) |

#### Plano y marcas de referencia

El fichero de fabricación a escala 1:1 es `patron_calibracion_300x250_produccion.svg` (unidades en mm). El plano acotado es `patron_calibracion_300x250_plano.svg`. Ambos están en el Contexto del proyecto, en `claude/`. El origen de coordenadas de los centros está en la esquina superior izquierda de la placa; el primer círculo está en (30, 29) mm.

Figura: plano acotado en `claude/patron_calibracion_300x250_plano.svg`. La figura renderizada está en el documento original de Claude.

Una rejilla regular de círculos iguales tiene simetría de giro de 180°, así que sin marcas el detector no sabe qué esquina es el origen. Las tres marcas de Ø 6 mm resuelven esa ambigüedad:

- **O (origen)**: columna 11, fila 9, en el centro de la rejilla.
- **X**: 3 pasos a la derecha de O; fija el sentido del eje X.
- **Y**: 2 pasos por encima de O; fija el sentido del eje Y.

Como los dos brazos tienen distinta longitud, ninguna rotación ni reflexión deja la disposición igual. Las marcas ocupan posiciones de la rejilla, pero solo sirven para orientar: su centro **no** se usa como punto de calibración, porque su excentricidad es mayor (≈ 0,050 px a 30°, frente a ≈ 0,012 px con Ø 3 mm; D-069, que corrige la versión anterior de este documento). En el plano aparecen resaltadas en naranja; en la placa son círculos negros como el resto.

| Capa del SVG | Contenido | Uso |
| --- | --- | --- |
| contorno\_placa | Rectángulo rojo de 300 × 250 mm, trazo 0,1 mm | Borde de corte; no se marca |
| patron\_circulos | 354 círculos Ø 3 mm y 3 círculos Ø 6 mm, negro | Se marca |
| marcaje\_margen | Flecha +X y campo de número de serie | Se marca fuera del área de puntos |

### Proveedores

Ordenados por adecuación al caso. Pedir presupuesto con la tabla anterior y preguntar plazo: con compra antes de fin de mes, el plazo de fabricación y certificación puede ser de varias semanas.

| Proveedor | Qué ofrece | Ajuste al caso |
| --- | --- | --- |
| [Graticules Optics](https://photonics.com/Products/Calibration_Plates_Targets/pr66409) (Reino Unido) | Rejillas estándar de 100 × 100 y 300 × 300 mm, patrones a medida, certificados trazables | Alto: tamaño y certificado encajan; pedir rejilla de círculos a medida |
| [Applied Image](https://columbia.etesters.com/catalog/D36C7BFC-B7C4-438A-A9C6-CBCC8769840A/applied-image-inc/) (EE. UU.) | Patrones a medida sobre vidrio u opal, con mediciones trazables NIST | Alto: confirmar tamaño máximo de placa |
| [Correlated Solutions](https://www.correlatedsolutions.com/calibration/) (EE. UU.) | Paneles de aluminio anodizado marcados por láser; 14 × 10 puntos a paso 20 mm en placa de 301 × 223 mm; certificado NIST opcional | Medio: tamaño adecuado pero solo 140 puntos y codificación propia de VIC-3D |
| ZEISS, vía [Trilion](https://www.trilion.com/faq/calibration) u otro distribuidor | Paneles CP con cada punto medido fotogramétricamente y certificado | Medio: pensados para ARAMIS; confirmar que entregan las coordenadas en formato abierto |
| [Edmund Optics](https://www.edmundoptics.com/p/150-x-150mm-10mm-spacing-glass-distortion-target/16877/) | Rejillas de vidrio de catálogo hasta 150 × 150 mm, ±2 µm, certificado NIST | Bajo como patrón principal (pequeño); útil como pieza de verificación |
| Fabricación propia + laboratorio ENAC | Placa propia (impresión cerámica, fotolitografía o láser) medida en una máquina de medir por visión de un laboratorio acreditado | Alto si el plazo lo permite; más barato y con patrón a medida |

## Cálculo, datos y trazabilidad

No hay límite de tiempo, pero se fija un objetivo orientativo: procesar un ensayo de 500 estados en una noche. Así una serie de pruebas de parámetros no bloquea el trabajo durante días.

| ID | Requisito | Valor |
| --- | --- | --- |
| R-T1 | Tiempo por estado, configuración estándar (≈ 160 000 puntos) | Sin límite; objetivo ≤ 60 s |
| R-T2 | Ensayo completo de 500 estados | Objetivo ≤ 8 h |
| R-T3 | Precisión frente a velocidad | Ninguna optimización de velocidad puede empeorar R-U1 a R-E3 |
| R-D1 | Formato de imagen | 12 bit en Mono16, ficheros TIFF de 16 bit sin pérdidas (D-063); nunca 8 bit ni compresión con pérdida |
| R-D2 | Volumen de datos | ≈ 81 MB por par a 16 bit; ≈ 40 GB por ensayo de 500 estados |
| R-D3 | Sincronización | Ambas cámaras por trigger hardware; marca de tiempo y señal de carga por imagen |
| R-D4 | Trazabilidad | Cada resultado guarda calibración, parámetros, versión del software e imágenes de origen |
| R-D5 | Reproducibilidad | Mismo resultado bit a bit con los mismos datos y parámetros, en la misma máquina |
| R-D6 | Exportación | CSV, HDF5 y VTK; informe en PDF |

La cifra de 160 000 puntos corresponde a una ROI del 50 % de la imagen con paso de 8 px.

## Verificación

Cada requisito tiene un ensayo que lo demuestra y la etapa del plan en la que se comprueba por primera vez. Después pasa a la suite de regresión.

| Requisitos | Método | Datos | Etapa |
| --- | --- | --- | --- |
| R-U1, R-U3 | Traslaciones subpíxel; curvas de sesgo y ruido | Sintéticas y DIC Challenge 1.0 | 2 |
| R-E1, R-E2, R-E6 | Ruido y resolución espacial frente a VSG | DIC Challenge 2.0 y sintéticas con gradiente | 2 y 5 |
| R-C1 a R-C8 | Calibración repetida y barra de escala | Patrón propio y barra | 3 |
| R-U2 | Desplazamiento fuera del plano conocido | Mesa micrométrica, 0–5 mm | 4 |
| R-U1, R-U2 en 3D | 20 pares estáticos | Probeta pintada sin carga | 4 |
| R-U4, R-U5 | Rotaciones y traslaciones rígidas | Mesa giratoria o sintéticas | 4 y 6 |
| R-E3 | Comparación con extensómetro de contacto y galgas | Ensayo de tracción en aluminio | 10 |
| R-E4, R-E7 | Ensayo hasta rotura | Probeta de aluminio | 6 |
| R-S1 a R-S5 | Análisis automático de la imagen de referencia | Probetas pintadas | 8 |
| R-T1, R-T2 | Medida de tiempos | Ensayo real completo | 7 |
| R-D5 | Doble ejecución y comparación | Cualquier ensayo | 1 y continuo |

Un requisito se da por cumplido cuando el valor medido, con su incertidumbre, está por debajo del exigido.

## Decisiones tomadas

Respuestas del 14-11-2026 a las preguntas abiertas. El registro completo de decisiones del proyecto está en `docs/decisiones.md` (solo en `docs/`).

| Tema | Decisión |
| --- | --- |
| Campo frente a distancia | Campo de 340 mm con óptica de 35 mm a ≈ 1 m (0,0755 mm/px) |
| Base estéreo | Montaje flexible; base de ≈ 440 mm para 25° |
| Tipo de ensayos | Cuasiestáticos |
| Materiales y deformación | Aluminio y CFRP, deformaciones pequeñas; R-E4 rebajado a ≥ 20 % |
| Iluminación | Focos LED disponibles; los halógenos no se usan |
| Patrón de calibración | Compra antes de fin de mes según la especificación de la sección Calibración |
| Equipo de cálculo | Intel Core i9 y NVIDIA RTX 3080 |
| Referencias de contacto | Extensómetros de contacto y galgas extensométricas para verificar R-E3 |

## Fuentes

- [The Imaging Source — DMK 38UX541](https://www.theimagingsource.com/en-us/product/industrial/38u/dmk38ux541)
- [1stVision — Computar F3526-MPT](https://www.1stvision.com/lens/spec/CBC/F3526MPT)
- [Pyramid Imaging — Computar F3526-MPT](https://pyramidimaging.com/Lenses/Computar/Megapixel-Monofocal/F3526-MPT__p-7584-8170-9607-75788.aspx)
- [Graticules Optics — Calibration Plates & Targets](https://photonics.com/Products/Calibration_Plates_Targets/pr66409)
- [Applied Image — catálogo](https://columbia.etesters.com/catalog/D36C7BFC-B7C4-438A-A9C6-CBCC8769840A/applied-image-inc/)
- [Correlated Solutions — Calibration Targets](https://www.correlatedsolutions.com/calibration/)
- [Correlated Solutions — Calibration Target Parameters (PDF)](https://correlated.kayako.com/api/v1/articles/148/attachments/45317/url)
- [Trilion — calibración ARAMIS con paneles CP](https://www.trilion.com/faq/calibration)
- [Edmund Optics — 150 × 150 mm Glass Distortion Target](https://www.edmundoptics.com/p/150-x-150mm-10mm-spacing-glass-distortion-target/16877/)
