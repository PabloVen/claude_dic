# Formato de proyecto `.rdic.h5` — versión 0.3

Un proyecto es un único fichero HDF5. Las imágenes se guardan sin pérdidas (gzip + shuffle,
uint16). Los atributos de texto estructurados se guardan como JSON. La 0.2 (T-14, D-034, D-049)
añade a la 0.1 los resultados 2D como datasets y el patrón de speckle completo. La 0.3 (etapa 3, T-05, D-076)
añade la calibración estéreo. Las dos son aditivas.

```
/                                attrs: format="richelieu_dic", format_version="0.3" ("0.1" o "0.2" en los antiguos),
                                        description, provenance (JSON)
├── cameras/
│   └── cam0, cam1               grupos; attrs libres: model, serial, bit_depth, pixel_size_um…
├── images/
│   ├── cam0                     (N, H, W) uint16, chunk = 1 imagen
│   ├── cam0_timestamps          (N,) float64, s (NaN si no hay)
│   └── cam1, cam1_timestamps
├── signals/
│   ├── load                     (M,) float64; attrs: unit, time_dataset
│   └── load_time                (M,) float64, s
├── calibration/
│   └── stereo                   (0.3) attrs: sha256, format_version, richelieu_version, image_set_sha256 (los tres
│       │                        del .npz), provenance (JSON); si hay escala: scale_factor, scale_u_rel, scale_source
│       └── npz                  (B,) uint8: los bytes del .npz de richelieu_calibration, sin modificar
├── ground_truth/
│   ├── frame_00000…             attrs: deformation (JSON), generator (JSON)
│   └── pattern                  (0.2) attrs: domain (4,) float64 = (x0, x1, y0, y1), i_white, i_black
│       ├── centers              (K, 2) float64, columnas (x, y), px
│       ├── sigmas               (K,) float64, px
│       └── amplitudes           (K,) float64
└── results/
    ├── <kind>_<nnn>             attrs: kind, parameters (JSON), inputs (JSON), provenance (JSON)
    └── dic2d_<nnn>              (0.2) los mismos atributos y grid_shape (2,) int64 = (ny, nx)
        ├── x, y                 (N,) float64, px; rejilla en orden de filas
        ├── p                    (N, 6|12) float64; orden de D-032; NaN si status ≠ 0
        ├── znssd                (N,) float64
        ├── iterations           (N,) int16
        ├── status               (N,) uint8; códigos de convenciones.md §6 (0 a 7)
        ├── sigma_formal         (N, 6|12) float64
        └── roi                  (H, W) bool, opcional
```

Los datasets de `results/dic2d_<nnn>`, `ground_truth/pattern` y `calibration/stereo` van con gzip (nivel 4) y shuffle.

## Reglas

- **Compatibilidad.** Se puede abrir un fichero si coincide la versión mayor del formato. Un
  cambio que rompa la lectura sube la versión mayor. Los ficheros nuevos se crean con la 0.3; un
  fichero 0.1 o 0.2 se abre, admite resultados 2D, patrón y calibración, y conserva su `format_version`.
- **Trazabilidad (R-D4).** Todo resultado lleva `parameters`, `inputs` y `provenance`
  (versión del software, Python, NumPy, SciPy, OpenCV, `core` = `cpp <versión>` o `numpy`, y fecha UTC;
  `core`, `scipy` y `opencv` desde la D-060). Describe el proceso que guarda.
- **Resultados 2D (C-9, D-049).** `parameters` tiene **todas** las opciones con su valor efectivo,
  también las que se dejaron por defecto: como mínimo `subset`, `step`, `order`, `degree`, `tol`,
  `max_iter`, `zncc_min` y `grid_origin` (el primer POI, `(x₀, y₀)`), sin `null`. `x` e `y` son la
  rejilla `x₀ + j·step`, `y₀ + i·step` de forma `grid_shape`. Si se partió de otro resultado,
  `initial_sha256` es su huella (`Dic2DResult.sha256`, D-060). `inputs` tiene `camera`, `frames` =
  `[referencia, actual]` y `sha256` = las huellas de las dos imágenes. Si las imágenes están en
  `/images/<camera>`, las huellas coinciden con las guardadas.
- **Huella de una imagen.** SHA-256 de `dtype.str` (p. ej. `<u2`), de la forma escrita como tupla de
  Python (p. ej. `(2048, 2448)`) y de los bytes en orden C, en ese orden (`io.image_sha256`).
- **Calibración (R-D4, D-076).** Una por proyecto. `sha256` es la huella de los bytes de `npz` y se comprueba al
  leer. El factor de escala `λ` (D-068) no modifica el `.npz`: se guarda en los atributos y se aplica al leer. No
  se guardan la ruta ni el nombre del fichero de origen. Para extraerlo: `f["calibration/stereo/npz"][()].tobytes()`.
- **Atomicidad.** Una escritura que falla deja el fichero como estaba (imágenes, D-024; resultados 2D
  y patrón, D-049; calibración, D-076).
- **Imágenes (R-D1, D-063).** Solo uint16. Las de 12 bit ocupan los valores 0–4095. Las imágenes de
  adquisición son ficheros TIFF Mono16 externos, que el `.rdic.h5` referenciará por ruta y SHA-256 sin
  duplicarlas; el esquema de esa referencia está pendiente (P-5). Al leerlos, los 12 bit, que llegan en los bits
  altos de Mono16, se pasan a 0–4095 (D-064). De momento, `/images/<camera>` guarda las imágenes dentro del fichero (sintéticas y tests).
- **Verdad de referencia.** Solo en proyectos sintéticos. `deformation` es la salida de
  `Deformation.describe()` y se reconstruye con `deformation_from_dict`. `generator` guarda la
  semilla y los parámetros del speckle y de la cámara. El patrón completo, uno por proyecto, va en
  `ground_truth/pattern` y se reconstruye con `SpecklePattern.from_dict` (la semilla no basta: NumPy
  no garantiza el mismo flujo entre versiones).
- **Coordenadas.** Píxeles con origen en el centro del píxel superior izquierdo; x = columna,
  y = fila.
