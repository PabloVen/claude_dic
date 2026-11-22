# Formato de proyecto `.rdic.h5` — versión 0.1

Un proyecto es un único fichero HDF5. Las imágenes se guardan sin pérdidas (gzip + shuffle,
uint16). Los atributos de texto estructurados se guardan como JSON.

```
/                                attrs: format="richelieu_dic", format_version="0.1",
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
├── calibration/                 (etapa 3)
├── ground_truth/
│   └── frame_00000…             attrs: deformation (JSON), generator (JSON)
└── results/
    └── <kind>_<nnn>             attrs: kind, parameters (JSON), inputs (JSON), provenance (JSON)
```

## Reglas

- **Compatibilidad.** Se puede abrir un fichero si coincide la versión mayor del formato. Un
  cambio que rompa la lectura sube la versión mayor.
- **Trazabilidad (R-D4).** Todo resultado lleva `parameters`, `inputs` y `provenance`
  (versión del software, Python, NumPy, fecha UTC).
- **Imágenes (R-D1).** Solo uint16. Las de 12 bit ocupan los valores 0–4095.
- **Verdad de referencia.** Solo en proyectos sintéticos. `deformation` es la salida de
  `Deformation.describe()` y se reconstruye con `deformation_from_dict`. `generator` guarda la
  semilla y los parámetros del speckle y de la cámara.
- **Coordenadas.** Píxeles con origen en el centro del píxel superior izquierdo; x = columna,
  y = fila.
