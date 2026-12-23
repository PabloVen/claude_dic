# richelieu_dic

DIC 3D con calidad metrológica para ensayos mecánicos. Núcleo numérico en C++17,
aplicación y orquestación en Python, bindings con pybind11 y compilación con scikit-build-core.

Estado: versión 0.3.0, **etapa 2 completada** (generador sintético y correlación 2D validada con imágenes sintéticas, el
DIC Challenge y pares estáticos reales). Todavía no hay calibración, correlación estéreo ni interfaz gráfica: ver
[`docs/Plan de desarrollo — Aplicación DIC 3D.md`](<docs/Plan de desarrollo — Aplicación DIC 3D.md>).

## Estructura

```
richelieu_dic/
├── CMakeLists.txt            núcleo C++, módulo Python y tests C++
├── pyproject.toml            paquete Python (scikit-build-core + pybind11)
├── cpp/
│   ├── include/rdic/         cabeceras públicas del núcleo
│   ├── src/                  implementación (sin dependencia de Python)
│   ├── bindings/module.cpp   módulo richelieu_dic._core (pybind11)
│   └── tests/                tests C++ (ctest)
├── src/
│   ├── richelieu_dic/
│   │   ├── core.py           acceso al núcleo C++ + referencias NumPy
│   │   ├── dic2d/            correlación 2D: interpolación, IC-GN, semillas, propagación y MIG
│   │   ├── synthetic/        generador de imágenes sintéticas con verdad de referencia
│   │   └── io/               proyecto HDF5 y TIFF (también los Mono16 de la cámara)
│   └── tests/                pytest
├── examples/                 scripts de uso
├── validacion/               campañas de validación y línea base (no se empaquetan)
├── datasets/                 datos de validación (fuera de git)
├── docs/                     API, convenciones, decisiones, formato de proyecto, planes y resultados
└── .github/workflows/ci.yml  integración continua (Linux y Windows)
```

## Principio de trabajo

Cada algoritmo existe primero como referencia en NumPy (sufijo `_ref`). La
versión C++ se valida contra ella en los tests y solo existe para ganar velocidad.

## Instalación (Windows)

Requisitos: Python ≥ 3.10 y Visual Studio 2026 con "Desarrollo para el escritorio con C++".
Para compilar el núcleo con CMake a mano hace falta CMake ≥ 4.2, que es el primero que reconoce
Visual Studio 2026; el que trae Visual Studio sirve desde un *Developer PowerShell for VS 2026*.

```bat
python -m venv .venv
.venv\Scripts\activate
python -m pip install -U pip
python -m pip install -e ".[dev]"
python -c "import richelieu_dic.core as c; print(c.HAVE_CORE, c._core.version())"
python -m pytest
```

Para ejecutar la suite completa y que falle si falta la extensión C++ o h5py (en lugar de
omitir tests), activa el modo estricto: `set RDIC_REQUIRE_CORE=1` antes de `python -m pytest`
(en PowerShell, `$env:RDIC_REQUIRE_CORE = "1"`).

Las dependencias se instalan solas; entre ellas, OpenCV (estimación inicial) e `imagecodecs` (TIFF con LZW de la
cámara).

`pip install -e .` compila la extensión C++. Tras cambiar código C++, repite
`python -m pip install -e .` (o usa `--no-build-isolation` con scikit-build-core y pybind11
instalados en el entorno para recompilar más rápido).

Solo el núcleo C++ con sus tests, sin Python:

```bat
cmake -S . -B build\cpp -DRDIC_BUILD_PYTHON=OFF
cmake --build build\cpp --config Release
ctest --test-dir build\cpp -C Release --output-on-failure
```

## Correlación 2D

```python
import numpy as np
from richelieu_dic.dic2d import correlate, mig, vsg
from richelieu_dic.synthetic import Affine, Camera, generate_series, generate_speckle, ground_truth

shape = (256, 256)
pattern = generate_speckle(shape, diameter=4.0, rng=42)
strain = Affine.from_strain(exx=0.002, eyy=-0.0006, center=(127.5, 127.5))
ref, cur = generate_series(pattern, [strain], shape, Camera(), seed=42)

r = correlate(ref, cur)                    # subset 25 px, paso 8 px, orden 1, B-spline cúbica; semilla automática
ok = r.status == 0                         # los demás puntos llevan NaN y un código de estado
gt = ground_truth(strain, r.x, r.y)
rms = np.sqrt(np.mean((r.u - gt.u)[ok] ** 2))
print(f"{ok.mean():.0%} de puntos válidos, error RMS en u: {rms:.4f} px")
print(f"MIG: {mig(ref):.0f} DN/px; VSG con ventana de 7 puntos: {vsg(25, 8, 7)} px")
```

Una serie se procesa siempre contra la misma referencia, con `initial` = resultado del estado anterior. Con `roi` se
limita la zona de cálculo. `Dic2DResult.to_project` guarda el resultado en un `.rdic.h5` con sus parámetros, la huella de
las imágenes y las versiones usadas. Detalle en [`docs/api.md`](docs/api.md), §2.6.

## Generador sintético

```python
import numpy as np
from richelieu_dic.synthetic import Affine, Camera, generate_speckle, generate_series, ground_truth

shape = (512, 512)
pattern = generate_speckle(shape, diameter=4.0, rng=42)          # R-S1: 3-5 px
defs = [Affine.from_strain(exx=e, eyy=-0.33 * e, center=(255.5, 255.5)) for e in (0.001, 0.002)]
images = generate_series(pattern, defs, shape, Camera(), seed=42)  # [ref, def1, def2], uint16
Y, X = np.mgrid[0:512:8, 0:512:8].astype(float)                   # puntos de referencia
gt = ground_truth(defs[0], X, Y)                                    # u, v, gradiente y tensores exactos
```

Cadena física: deformación invertida exactamente (Newton, 1e-10 px) → speckle analítico
evaluado sin interpolar → desenfoque óptico gaussiano → integración en el píxel → ruido de
disparo + lectura → cuantización a 12 bit. Deformaciones disponibles: `Translation`,
`Affine` (deformación homogénea + rotación), `Quadratic` (segundo orden), `Sinusoidal`
(resolución espacial) y sumas de ellas (`+`).

Los parámetros de ruido por defecto de `Camera` son orientativos, pero se parecen a los medidos en las
DMK 38UX541 (≈ 0,415 DN/e⁻ y 2,1 e⁻ de lectura; D-065 en [`docs/decisiones.md`](docs/decisiones.md)).

Serie de ejemplo:

```bat
python examples\generar_serie_traccion.py salida --size 512 --seed 42
```

## Validación

Los resultados de cada campaña, con sus cifras, semillas y commit, están en
[`docs/validacion_etapa2.md`](docs/validacion_etapa2.md). Las métricas que no pueden empeorar (R-T3) están en
`validacion/linea_base_etapa2.json`.

**Datos.** No se distribuyen con el repositorio. Los tests que los necesitan (marcador `data`) se omiten si faltan. Van en
`datasets/`, o en la carpeta que indique la variable `RDIC_DATASETS`:

- `datasets/dic_challenge_1/2D-Challenge 1.0/` y `datasets/dic_challenge_2/2D-Challenge 2.0/`: DIC Challenge de iDICs;
- `datasets/dmk38ux541/`: series propias de las cámaras.

**Campañas.** Cada script de `validacion/` escribe en `salida/` (fuera de git). Por ejemplo, el ruido y el sesgo de
E-1 y E-2:

```bat
python validacion\ruido_sesgo.py --rapido
python validacion\ruido_sesgo.py --procesos 8
```

La primera es una prueba corta; la segunda, la campaña completa (unos 20 minutos en un i7-11800H). La mayoría de las
campañas tienen las mismas opciones: `python validacion\<campaña>.py --help`.

## Reproducibilidad (R-D5)

- Compilación sin `-ffast-math` ni `-march=native`; MSVC con `/fp:precise`.
- Semillas explícitas en todo el generador; cada imagen de una serie tiene su propia semilla
  derivada (`SeedSequence.spawn`), así que la imagen k no cambia si cambia la serie.

## Licencia

MIT; ver [`LICENSE`](LICENSE). Los datos del DIC Challenge (`datasets/`) no forman parte del
repositorio y tienen sus propias condiciones.
