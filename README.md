# richelieu_dic

DIC 3D con calidad metrológica para ensayos mecánicos. Núcleo numérico en C++17,
aplicación y orquestación en Python, bindings con pybind11 y compilación con scikit-build-core.

Estado: **etapa 1** (infraestructura y generador sintético).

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
│   │   ├── synthetic/        generador de imágenes sintéticas con verdad de referencia
│   │   └── io/               proyecto HDF5 y TIFF
│   └── tests/                pytest
├── examples/                 scripts de uso
├── docs/formato_proyecto.md  esquema del fichero de proyecto
└── .github/workflows/ci.yml  integración continua (Linux y Windows)
```

## Principio de trabajo

Cada algoritmo existe primero como referencia en NumPy (`core.py`, sufijo `_ref`). La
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
`Affine` (deformación homogénea + rotación), `Sinusoidal` (resolución espacial) y sumas de
ellas (`+`).

Los parámetros de ruido por defecto de `Camera` son orientativos y deben sustituirse por
los medidos en las DMK 38UX541.

Serie de ejemplo:

```bat
python examples\generar_serie_traccion.py salida --size 512 --seed 42
```

## Reproducibilidad (R-D5)

- Compilación sin `-ffast-math` ni `-march=native`; MSVC con `/fp:precise`.
- Semillas explícitas en todo el generador; cada imagen de una serie tiene su propia semilla
  derivada (`SeedSequence.spawn`), así que la imagen k no cambia si cambia la serie.

## Licencia

MIT; ver [`LICENSE`](LICENSE). Los datos del DIC Challenge (`datasets/`) no forman parte del
repositorio y tienen sus propias condiciones.
