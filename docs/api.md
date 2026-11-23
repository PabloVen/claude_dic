# API pública de richelieu_dic

**Versión documentada:** 0.1.0 (código del repositorio, leído completo) · **Fecha:** 2026-11-22 · **Original:** `docs/api.md` del repositorio; la copia va al Contexto del Proyecto (`claude/api.md`).

La API de **richelieu_calibration** es otra y vive en su repositorio. Su copia de solo lectura está en el Contexto (`claude/richelieu_calibration_api.md`) y no se edita aquí.

## 0. Qué está comprobado y qué no

| Afirmación | Cómo se ha comprobado |
|---|---|
| Firmas, argumentos, valores por defecto, errores y formas | Lectura del código 0.1.0 (`cpp/`, `src/richelieu_dic/`, `src/tests/`, `examples/`) |
| Test C++ (`cpp/tests/test_core.cpp`) | Compilado con g++ 11.4 en Linux (`-std=c++17 -Wall -Wextra -Wpedantic -fno-fast-math`) y ejecutado a mano: `test_core: OK`. **No** con CMake, ctest ni MSVC |
| Tests Python | `pytest`: **36 pasan y 4 se omiten**, en Linux con Python 3.13, NumPy 2.5, SciPy 1.18 y tifffile, usando el árbol de fuentes sin instalar. Los 4 omitidos: 2 comparan C++ con la referencia NumPy (no había extensión compilada) y 2 prueban el proyecto HDF5 (no había h5py) |
| Script `examples/generar_serie_traccion.py` | Ejecutado con `--size 192 --seed 42`: 6 TIFF y `verdad.json`. Sin h5py, así que no probó la parte HDF5 |
| Fracción oscura del speckle por defecto | Con `generate_speckle((192, 192), rng=5)` salió 50,2 % (R-S2: 40–60 %) |
| Extensión pybind11 con scikit-build-core, bindings reales, `import richelieu_dic.core` con `HAVE_CORE=True` | **No probado** (pybind11 no estaba disponible) |
| Lectura y escritura de `.rdic.h5` | **No probado** (sin h5py). Solo lectura del código |
| CI de GitHub Actions (`.github/workflows/ci.yml`) | **No probada.** Leída, sin ejecutar |
| Windows, Visual Studio 2022, `/fp:precise` | **No probado** |

## 1. Qué cuenta como API pública (propuesta, por confirmar)

Cualquier cambio en ella se anota en la sección 8.

1. Módulos `richelieu_dic.core`, `richelieu_dic.synthetic` y `richelieu_dic.io` (nombres exportados en sus `__init__`, más `core.HAVE_CORE`).
2. Funciones de `rdic` en `cpp/include/rdic/core.hpp`.
3. Formato `.rdic.h5` (`docs/formato_proyecto.md`) y su versión de formato.
4. Parámetros de cálculo que fija el usuario (todavía ninguno: no hay correlación en 0.1.0).

No es API: `richelieu_dic._core` (la extensión; se llama desde `core`, aunque los tests la usan directamente para comparar) y todo nombre con `_` inicial, salvo el sufijo `_ref`, que es parte del contrato de test.

## 2. Núcleo: `richelieu_dic.core` y `rdic` (C++)

El núcleo trabaja con punteros y tamaños y no depende de Python. Los bindings solo validan y adaptan arrays.

| Función (Python) | Entrada | Salida |
|---|---|---|
| `zncc_ref(f, g)` | Arrays de igual número de elementos (cualquier forma; se aplanan a `float64`) | Correlación cruzada normalizada de media cero, en [−1, 1] |
| `znssd_ref(f, g)` | Ídem | `2 (1 − ZNCC)`, en [0, 4]; 0 = coincidencia perfecta |
| `zncc(f, g)` | Ídem | Igual que `zncc_ref`, con C++ si `HAVE_CORE`; si no, con la referencia |
| `znssd(f, g)` | Ídem | Ídem para ZNSSD |
| `HAVE_CORE` | `bool` | `True` si se importó la extensión compilada |

```cpp
namespace rdic {
std::string version();
double znssd(const double* f, const double* g, std::size_t n);
double zncc (const double* f, const double* g, std::size_t n);
}
```

- La referencia NumPy lanza `ValueError` con tamaños distintos, con menos de 2 muestras o con un subset de intensidad constante. El C++ lanza `std::invalid_argument` en los dos últimos casos; pybind11 lo traduce a `ValueError`.
- La extensión convierte las entradas a `float64` contiguo y **solo comprueba el número de elementos, no la forma**: un array `(4, 4)` y otro `(16,)` se aceptan. Los tests comprueban el rechazo de tamaños distintos, no la forma.
- El GIL se libera durante el cálculo.
- Las sumas usan compensación de Kahan para que el resultado no dependa de la escala de las intensidades.
- Valor de referencia de los tests: `znssd([1,5,2,8,3,9,4,7], [2,4,3,7,3,8,6,6]) = 0,14181298666350162`.
- `rdic::version()` devuelve la versión de CMake (`RDIC_VERSION`). La versión está en **tres sitios** que hay que mantener iguales: `CMakeLists.txt`, `pyproject.toml` y el valor de respaldo de `richelieu_dic.__version__` (`0.1.0+src`).

## 3. Generador sintético: `richelieu_dic.synthetic`

### 3.1 `Camera`

```python
Camera(supersample=5, psf_sigma=0.5, full_well=10000.0, read_noise=2.5, bit_depth=12, black_level=0)
```

| Miembro | Descripción |
|---|---|
| `supersample` | Subpíxeles por lado para integrar en el píxel (≥ 1) |
| `psf_sigma` | Desenfoque gaussiano, px |
| `full_well`, `read_noise` | Electrones. **Orientativos**: hay que medirlos en las DMK 38UX541 |
| `bit_depth` | 8 a 16; `ValueError` fuera de rango |
| `black_level` | DN que se suman tras la conversión |
| `max_dn`, `gain` | `2^bit_depth − 1` y `max_dn / full_well` (DN por electrón) |
| `digitize(fraction, rng=None, noise=True)` | Irradiancia (fracción del pozo lleno) a `uint16`. Ruido de disparo (Poisson) y de lectura (gaussiano), redondeo y recorte a `[0, max_dn]` |
| `noise_std_dn(fraction)` | Desviación típica teórica del ruido en DN, sin cuantización |
| `to_dict()` | Parámetros como diccionario |

### 3.2 Speckle

```python
generate_speckle(shape, diameter=4.0, coverage=0.34, diameter_spread=0.15, amplitude=2.0,
                 margin=None, i_white=0.85, i_black=0.10, rng=None) -> SpecklePattern
dark_fraction(image, pattern=None) -> float
```

- `shape = (filas, columnas)`. `diameter` es la anchura a media altura de cada mota gaussiana (R-S1: 3–5 px).
- `coverage` es la densidad nominal de motas, **no** la fracción oscura. Con los valores por defecto, la fracción oscura ronda el 50 %. Hay que medirla siempre con `dark_fraction`.
- `margin`: por defecto el 25 % del lado mayor más 10 px. Si una deformación saca la imagen del dominio, el render lanza `ValueError`.
- `SpecklePattern`: `centers (N, 2)` en columnas `(x, y)`, `sigmas (N,)`, `amplitudes (N,)`, `domain`, `i_white`, `i_black`; métodos `n`, `evaluate(X, Y)` (fuerza bruta), `intensity_from_density(S)` y `to_dict()`. **No hay `from_dict`.**

### 3.3 Deformaciones

Todas implementan `displacement(X, Y)`, `grad(X, Y)`, `describe()`, `max_stretch()`, `forward(X, Y)` e `inverse(x, y, tol=1e-10, max_iter=50)` (Newton; `RuntimeError` si no converge o si `det F ≤ 0`). Se suman con `+` (`Superposition`).

| Clase | Parámetros |
|---|---|
| `Translation(ux=0.0, uy=0.0)` | Traslación rígida, px |
| `Affine(F=I, center=(0, 0), t=(0, 0))` | `x = c + F (X − c) + t`. `ValueError` si `det F ≤ 0` |
| `Affine.from_strain(exx=0, eyy=0, exy=0, rotation_deg=0, center=(0, 0), t=(0, 0))` | `F = R U`, con `U = I + ε` y `ε` simétrica (`exy = γ/2`) |
| `Affine.rotation(angle_deg, center=(0, 0))` | Rotación rígida |
| `Sinusoidal(amplitude=0.1, wavelength=50.0, component="x", along="x", phase=0.0)` | `u_c = A sin(2π s/λ + φ)`; para medir la resolución espacial |
| `Superposition(parts)` | Suma de campos de desplazamiento, **todos evaluados en `X`** (no es composición) |

`deformation_from_dict(d)` reconstruye una deformación a partir de `describe()`. `strain_tensors(H)` devuelve `green_lagrange`, `hencky` e `engineering` a partir del gradiente de desplazamiento `H (..., 2, 2)`.

### 3.4 Render y verdad de referencia

| Función | Resultado |
|---|---|
| `render_irradiance(pattern, deformation, shape, camera)` | Imagen ideal sin ruido, `float64`, fracción del pozo lleno |
| `render_image(pattern, deformation, shape, camera, rng=None, noise=True)` | Imagen `uint16` |
| `generate_series(pattern, deformations, shape, camera, seed, noise=True, include_reference=True)` | Lista de imágenes; la primera es la de referencia si `include_reference`. Cada imagen usa su propio generador derivado de `seed` con `SeedSequence.spawn`, así que la imagen k no cambia si cambia la longitud de la serie |
| `ground_truth(deformation, X, Y)` | `GroundTruth` con `X, Y, u, v, grad, green_lagrange, hencky, engineering` en los puntos de referencia dados |

Cadena de render: inversión exacta de la deformación (Newton, 1e-10 px), speckle analítico evaluado sin interpolar, desenfoque gaussiano, integración en el píxel, ruido y cuantización.

**Limitación:** el patrón de speckle no se guarda en `.rdic.h5`. El script de ejemplo guarda solo la semilla, el diámetro y el número de motas; regenerar el patrón exige repetir la misma llamada con los mismos parámetros.

## 4. Entrada y salida: `richelieu_dic.io`

### 4.1 TIFF

- `save_tiff(path, image, metadata=None)`: solo `uint16` (`TypeError` en otro caso). Compresión zlib sin pérdidas. Metadatos como JSON ASCII en `ImageDescription`.
- `load_tiff(path)` devuelve `(imagen, metadatos)`; si la descripción no es JSON, `{"description": texto}`.

### 4.2 `Project` (formato `.rdic.h5` 0.1; ver `docs/formato_proyecto.md`)

| Método | Descripción |
|---|---|
| `Project.create(path, description="", overwrite=False)` | Crea el fichero. `FileExistsError` si existe y no hay `overwrite` |
| `Project.open(path, mode="r")` | `ValueError` si no es un proyecto de richelieu_dic o si la versión mayor del formato difiere. **Para escribir hay que pasar `mode="r+"`** |
| `close()`, gestor de contexto | |
| `add_camera(name, **attrs)` | Grupo de cámara con atributos libres |
| `append_frames(camera, frames, timestamps=None)` | `(N, H, W)` o `(H, W)`, `uint16`. `KeyError` si la cámara no está registrada; `TypeError` si no es `uint16`; `ValueError` si el tamaño difiere de la serie. Sin marcas de tiempo se guarda NaN |
| `n_frames(camera)`, `frame(camera, index)` | |
| `set_signal(name, values, unit, time=None)` | Señal de la máquina; sustituye la anterior del mismo nombre |
| `set_ground_truth(frame_index, deformation, generator)` | Diccionarios guardados como JSON |
| `ground_truth(frame_index)` | Devuelve `(deformation, generator)` |
| `new_result(kind, parameters, inputs=None)` | Crea `/results/<kind>_<nnn>` con parámetros, entradas y procedencia; devuelve el grupo |

Constantes: `FORMAT_NAME = "richelieu_dic"`, `FORMAT_VERSION = "0.1"`.

Observaciones por lectura del código, sin ejecutar (sin h5py):
- `append_frames` escribe las imágenes antes que las marcas de tiempo. Si `timestamps` tiene longitud distinta de `N`, h5py fallará con las imágenes ya añadidas y la serie de tiempos desajustada.
- La compatibilidad solo compara la versión mayor del formato; con la mayor en 0, cualquier `0.y` se abre.
- El grupo `/calibration` se crea vacío; no hay lectura ni escritura de calibración en 0.1.0.
- `new_result` numera contando los grupos existentes; borrar uno puede repetir un número.

## 5. Entrada desde richelieu_calibration (contrato propuesto; no implementado)

richelieu_dic 0.1.0 **no lee** todavía el `.npz` de calibración. Con la 2.3.0, las claves necesarias para triangular son:

| Clave | Forma | Unidad | Nota |
|---|---|---|---|
| `mtx1`, `mtx2` | `(3, 3)` | px | Intrínsecos refinados tras el estéreo |
| `dist1`, `dist2` | `(1, 5)` | — | Orden `k1, k2, p1, p2, k3` |
| `R` | `(3, 3)` | — | `X2 = R·X1 + T`, marco de la cámara 1 (izquierda) |
| `T` | `(3, 1)` | mm | Se espera `T_x < 0` |
| `image_size` | `(2,)` int32 | px | `(ancho, alto)` |

Condiciones propuestas: cargar con `allow_pickle=False`, rechazar si falta una clave, avisar si `T_x > 0` y guardar la calibración leída en `/calibration` (R-D4).

Lo que la 2.3.0 no da y la etapa 3 debe resolver antes de la 4: `format_version`, covarianza (R-C6), incertidumbre real (las `std_*` son formales) y escala verificable (R-C2).

## 6. Compilación y entrega

- `pip install -e ".[dev]"` compila la extensión (scikit-build-core, pybind11, CMake ≥ 3.20). Dependencias en `pyproject.toml`: NumPy, SciPy, h5py y tifffile; Python ≥ 3.10.
- Solo el núcleo C++: `cmake -S . -B build/cpp -DRDIC_BUILD_PYTHON=OFF`, `cmake --build`, `ctest`.
- Opciones de CMake: `RDIC_BUILD_PYTHON` (ON), `RDIC_BUILD_TESTS` (ON; `pyproject.toml` lo pone en OFF).
- Reproducibilidad: `/fp:precise` en MSVC y `-fno-fast-math` en los demás; sin `-march=native`.

## 7. Pendiente en la API

1. Compilar la extensión y ejecutar los 40 tests completos en Windows; probar `Project` con h5py.
2. Primera ejecución de la CI.
3. Confirmar la definición de «API pública» (sección 1).
4. Lector de calibración y formato de intercambio versionado, con covarianza (sección 5).
5. Guardar el patrón de speckle (o todos sus parámetros) con la verdad de referencia.
6. Comprobar el desajuste de longitudes en `append_frames` (sección 4.2).
7. Funciones de la etapa 2 y siguientes (IC-GN, interpolación, estéreo, deformaciones): sin implementar.

## 8. Registro de cambios de API

| Fecha | Versión | Cambio |
|---|---|---|
| 2026-11-22 | 0.1.0 | Primera versión documentada: `core` (ZNSSD y ZNCC), `synthetic`, `io` y formato `.rdic.h5` 0.1. Sin versiones anteriores registradas |
