# API pública de richelieu_dic

**Versión documentada:** 0.3.0 · **Fecha:** 2026-12-23 (cierre de la etapa 2) · **Original:** `docs/api.md` del repositorio (no hay copia en el Contexto del Proyecto).

La API de **richelieu_calibration** es otra y vive en su repositorio. Su copia de solo lectura (2026-12-07; versión 2.4.1, con la 2.5.0 en desarrollo) está en el Contexto (`richelieu calibration api.md`) y no se edita aquí. Si hay duda, la referencia es `docs/` del proyecto Fotogrametría Calibración.

## 0. Qué está comprobado y qué no

| Afirmación | Cómo se ha comprobado |
|---|---|
| Firmas, argumentos, valores por defecto, errores y formas | Lectura del código (`cpp/`, `src/richelieu_dic/`, `src/tests/`, `examples/`) |
| Tests C++ (`cpp/tests/`: `test_core`, `test_bspline`, `test_icgn`, `test_propagation`) | Windows (2026-12-23, 0.3.0): MSVC 19.52 (VS 2026) en Release, `ctest` 4/4 y 0 avisos con `/W4`; g++ 8.3 con `-Wall -Wextra -Wpedantic`, los cuatro OK y 0 avisos. Linux y Windows, en la CI |
| Tests Python | Windows (2026-12-23, 0.3.0, Python 3.11.9): **848 pasan, 0 omitidos** con `RDIC_REQUIRE_CORE=1`, incluidos los 39 con datos (`data`) y los 2 lentos (`slow`). En la CI se omiten los de datos y no se seleccionan los lentos. El recuento por tarea está en `plan_etapa2.md` §10. Con la etapa 3 hasta la T-08, la T-14 y la T-15 (2026-12-25), **1257 pasan, 0 omitidos** |
| Script `examples/generar_serie_traccion.py` | Ejecutado con `--size 192 --seed 42`: 6 TIFF y `verdad.json`. Sin h5py, así que no probó la parte HDF5 |
| Fracción oscura del speckle por defecto | Con `generate_speckle((192, 192), rng=5)` salió 50,2 % (R-S2: 40–60 %) |
| Extensión pybind11 con scikit-build-core, bindings reales, `import richelieu_dic.core` con `HAVE_CORE=True` | Windows (2026-12-08, T-02): `pip install -e ".[dev]"` con Python 3.11.9, pybind11 3.1.0 y CMake 4.5.1; `HAVE_CORE=True`. Con la 0.3.0 (2026-12-23), `_core.version()` = `0.3.0`. Linux: compilada e importada en la CI (Ubuntu, Python 3.10–3.13) |
| Lectura y escritura de `.rdic.h5` | h5py 3.16 / HDF5 2.0.0 en Windows (T-05 a T-09) y en la CI: ida y vuelta, `append_frames` atómico, `new_result`, serie sintética completa, reproducibilidad bit a bit |
| CI de GitHub Actions (`.github/workflows/ci.yml`) | En verde en Ubuntu y Windows con Python 3.10–3.13, `RDIC_REQUIRE_CORE=1`, `ctest` y `ruff` (run #66, 2026-12-23, commit `9b436fc`, 0.3.0). Último recuento leído: 762 pasan, 35 omitidos (datos) y 2 deseleccionados (run #58); los registros piden sesión de GitHub |
| Windows, Visual Studio 2026 (D-021), `/fp:precise` | Núcleo C++, `ctest`, extensión y tests Python con `/W4 /permissive- /fp:precise` (T-01 a T-03, T-15; D-021, D-022) |

## 1. Qué cuenta como API pública (D-027)

Cualquier cambio en ella se anota en la sección 8.

1. Módulos `richelieu_dic.core`, `richelieu_dic.synthetic`, `richelieu_dic.io`, `richelieu_dic.dic2d` y `richelieu_dic.stereo`:
   - Todos menos `core` son paquetes: cuentan los nombres exportados en su `__init__` (`__all__`).
   - `core` es un módulo (`core.py`, sin `__init__`): cuentan las funciones y constantes que define sin `_` inicial, es decir, `zncc`, `znssd`, `zncc_ref`, `znssd_ref` y `HAVE_CORE`. Los módulos que importa (`np`) no cuentan.
2. Funciones de `rdic` en `cpp/include/rdic/core.hpp`.
3. Formato `.rdic.h5` (`docs/formato_proyecto.md`) y su versión de formato.
4. Parámetros de cálculo que fija el usuario y sus valores por defecto: los de `dic2d.correlate` (§2.6), desde la T-15 (D-050).

No es API: `richelieu_dic._core` (la extensión; se llama desde `core`, aunque los tests la usan directamente para comparar), todo nombre con `_` inicial (el sufijo `_ref` no es un `_` inicial: las referencias son API y parte del contrato de test) y los submódulos internos de los paquetes (`io.project`, `io.images`, `synthetic.render`, etc.) salvo por lo que exporta su `__init__`. En particular, `FORMAT_NAME` y `FORMAT_VERSION` de `io.project` no son API: el formato sí lo es (punto 3), con su versión en el atributo `format_version` del fichero.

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
- **Forma de las entradas (D-023):** cuenta el número de elementos, no la forma, igual en la referencia NumPy, en `zncc`/`znssd` y en la extensión. Las entradas se recorren aplanadas en orden C (la extensión las convierte a `float64` contiguo en orden C): un array `(4, 4)` y otro `(16,)` se aceptan y dan el mismo valor que los dos aplanados. Con distinto número de elementos, las tres versiones lanzan `ValueError`. Lo fijan los tests `test_*_accepts_different_shapes` y `test_size_mismatch_rejected_everywhere`.
- El GIL se libera durante el cálculo.
- Las sumas usan compensación de Kahan para que el resultado no dependa de la escala de las intensidades.
- Valor de referencia de los tests: `znssd([1,5,2,8,3,9,4,7], [2,4,3,7,3,8,6,6]) = 0,14181298666350162`.
- `rdic::version()` devuelve la versión de CMake (`RDIC_VERSION`). La versión está en **tres sitios** que hay que mantener iguales: `CMakeLists.txt`, `pyproject.toml` y el valor de respaldo de `richelieu_dic.__version__` (`0.3.0+src`). `src/tests/test_version.py` comprueba que coinciden.

## 2.1 Interpolación B-spline: `richelieu_dic.dic2d` (referencia NumPy, T-04) y `rdic::BSplineImage` (T-05)

Primera parte del núcleo 2D (D-038, D-039). Referencia NumPy en `richelieu_dic.dic2d` y versión C++ al final de esta sección.

| Función | Entrada | Salida |
|---|---|---|
| `bspline_prefilter_ref(image, degree=3)` | Imagen 2D de tipo numérico real (`uint8`, `uint16`, `float32`, `float64`…), convertida a `float64` sin reescalar; `degree` 3 o 5 | Coeficientes `float64` de la misma forma |
| `bspline_value_ref(coeffs, x, y, degree=3)` | Coeficientes de `bspline_prefilter_ref` con el mismo grado; `x` (columna) e `y` (fila) en px, que se difunden entre sí | Valores con la forma difundida |
| `bspline_value_grad_ref(coeffs, x, y, degree=3)` | Ídem | Tupla `(f, ∂f/∂x, ∂f/∂y)`, gradiente en DN/px |

- Prefiltro recursivo separable con borde en espejo de muestra entera, como `scipy.ndimage.spline_filter(mode="mirror")`; inicialización causal truncada a `K = ⌈ln(1e-16)/ln|z|⌉` términos, o exacta si el lado tiene ≤ K muestras (D-039).
- Coordenadas según D-016: el centro del píxel `(r, c)` está en `(x = c, y = r)`; en las posiciones enteras se reproduce la imagen.
- Dominio `0 ≤ x ≤ W − 1`, `0 ≤ y ≤ H − 1`. Fuera, o con coordenadas no finitas, valor y gradiente son `NaN` (no se extrapola).
- `ValueError` si el grado no es 3 o 5, si la imagen no es 2D o no es numérica, si tiene NaN o inf, o si algún lado tiene menos de `degree + 1` muestras (también para los coeficientes).
- Cerca del borde el espejo no reproduce la imagen que habría fuera: una rampa tiene un error de 1e-2 por DN/px de pendiente a 2 px del borde (D-039, punto 5).
- Coinciden con `map_coordinates(order=n, mode="mirror", prefilter=False)` hasta ≈ 1e-14 del rango (T-04).

**Versión C++ (T-05).** `rdic::BSplineImage` (cabecera `rdic/bspline.hpp`) y, en Python, `richelieu_dic._core.BSplineImage`. Sigue la referencia NumPy (D-002): coeficientes, valor y gradiente coinciden con ≤ 1e-12 del máximo de cada array (medido: ≈ 7e-15 del rango).

```cpp
namespace rdic {
void bspline_prefilter(double* data, std::size_t rows, std::size_t cols, int degree);  // en el sitio
class BSplineImage {
public:
    BSplineImage(const double* image, std::size_t rows, std::size_t cols, int degree);  // copia y prefiltra
    std::size_t rows() const; std::size_t cols() const; int degree() const;
    const double* coefficients() const;                                // rows × cols, fila a fila
    double value(double x, double y) const;                            // NaN fuera del dominio
    void value_grad(double x, double y, double& f, double& fx, double& fy) const;
    void evaluate(const double* x, const double* y, std::size_t n,
                  double* f, double* fx, double* fy) const;            // fx = fy = nullptr: solo valor
};
}
```

| `_core.BSplineImage` | Entrada | Salida |
|---|---|---|
| `BSplineImage(image, degree=3)` | Imagen 2D de cualquier tipo numérico real (convertida a `float64` contiguo sin reescalar) | Objeto con los coeficientes; el GIL se libera durante el prefiltro |
| `.rows`, `.cols`, `.degree` | — | Forma y grado |
| `.coefficients` | — | Vista `(rows, cols)` de solo lectura que mantiene vivo el objeto |
| `.value(x, y)` | `x`, `y` de **la misma forma** (escalares admitidos); si no, `ValueError` (para difundir, `np.broadcast_arrays`) | Array con esa forma; GIL liberado |
| `.value_grad(x, y)` | Ídem | Tupla `(f, ∂f/∂x, ∂f/∂y)` |

- Mismos errores que la referencia (`std::invalid_argument` en C++, `ValueError` en Python): grado distinto de 3 y 5, imagen no 2D, valores no finitos (se comprueba antes de modificar nada) o lado menor que `degree + 1`.
- La evaluación es `const` y sin estado mutable: un objeto se puede evaluar desde varios hilos a la vez (lo comprueba `test_cpp_thread_safe`).
- Tiempos (Windows, i7-11800H, un hilo; T-05): prefiltro de 4504 × 4504 px en 0,19 s (cúbica) y 0,32 s (quíntica); 10⁶ evaluaciones con gradiente en 0,20 s y 0,32 s.

## 2.2 Funciones de forma: `richelieu_dic.dic2d` (referencia NumPy, T-07)

Parámetros y convenio de D-032: `p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`, con
`d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy` (igual `d_y` con `v`) y `Δ = X − X_c`. El primer orden
usa los 6 primeros. Cuando `order` es opcional, se deduce de la longitud de `p` (6 o 12).

| Función | Entrada | Salida |
|---|---|---|
| `n_params(order)` | 1 o 2 | 6 o 12 |
| `displacement_ref(p, dx, dy, order=None)` | `p` 1D; `dx`, `dy` arrays (se difunden) | `(d_x, d_y)` |
| `warp_matrix_ref(p, order=None)` | `p` 1D | Matriz 3 × 3 sobre `(Δx, Δy, 1)` (exacta) o 6 × 6 sobre `(Δx², Δx·Δy, Δy², Δx, Δy, 1)`, truncada en grado 2 (A.4) |
| `params_from_matrix_ref(M, order)` | Matriz 3 × 3 o 6 × 6 | `p` (lee las filas de `x'` e `y'`) |
| `compose_inverse_update_ref(p, dp, order=None)` | `p`, `dp` 1D del mismo orden | `p ∘ dp⁻¹` = `M(p)·M(dp)⁻¹`; exacta en primer orden, truncada en segundo (D-042) |
| `params_from_deformation(deformation, X, Y, order)` | Deformación del generador; puntos de referencia `X`, `Y` (se difunden) | Array `X.shape + (6,)` o `+ (12,)`: verdad de referencia por POI. En orden 2 usa `deformation.hess` |

- Errores (`ValueError`): orden distinto de 1 y 2 (también `bool`), `p` con otra longitud o no 1D, `p` y `dp` de
  órdenes distintos, matriz de forma incorrecta y `W(dp)` no invertible (`|det(I + ∇d(0; dp))| ≤ 1e-12` o no finito).
- La composición de segundo orden trunca en grado 2: su error es proporcional al producto de las partes cuadráticas
  de `p` y `dp` (≈ 2,6e-5 px en el borde de un subset de 25 px con valores típicos), es exacta si `dp` es de primer
  orden y nula con `dp = 0`, así que no cambia el punto fijo del IC-GN (D-042).

## 2.3 IC-GN: `richelieu_dic.dic2d` (referencia NumPy, T-08)

```python
icgn_ref(ref, cur, x, y, p0, *, subset=25, order=1, degree=3, tol=1e-4, max_iter=35,
         nan_on_failure=True) -> IcgnResult
```

- `ref`, `cur`: imágenes 2D de la misma forma; se convierten a `float64` sin reescalar y se prefiltran una vez
  (B-spline de grado `degree`, 3 o 5).
- `x` (columna), `y` (fila): POI de la referencia, escalares o vectores 1D, enteros o no. `p0`: valor inicial,
  `(n,)` (común a todos) o `(N, n)`, con `n` = 6 (orden 1) o 12 (orden 2) y el orden de D-032.
- `subset`: lado impar ≥ 5 px. `tol` ≥ 0: norma de A.5 de `Δp` (cambio de desplazamiento en el borde del subset,
  px); con `tol = 0` se hacen exactamente `max_iter` actualizaciones. `max_iter`: número máximo de actualizaciones.
  Valores por defecto: D-045 (T-10; `max_iter` era 20).
- `nan_on_failure=True` (T-09): con `False`, si el estado no es 0, `p` es la última calculada (`p0` si el fallo es
  anterior a la primera actualización) y, con estado 1, también `znssd` y `sigma_formal`. Para diagnóstico.
- `IcgnResult` (dataclass congelada): `p` `(N, n)`, `znssd` `(N,)` (en [0, 4], igual a `core.znssd_ref` de los
  subsets con la `p` final), `iterations` `(N,)` `int16`, `status` `(N,)` `uint8` y `sigma_formal` `(N, n)`
  (`√diag(s²·H⁻¹)`; no es la incertidumbre total, A.10).
- Estados: `0` convergido · `1` sin converger en `max_iter` · `2` Hessiana singular · `3` fuera de la imagen o a
  menos de 6 px (cúbica) o 10 px (quíntica) del borde (D-041) · `4` subset constante (referencia o deformado) ·
  `7` divergencia o valores no finitos (‖p − p₀‖ > `subset` px). El `5` y el `6` los asigna la correlación
  completa. Con estado distinto de 0, `p`, `znssd` y `sigma_formal` son `NaN`; los casos degenerados no lanzan
  excepción. Cada POI es independiente del lote (D-038).
- Errores (`ValueError`): subset par, < 5 o no entero; orden distinto de 1 y 2; grado distinto de 3 y 5; `tol` no
  positivo o no finito; `max_iter` no entero ≥ 1; imágenes no 2D o de formas distintas; `x`, `y` de más de una
  dimensión; `p0` de otra longitud o con otro número de filas.
- Algoritmo (D-043): Gauss-Newton compuesto inverso con el jacobiano centrado y proyectado ortogonalmente a la
  referencia normalizada; 3–4 iteraciones desde 0,5 px con la imagen analítica de T-08.
- `richelieu_dic.dic2d.icgn.fagn_ref` (Gauss-Newton aditivo directo) es solo un oráculo de tests: no es API.

**Versión C++ (T-09).** `rdic::icgn` (un POI) e `rdic::icgn_batch` (lote secuencial, sin estado compartido), con
`rdic::IcgnOptions` (`subset`, `order`, `tol`, `max_iter`, `nan_on_failure`) e `rdic::icgn_check`, en
`rdic/icgn.hpp`; funciones de forma en `rdic/shape.hpp` (`n_params`, `displacement`, `warp_matrix`,
`params_from_matrix`, `compose_inverse_update`). En Python, `_core.icgn_batch(ref, cur, x, y, p0, subset=25,
order=1, tol=1e-4, max_iter=35, nan_on_failure=True)` con `ref` y `cur` objetos `_core.BSplineImage` del mismo
grado y forma, `x`, `y` 1D y `p0` `(N, n)`; devuelve `(p, znssd, iterations, status, sigma_formal)` y libera el
GIL. No es API (D-027): la usará `correlate`. Sigue la referencia: con 5 iteraciones fijas, ‖s·Δp‖∞ ≤ 1,3e-14 y
ZNSSD con rel ≤ 1e-12 (D-044 si es casi nula); cada POI idéntico bit a bit en cualquier lote. Tiempo: 0,2–0,4 ms
por POI en un hilo (i7-11800H; subset 25).

## 2.4 Estimación inicial: `richelieu_dic.dic2d` (T-11)

```python
estimate_seed(ref, cur, x, y, *, subset=25, order=1, degree=3, search=None, zncc_min=0.8, tol=1e-4,
              max_iter=35, ransac_seed=0) -> SeedResult
```

- Valor inicial del IC-GN en la semilla `(x, y)`, POI **entero** de la referencia, sin intervención del usuario
  (Anexo A.6, D-046). Primero ZNCC por FFT (plantilla del tamaño del subset, búsqueda de semiancho `search`, por
  defecto ¼ del lado mayor de la imagen); si la razón de máximos es < 1,2 o el IC-GN no la acepta, afín por
  características (SIFT y RANSAC con `ransac_seed`, sobre recortes locales: primero 128 px alrededor del POI y, si no
  basta, `search`; D-062). Una estimación se acepta si el IC-GN desde ella converge (`status = 0`) con
  ZNCC = 1 − ZNSSD/2 ≥ `zncc_min`.
- En 4504 × 4504 px (i7-11800H): 9 s y ≈ 5,2 GiB si hace falta la vía por características; 48 s si ninguna da semilla.
- `SeedResult` (dataclass congelada): `x`, `y`, `p0` (estimación, `(n,)`), `method` (`"fft"` o `"features"`),
  `quality` (razón de máximos o número de parejas coherentes), `p`, `znssd` e `iterations` (IC-GN desde `p0`).
- `SeedError` (subclase de `RuntimeError`): ningún método da una estimación aceptable (sin textura, imagen sin
  relación, desplazamiento fuera de la búsqueda); el mensaje da el motivo de cada intento. Nunca se devuelve un
  valor falso.
- Errores (`ValueError`): imágenes no 2D, con valores no finitos o de formas distintas; `x`, `y` no enteros o
  con el subset fuera de la imagen; subset par o < 5; orden distinto de 1 y 2; grado distinto de 3 y 5;
  `zncc_min` fuera de [−1, 1]; `search` no entero ≥ 1.
- Necesita OpenCV (`opencv-python-headless`), que solo se usa para detectar características sobre una copia a
  8 bit; nunca se mide con ella. Es determinista: misma salida en dos procesos y con cualquier número de hilos.
- `richelieu_dic.dic2d.initial` contiene además `zncc_fft`, `estimate_translation_fft`,
  `estimate_affine_features`, `affine_to_params`, `sssig` y `choose_seed` (elección del punto semilla por SSSIG
  entre candidatos). No son API (D-027): las usará la T-12 y pueden cambiar.

## 2.5 Rejilla y propagación: `richelieu_dic.dic2d.propagation` (T-12; no es API todavía)

```python
make_grid(shape, *, subset=25, step=8, degree=3, roi=None, grid_origin=None) -> Grid
propagate_ref(ref, cur, grid, seeds, seed_p0, *, subset=25, order=1, degree=3, tol=1e-4, max_iter=35,
              zncc_min=0.8) -> PropagationResult
propagate(...)                     # misma firma; núcleo C++ si está compilado
auto_seeds(ref, cur, grid, *, subset=25, order=1, degree=3, zncc_min=0.8, max_tries=20, skip=(), search=None,
           ransac_seed=0) -> (seeds, seed_p0, [SeedResult])
component_labels(grid) -> ndarray  # componente conexa a 4 de cada POI elegible (0 si no lo es)
transfer_params(p, dx, dy, order=None) -> ndarray
```

- **No se exporta** desde `dic2d/__init__` (D-047): la API de la correlación completa (`correlate`,
  `Dic2DResult`) es de la T-15, que la construirá sobre estas funciones. Pueden cambiar hasta entonces.
- `Grid` (dataclass congelada): `x`, `y` `(N,)` en orden de filas, `shape = (ny, nx)`, `step`, `origin` (primer
  POI) y `eligible` `(N,)`. POI en `x₀ + i·step` dentro de `[M + m, W − 1 − M − m]` (`M = subset // 2`, `m` el
  margen de D-041); por defecto `(x₀, y₀) = (0, 0)`. `roi`: máscara de la forma de la imagen; elegible = centro
  dentro.
- `propagate_ref`: semillas = índices de la rejilla (únicos y elegibles) con su `p0` `(S, n)`; montículo por
  `(ZNSSD, índice)`, vecinos a 4, cada POI una sola vez, valor inicial = `transfer_params` del padre. Aceptado:
  estado 0 y ZNCC ≥ `zncc_min`. `PropagationResult`: `p`, `znssd`, `iterations`, `status`, `sigma_formal` en el
  orden de la rejilla. Estado 5: `p` y `sigma_formal` `NaN`, `znssd` e `iterations` conservados; estado 6: todo
  `NaN` y 0 iteraciones. El orden de las semillas no cambia el resultado.
- `auto_seeds`: una semilla por componente conexa (de mayor a menor); candidatos por SSSIG decreciente con
  `estimate_seed` (§2.4), como mucho `max_tries`; `skip`: índices cuya componente ya tiene semilla.
- Errores: `ValueError` con semillas repetidas, fuera de la rejilla o no elegibles, `seed_p0` de otra forma,
  imágenes de formas distintas, rejilla de otro subset o grado, `zncc_min` fuera de [−1, 1], paso < 1, origen no
  entero, ROI de otra forma o imagen en la que no cabe ningún POI; `TypeError` si `grid` no es un `Grid`.

**Versión C++ (T-12).** `rdic::propagate`, `rdic::propagation_check`, `rdic::transfer_params`, `rdic::GridSpec` y
`rdic::PropagationOptions` en `rdic/propagation.hpp`; estados `kLowZncc` (5) y `kUnreached` (6) en `IcgnStatus`.
En Python, `_core.propagate(ref, cur, x0, y0, step, nx, ny, eligible, seeds, seed_p0, subset=25, order=1,
tol=1e-4, max_iter=35, zncc_min=0.8)` y `_core.transfer_params(p, dx, dy)`, con el GIL liberado; no son API
(D-027). Igual a la referencia a ≤ 9e-15 (‖s·Δp‖) con los mismos estados e iteraciones. ≈ 0,2 ms por POI en un
hilo (i7-11800H).

## 2.6 Correlación 2D: `richelieu_dic.dic2d` (T-15; API pública)

```python
correlate(ref, cur, roi=None, *, subset=25, step=8, order=1, degree=3, seeds=None, initial=None,
          zncc_min=0.8, tol=1e-4, max_iter=35, grid_origin=None) -> Dic2DResult
vsg(subset, step, window) -> int     # (window − 1)·step + subset; vsg(25, 8, 7) == 73, vsg(21, 4, 5) == 37
```

**Los parámetros de cálculo y sus valores por defecto son API desde la T-15 (D-027, punto 4; D-050)**: todo cambio
se anota en §8. Valores vigentes: `subset = 25`, `step = 8`, `order = 1`, `degree = 3` (B-spline cúbica),
`zncc_min = 0.8` (provisional, T-19), `tol = 1e-4` px y `max_iter = 35` (D-045); internos que se registran en
`parameters`: 20 intentos por componente para las semillas automáticas (D-047).

- `ref`, `cur`: imágenes 2D `uint8`, `uint16`, `float32` o `float64` de la misma forma; pasan a `float64` **sin
  reescalar**. `TypeError` con otro tipo; `ValueError` con otra dimensión, otra forma o valores no finitos.
- `roi`: `None` o máscara `bool` de la forma de la imagen; un POI se calcula si su centro está dentro, y su
  subset usa todos sus píxeles (D-038). `ValueError` si no es booleana o tiene otra forma.
- `order`: 1 (6 parámetros) o 2 (12), orden de D-032. `degree`: 3 o 5 (sustituye al `interpolant` de la
  propuesta).
- Rejilla anclada (§2.5, D-038, D-041): POI en `x₀ + i·step` dentro del margen; `grid_origin` es el ancla (por
  defecto, múltiplos del paso desde el píxel (0, 0)).
- `seeds`: `None` o puntos `(x, y)`. Cada uno va al POI más cercano (empate: el de menor índice), que debe estar
  a ≤ `step` y dentro de la ROI; dos puntos en el mismo POI → `ValueError`. Su valor inicial lo da
  `estimate_seed` (§2.4; `SeedError` si falla). Las componentes conexas de la ROI sin semilla dada reciben una
  automática (D-047).
- `initial`: `None` o el `Dic2DResult` del estado anterior de una serie, con la misma rejilla y el mismo orden
  (`ValueError` si no; `TypeError` si no es un `Dic2DResult`). El IC-GN parte de su `p` en los POI que
  convergieron.
  - **Semillas** (D-057): los que convergen (estado 0 y ZNCC ≥ `zncc_min`) a no más del radio de convergencia de
    D-045 de su valor anterior.
  - **Mayoría:** solo en las componentes conexas donde son al menos la mitad de los candidatos. En las demás se
    buscan semillas automáticas y, si no se encuentra ninguna, vuelven las de `initial` que cumplen el radio.
  - La propagación llega a los demás POI. La referencia no cambia (actualizarla es de la etapa 6).
  - Con imágenes que cambian poco entre estados no acelera (más iteraciones que desde un vecino). Sirve cuando las
    semillas automáticas fallan, por ejemplo con mucha deformación acumulada.
- Otros errores: `subset` par o < 5, `step` < 1, `order` ∉ {1, 2}, `degree` ∉ {3, 5}, `zncc_min` ∉ [−1, 1],
  `tol` < 0 o no finito, `max_iter` < 1 o no entero, `grid_origin` no entero → `ValueError`.

`Dic2DResult` (dataclass): `x`, `y` `(N,)` en orden de filas; `p` y `sigma_formal` `(N, 6|12)`; `znssd`,
`iterations` `(N,)`; `status` `(N,)` `uint8` (A.7; `p = NaN` si no es 0); `grid_shape = (ny, nx)`; `roi`;
`parameters`; propiedades `u`, `v` (vistas de `p`) y `order`. `parameters` tiene el valor efectivo de todas las
opciones: las 8 de `DIC2D_PARAMETERS` (§4.2; `grid_origin` = primer POI), `seeds` (POI usados o `None`),
`auto_seeds` (`x`, `y` y `method` de cada semilla automática), `initial` (bool), `initial_sha256` (huella del
resultado inicial o `None`; D-060), `seed_max_tries` y `roi` (bool). `sha256() -> str`: huella de `x`, `y`, `p` y
`status`, que no cambia al guardar y leer. `to_project(project, inputs) -> str` guarda con `Project.add_dic2d_result` (D-049);
`Dic2DResult.from_project(project, name)` lo lee.

Medido (192 × 192 px, ruido de la cámara por defecto): 0,07 s por par; error RMS de `(u, v)` 0,007 px con orden 1
y 0,014 px con orden 2 (máximo 0,020 y 0,036 px).

## 2.7 Gradiente por ajuste de plano: `richelieu_dic.dic2d.strain` (T-16; no es API)

No se exporta desde `dic2d`: la API de deformaciones es de la etapa 5, que puede usar esta función como `_ref`.
Sirve para medir el ruido y el sesgo de deformación de la etapa 2 (C-5, T-20). D-051.

```python
plane_fit_gradient_ref(result: Dic2DResult, n_w: int, *, scale: float | None = None) -> PlaneFitGradient
```

- Ventana de `n_w × n_w` POI centrada en cada POI (`n_w` impar ≥ 3 y no mayor que la rejilla). Mínimos
  cuadrados con pesos uniformes de `u ≈ a + b·(X − X_c) + c·(Y − Y_c)` y lo mismo con `v`; solo usa `u` y `v`,
  también con orden 2.
- `NaN` donde la ventana no está completa: borde de `(n_w − 1)/2` POI, o algún POI con `status ≠ 0` (se
  enmascara por el estado aunque `p` sea finito).
- `scale` (mm/px, finita y > 0) solo sirve para el VSG en mm.
- Errores: `TypeError` si `result` no es un `Dic2DResult`; `ValueError` si `n_w` o `scale` no valen o si la
  rejilla no es regular (`x = x₀ + j·step`, `y = y₀ + i·step` con el `step` de `parameters`).

`PlaneFitGradient` (dataclass): `x`, `y`; `H` `(N, 2, 2)` = `[[∂u/∂X, ∂u/∂Y], [∂v/∂X, ∂v/∂Y]]` (adimensional);
`valid` `(N,)`; `grid_shape`, `window`, `step`, `subset`; `vsg_px = (window − 1)·step + subset` y `vsg_mm` (o
`None`). `tensors()` devuelve `synthetic.strain_tensors(H)` (`green_lagrange`, `hencky`, `engineering`) con
`NaN` en los POI no válidos.

Medido: exacta (≤ 1e-12) con campos afines; con ruido blanco de 0,01 px, σ = 88–90 µε con paso 8 y ventana 7
(fórmula de la Etapa 0: 89,3 µε) y 346–358 µε con paso 4 y ventana 5 (353,6 µε); con `correlate` en 256 × 256 px
y afín de 1 %, sesgo ≤ 27 µε y σ 89–102 µε (VSG 73 px).

## 2.8 Calidad del speckle: `richelieu_dic.dic2d.mig` (T-17; API pública)

```python
mig(image, roi=None) -> float                 # DN/px de la imagen
mig_12bit(value, bit_depth) -> float          # value·4095/(2^bit_depth − 1)
```

- Gradiente medio de intensidad de Pan, Lu y Xie (2010, ec. 5): media de `√(f_x² + f_y²)` con diferencias
  centrales, `f_x = (f[i, j+1] − f[i, j−1])/2` y `f_y = (f[i+1, j] − f[i−1, j])/2`, sobre los píxeles interiores
  (sin el borde de 1 px). D-052.
- `roi`: `None` o máscara `bool` de la forma de la imagen; cuentan los píxeles que están dentro con sus cuatro
  vecinos (el borde de la ROI con el fondo no cuenta).
- Imágenes `uint8`, `uint16`, `float32` o `float64`, 2D, ≥ 3 × 3, finitas; pasan a `float64` sin reescalar.
  `TypeError` con otro tipo; `ValueError` con otra dimensión, tamaño, valores no finitos, ROI de otra forma o no
  booleana, o ROI sin ningún píxel interior.
- `mig_12bit`: para comparar el MIG de imágenes de 8 bit (DIC Challenge) con las propias de 12 bit. `ValueError` si
  `bit_depth` no es un entero en [1, 16].

Umbral de R-S5 (D-066; E-9 y E-16, `validacion_etapa2.md` §12 y §14): `MIG/σ_ruido ≥ 3,9` para σ_u ≤ 0,02 px con subset 25
(110 DN/px con la cámara sintética por defecto). Confirmado con
imágenes reales de las DMK 38UX541 en la T-26.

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
- `SpecklePattern`: `centers (N, 2)` en columnas `(x, y)`, `sigmas (N,)`, `amplitudes (N,)`, `domain`, `i_white`, `i_black`; métodos `n`, `evaluate(X, Y)` (fuerza bruta), `intensity_from_density(S)`, `to_dict()` y, desde la T-13, el classmethod `from_dict(d)`, que acepta las listas de `to_dict` o arrays NumPy, copia a `float64` y valida formas y valores (`ValueError`; D-048). `from_dict(to_dict(p))` da imágenes idénticas bit a bit.

### 3.3 Deformaciones

Todas implementan `displacement(X, Y)`, `grad(X, Y)`, `hess(X, Y)` (segundas derivadas, forma `(..., 2, 2, 2)`, `S[..., i, j, k] = ∂²u_i/∂X_j∂X_k`; desde T-07), `describe()`, `max_stretch(domain=None)` (`domain = (x0, x1, y0, y1)`, rectángulo de referencia de la cota; desde la T-13, D-048), `forward(X, Y)` e `inverse(x, y, tol=1e-10, max_iter=50)` (Newton; `RuntimeError` si no converge o si `det F ≤ 0`). Se suman con `+` (`Superposition`).

| Clase | Parámetros |
|---|---|
| `Translation(ux=0.0, uy=0.0)` | Traslación rígida, px |
| `Affine(F=I, center=(0, 0), t=(0, 0))` | `x = c + F (X − c) + t`. `ValueError` si `det F ≤ 0` |
| `Affine.from_strain(exx=0, eyy=0, exy=0, rotation=0, center=(0, 0), t=(0, 0))` | `F = R U`, con `U = I + ε` y `ε` simétrica (`exy = γ/2`); `rotation` en radianes, positivo de `+x` hacia `+y` (D-026) |
| `Affine.rotation(angle, center=(0, 0))` | Rotación rígida de `angle` radianes alrededor de `center` |
| `Sinusoidal(amplitude=0.1, wavelength=50.0, component="x", along="x", phase=0.0)` | `u_c = A sin(2π s/λ + φ)`; para medir la resolución espacial |
| `Superposition(parts)` | Suma de campos de desplazamiento, **todos evaluados en `X`** (no es composición) |
| `Quadratic(p, center=(0, 0))` | Polinomio de segundo orden alrededor de `center` (T-13, D-048): `p` son los 12 coeficientes de DE-3, `(u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`, valor y derivadas en `center`, con ½ en los cuadrados. `ValueError` si `p` no son 12 valores finitos o `det F(center) ≤ 0`. `max_stretch` necesita el dominio |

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

### 3.5 Placa de círculos vista por las dos cámaras (etapa 3, T-07, D-077)

Longitudes en mm e imagen en px. La pose de la placa es `(rvec, t)`, con `X1 = R(rvec)·X_placa + t`. El par son los 24 parámetros de `stereo.CAMERA_PARAM_NAMES`; los intrínsecos de una cámara, sus 9 valores en ese orden.

| Nombre | Descripción |
|---|---|
| `Plate(points, diameters)` | Placa real: centros `(n, 3)` y diámetros `(n,)`. Cada círculo es paralelo a `Z = 0` |
| `Plate.from_pattern(pattern=None, *, scale=(0, 0), arrow=0.0, position_sigma=0.0, rng=None)` | A partir de `CirclePattern`, con alargamiento relativo en X y en Y, flecha (el centro a `Z = arrow`, las esquinas a 0) y σ de posición. `position_sigma` pide `rng` |
| `Lens(focal_length=35.0, f_number=8.0, focus_distance=1000.0, pixel_size=0.00274)` | Óptica (D-072). `blur_diameter(depth)`: diámetro del círculo de confusión, px |
| `project_plate(plate, intrinsics, rvec, T, shape)` | Verdad de una vista, `PlateView`: `centers`, `centroids`, `depth` y `visible` (círculo entero dentro de la imagen) |
| `render_plate_irradiance(plate, intrinsics, rvec, T, shape, camera, lens=None, i_white=0.58, i_black=0.07)` | Imagen ideal sin ruido, `float64`, fracción del pozo lleno |
| `render_plate_pair(plate, params, pose, shape, camera, lens=None, *, seed, view=0, noise=True, i_white=0.58, i_black=0.07)` | Las dos imágenes `uint16`. El ruido depende solo de `seed`, `view` y la cámara: una vista no cambia si se alarga la serie |
| `plate_series_truth(plate, params, poses, shape, camera, lens=None, *, seed, i_white=0.58, i_black=0.07)` | Diccionario apto para JSON con todo lo necesario para repetir la serie y la verdad de cada vista |

- **`centers` y `centroids` no son lo mismo:** el primero es la proyección del centro del círculo; el segundo, el centroide de su imagen, que es lo que ve un detector. En la E-17 difieren hasta 0,071 px. Un detector se compara con `centroids`.
- **Desenfoque:** gaussiana de `σ² = psf_sigma² + (diámetro/4)²`, según la profundidad de cada punto, también dentro de cada círculo (a primer orden). Sin `lens`, solo `psf_sigma`, que debe ser positivo. `camera.supersample` no se usa.
- **`ValueError`** si la placa se ve por detrás, está detrás de la cámara o algún círculo no se puede proyectar, aunque quede fuera de la imagen.
- **No incluye** bordes de la placa, flecha dibujada ni texto, luz desigual ni la no linealidad de la cámara. No sirve para probar si un detector confunde otros objetos con círculos.
- **Error del generador** (E-17): ≤ 1,4e-5 px en el centro. Una imagen de 4504 × 4504 px con ruido, ≈ 4 s; pico de 371 MB por par.

### 3.6 Superficie con speckle vista por una cámara (etapa 3, T-14, D-079)

`SurfaceView(intrinsics, rvec, T, scale, curvature=(0, 0), origin=(0, 0))` es una `Deformation` (§3.3): lleva coordenadas de la superficie a píxeles de la imagen, y sirve en `render_image` y en `deformation_from_dict`.

| Argumento | Descripción |
|---|---|
| `intrinsics` | Los 9 de una cámara, en el orden de `stereo.CAMERA_PARAM_NAMES` |
| `rvec`, `T` | Pose, `X_c = R(rvec)·X + T`, en rad y mm. El eje Z de la superficie se aleja de la cámara |
| `scale` | mm por unidad de referencia. El speckle se define en `(X, Y)/scale`; con `Z/f`, una unidad es ≈ 1 px |
| `curvature` | `(κx, κy)`, 1/mm: `Z = ½(κx·X² + κy·Y²)`. Positivas, convexa hacia la cámara; `1/κ` es el radio en el origen. Es un paraboloide, no un cilindro ni una esfera exactos |
| `origin` | Píxel del sensor que es el (0, 0) de la imagen, para generar solo una ventana |

- **Par estéreo:** dos vistas de la misma superficie, con la misma `scale` y `curvature`. La correspondencia exacta es `v2.forward(*v1.inverse(x, y))`; para la geometría hay que sumar `origin` a cada imagen.
- `points(X, Y)` y `camera_points(X, Y)`: puntos `(..., 3)` en mm, en el marco de la superficie y en el de la cámara.
- `inverse` es exacta (corte del rayo con la superficie), sin Newton. `max_stretch` necesita `domain`. `hess` no está implementado (`NotImplementedError`).
- **`ValueError`** si un argumento no es válido, si un punto está detrás de la cámara, si la superficie se ve por detrás o si un píxel no la ve.
- **No comprueba** si una parte de la superficie tapa a otra. **No incluye** desenfoque por profundidad, brillos ni sombras.
- Ida y vuelta en las escenas de la T-14: 3e-12 px.

## 4. Entrada y salida: `richelieu_dic.io`

### 4.1 TIFF

- `save_tiff(path, image, metadata=None)`: solo `uint16` (`TypeError` en otro caso). Compresión zlib sin pérdidas. Metadatos como JSON ASCII en `ImageDescription`.
- `load_tiff(path)` devuelve `(imagen, metadatos)`; si la descripción no es JSON, `{"description": texto}`.
- `image_sha256(image)` (T-14, D-049): huella SHA-256 hexadecimal de `dtype.str`, la forma y los bytes en orden C y little-endian, así que no depende del orden de bytes del array (T-30, D-064). No necesita h5py.
- `load_camera_tiff(path, bit_shift=4)` (T-30, D-064) devuelve `(imagen, meta)`. La imagen es `<u2`, en 0–4095. El fichero no se modifica.
  - `meta`: `compression` (nombre TIFF, p. ej. `"LZW"`), `byteorder` (`"big-endian"` o `"little-endian"`), `pixel_format = "Mono16"`, `bit_shift`, `bit_depth = 12` y `file_sha256` (huella de los bytes del fichero). Los ajustes de la cámara no están: sus TIFF no los guardan.
  - `TypeError` si los píxeles no son uint16. `ValueError` si el fichero tiene varias páginas o varias muestras por píxel, si algún píxel tiene bits bajos distintos de 0, si algún valor no cabe en 12 bit o si `bit_shift` no es un entero de 0 a 4.
  - Necesita `imagecodecs`, que es dependencia del paquete.
  - La cámara satura en 4094, no en 4095 (D-064).
- Las imágenes de la cámara son TIFF Mono16, LZW y big-endian, con los 12 bit en los bits altos (D-063, D-064). Se leen con `load_camera_tiff`. `load_tiff` también las abre, pero sin normalizar (0–65 520). La compresión zlib es solo la de `save_tiff`.

### 4.2 `Project` (formato `.rdic.h5` 0.3, abre también la 0.1 y la 0.2; ver `docs/formato_proyecto.md`)

| Método | Descripción |
|---|---|
| `Project.create(path, description="", overwrite=False)` | Crea el fichero. `FileExistsError` si existe y no hay `overwrite` |
| `Project.open(path, mode="r")` | `ValueError` si no es un proyecto de richelieu_dic o si la versión mayor del formato difiere. **Para escribir hay que pasar `mode="r+"`** |
| `close()`, gestor de contexto | |
| `add_camera(name, **attrs)` | Grupo de cámara con atributos libres |
| `append_frames(camera, frames, timestamps=None)` | `(N, H, W)` o `(H, W)`, `uint16`. `KeyError` si la cámara no está registrada; `TypeError` si no es `uint16`; `ValueError` si `frames` no tiene 2 o 3 dimensiones, si el tamaño difiere de la serie o si `timestamps` no tiene forma `(N,)` o no es convertible a `float64`. Sin marcas de tiempo se guarda NaN. Todo se valida antes de escribir: tras una excepción el fichero queda como estaba (D-024) |
| `n_frames(camera)`, `frame(camera, index)` | |
| `set_signal(name, values, unit, time=None)` | Señal de la máquina; sustituye la anterior del mismo nombre |
| `set_ground_truth(frame_index, deformation, generator)` | Diccionarios guardados como JSON |
| `ground_truth(frame_index)` | Devuelve `(deformation, generator)` |
| `new_result(kind, parameters, inputs=None)` | Crea `/results/<kind>_<nnn>` con parámetros, entradas y procedencia (versiones de software, Python, NumPy, SciPy y OpenCV, `core` y fecha UTC; D-060); devuelve el grupo. `nnn` = mayor índice existente de ese `kind` + 1 (0 si no hay); los nombres que no siguen `<kind>_<nnn>` se ignoran. Desde la T-14 serializa antes de crear el grupo: `TypeError` sin dejar nada si no es JSON |
| `add_dic2d_result(*, x, y, p, znssd, iterations, status, sigma_formal, grid_shape, parameters, inputs, roi=None)` | (T-14) Guarda un resultado 2D en `/results/dic2d_<nnn>` (Anexo A.8) y devuelve el nombre. Tipos: `float64`, `iterations` `int16`, `status` `uint8`, `roi` `bool`. `ValueError` si: falta alguna clave de `DIC2D_PARAMETERS` o vale `None`; `order` no es 1 o 2 o no casa con el ancho de `p` y `sigma_formal`; las formas no son `(N,)`/`(N, 6·order)` con `N = ny·nx`; `x`, `y` no son la rejilla de `grid_origin`, `step` y `grid_shape` en orden de filas; `iterations` no es entero en [0, 32767]; `status` no es entero en [0, 7]; `roi` no es booleana 2D; `parameters` no es serializable; `inputs` no tiene `camera`, `frames = [ref, cur]` y `sha256` (dos hexadecimales de 64) o, si la cámara tiene imágenes en el proyecto, un índice no existe o una huella no coincide. `TypeError` si `parameters` o `inputs` no son `dict`. Todo se valida antes de escribir y un fallo de HDF5 a medias borra el grupo: el fichero queda como estaba |
| `dic2d_result(name)` | (T-14) `dict` con `x`, `y`, `p`, `znssd`, `iterations`, `status`, `sigma_formal` (con su tipo), `roi` (o `None`), `grid_shape` (tupla), `parameters`, `inputs`, `provenance` y `name`. `ValueError` si el grupo no es `dic2d` |
| `results(kind=None)` | (T-14) Nombres de los resultados (de ese `kind`), ordenados |
| `frame_sha256(camera, index)` | (T-14) `image_sha256` de una imagen guardada |
| `set_pattern(pattern, overwrite=False)`, `pattern()` | (T-14) Patrón de speckle completo en `/ground_truth/pattern` (datasets). `ValueError` si ya hay uno y no `overwrite`, o si el patrón no es válido (`SpecklePattern.from_dict`). El nuevo se escribe en un grupo temporal y luego sustituye al anterior. `pattern()` devuelve un `SpecklePattern` o `None` |
| `set_calibration(calibration, overwrite=False)`, `calibration()` | (Etapa 3, T-05, D-076) Guarda una `StereoCalibration` con su escala en `/calibration/stereo` y la devuelve (`None` si no hay). `ValueError` si ya hay una y no `overwrite`, o si la huella no coincide al leer. Al leer se repiten los avisos de `load_calibration`. Una escritura que falla deja el fichero como estaba |

Constantes: `FORMAT_NAME = "richelieu_dic"`, `FORMAT_VERSION = "0.3"` (`"0.2"` en la versión 0.3.0), `DIC2D_PARAMETERS = ("subset", "step", "order", "degree", "tol", "max_iter", "zncc_min", "grid_origin")`.

Observaciones (los tests de `Project` pasan en Windows con h5py 3.16 / HDF5 2.0.0 desde el 2026-12-08, T-05):
- Resuelto (T-06, D-024): `append_frames` escribía las imágenes antes de comprobar `timestamps`; una longitud distinta de `N` dejaba la serie de tiempos desajustada y un escalar se repetía en las `N` imágenes.
- La compatibilidad solo compara la versión mayor del formato; con la mayor en 0, cualquier `0.y` se abre.
- Resuelto (T-07): `new_result` numeraba contando los grupos con prefijo `<kind>_` (incluidos los de otro `kind` como `<kind>_x_005`); tras borrar uno intentaba crear un nombre existente y h5py fallaba.
- Una serie sintética completa (referencia + 3 estados) hace el viaje de ida y vuelta: imágenes idénticas y verdad de referencia reconstruida con `deformation_from_dict` (`test_project_synthetic.py`, T-08).
- Resuelto (T-14): `new_result` creaba el grupo antes de serializar `parameters`; con un valor no serializable dejaba un grupo vacío.
- Resuelto (T-14): `open` cerraba el fichero antes de leer la versión para el mensaje de error y lanzaba `KeyError` en vez de `ValueError` con una versión mayor distinta.
- Un fichero 0.1 o 0.2 admite resultados 2D, patrón y calibración, y conserva su `format_version`.

## 5. Entrada desde richelieu_calibration

El `.npz` de calibración se lee con `stereo.load_calibration` (etapa 3, T-05; §5.3). El contrato está decidido en D-020 y D-071. **El formato 2 todavía no lo exporta richelieu_calibration** (T-12): el lector solo está probado con ficheros sintéticos de ese formato. Lo que se pide a richelieu_calibration, con su aceptación, está en `docs/requisitos_calibracion.md`. Referencia: commit `4dbd5be` de richelieu_calibration (2.4.1 publicada, 2.5.0 en desarrollo). Si hay duda, manda su `docs/`.

### 5.1 Formato 1 (richelieu_calibration 2.4.x)

Claves necesarias para triangular. No han cambiado de nombre, forma ni valor desde la 2.3.0:

| Clave | Forma | Unidad | Nota |
|---|---|---|---|
| `mtx1`, `mtx2` | `(3, 3)` | px | Intrínsecos refinados tras el estéreo |
| `dist1`, `dist2` | `(1, 5)` | — | Orden `k1, k2, p1, p2, k3` |
| `R` | `(3, 3)` | — | `X2 = R·X1 + T`, marco de la cámara 1 (izquierda) |
| `T` | `(3, 1)` | mm | Se espera `T_x < 0` |
| `image_size` | `(2,)` int32 | px | `(ancho, alto)` |
| `format_version` | escalar int32 | — | `1` o `2`. Si falta, el fichero es anterior a la 2.4.0 y se rechaza |
| `image_set_sha256` | escalar str | — | Huella del conjunto de pares usado en el ajuste estéreo |
| `richelieu_version` | escalar str | — | Versión de la aplicación, **no** del formato |

### 5.2 Formato 2: claves nuevas (D-071)

Mantiene las del formato 1 y añade:

| Clave | Forma y tipo | Unidad | Contenido | Si falta |
| --- | --- | --- | --- | --- |
| `camera_param_names` | `(24,)` str | — | Nombres, en este orden: `fx1 fy1 cx1 cy1 k1_1 k2_1 p1_1 p2_1 k3_1`, `fx2 fy2 cx2 cy2 k1_2 k2_2 p1_2 p2_2 k3_2`, `rx ry rz`, `tx ty tz` | error |
| `camera_params` | `(24,)` float64 | px, —, rad y mm | Valores en ese orden. Coinciden con `mtx1/2`, `dist1/2`, `R` (como vector de Rodrigues) y `T` | error |
| `camera_cov` | `(24, 24)` float64 | producto de las dos unidades | Covarianza a 1σ, multiplicada por `sigma0²`, con `T` ya escalada y **sin** la incertidumbre de la escala. Filas y columnas a cero en los parámetros fijados | error |
| `camera_params_free` | `(24,)` bool | — | `False`: fijado, no estimado | error |
| `camera_cov_dof` | escalar int32 | — | Grados de libertad del ajuste | error |
| `scale_source` | escalar str | — | `nominal_pattern` (tamaño nominal del patrón) o `reference_length` (longitud medida) | error |
| `scale_u_rel` | escalar float64 | — | Incertidumbre típica relativa (1σ) de la escala; `NaN` si no se conoce | error |
| `distortion_model` | escalar str | — | `none`, `k1`, `k1k2`, `k1k2p1p2` o `k1k2p1p2k3` | error |
| `pattern_type` | escalar str | — | `chessboard` o `circles` | error |
| `pattern_used` | `(n,)` bool | — | Puntos que entran en el ajuste, en el orden de `board_nominal`. `False` en las tres marcas de Ø 6 mm | error |
| `eccentricity_corrected` | escalar bool | — | `True` si el ajuste corrige la excentricidad de los círculos | error |
| `camera_model` | escalar str | — | Modelo de las cámaras, **sin número de serie**. Vacío si no se conoce | aviso |
| `lens_model` | escalar str | — | Modelo de las ópticas, **sin número de serie**. Vacío si no se conoce | aviso |

Con `pattern_type = "circles"`, `pattern_size` es `[21, 17]`, y `board_nominal` y `board_points` son `(357, 3)`, en mm y en el marco de D-069 (`convenciones.md` §2.4). En los puntos no usados, `board_points` lleva el valor nominal.

En el formato 2 son también obligatorias `pattern_size` y `board_nominal` y, con círculos, `board_points`, que el formato 1 ya escribe.

### 5.3 Lectura: `load_calibration` y `StereoCalibration` (T-05, D-076)

```python
from richelieu_dic.stereo import load_calibration

cal = load_calibration("calibracion.npz")                          # valida; puede avisar
cal = cal.with_scale(1.00012, 1.5e-5, "centro de mecanizado")      # λ de D-068; opcional
X = triangulate_ref(x1, x2, cal.params).X
_, dX_dparams = triangulation_jac_ref(X, cal.params)               # con cal.cov, la incertidumbre
```

| Nombre | Contenido |
| --- | --- |
| `load_calibration(path)` | `StereoCalibration`. `ValueError`, que nombra la clave, si el fichero no cumple el contrato |
| `params`, `cov` | `(24,)` y `(24, 24)` a 1σ, con la escala aplicada y su incertidumbre incluida (D-076). `cov` es `None` en el formato 1. Copias |
| `original_params`, `original_cov` | Los del fichero, sin escala |
| `scale`, `scale_u_rel` | `ScaleFactor(factor, u_rel, source)` o `None`; la incertidumbre relativa que usa `cov`, `NaN` si no se conoce |
| `with_scale(factor, u_rel, source)` | Copia con `T' = λ·T`, siempre sobre la original: no se acumula |
| `data`, `raw`, `sha256` | Todas las claves, de solo lectura; los bytes del fichero; su huella |
| `format_version`, `image_size` | `1` o `2`; `(ancho, alto)` en px |
| `CalibrationWarning` | Aviso de que se puede usar con una limitación (`UserWarning`) |

- **Errores, en los dos formatos:** no es un `.npz`; contiene objetos (`allow_pickle=False`); falta una clave; otra forma o tipo; valores no finitos; `format_version` ausente o distinta de 1 y 2; `R` no es una rotación; `T` nula; huella mal formada.
- **Errores, en el formato 2:** `camera_params` distinto de las matrices (1e-9); nombres en otro orden; covarianza no simétrica o no semidefinida (1e-8 sobre la correlación), nula en un parámetro estimado o no nula en uno fijado; coeficientes que `distortion_model` no usa; con círculos, `board_nominal` distinto de `CirclePattern` o marcas en `pattern_used`.
- **Avisos:** `T_x > 0`; formato 1 (sin covarianza: **no se propaga incertidumbre**, y las `std_*` no la suplen); `scale_u_rel` `NaN`; `eccentricity_corrected` falso con círculos; falta `camera_model` o `lens_model`; un factor de escala que cambia `T` más de un 1 %.
- Se guarda en el proyecto con `Project.set_calibration` (§4.2).

La calibración guarda además su proyecto en `.rcproj` (JSON, esquema 1). richelieu_dic no lo lee.

### 5.4 Lo que falta y dónde se resuelve

- **Covarianza (R-C6) y formato 2:** sin implementar en richelieu_calibration (T-10 y T-12). Hoy el `.npz` solo tiene `std_*`, formales y optimistas.
- **Escala (R-C2):** la fija y la verifica la máquina (D-068). Está pendiente su incertidumbre (T-02).
- **Detector de círculos y calibración con las DMK 38UX541:** no existen todavía (T-09, T-16 y T-17).
- **Centro del píxel de `cornerSubPix`** (P4 y D17 de la calibración): coincide con D-016 (T-06). Falta comprobar el detector de círculos (T-13).

### 5.5 `richelieu_dic.stereo`: geometría del par (T-04) y placa de círculos (T-06)

Referencia NumPy, en `float64`. Marco, unidades y ecuaciones en `convenciones.md` §2.3 y §3; criterios en D-074. Es API lo que exporta `stereo/__init__.py`. Llegará con la 0.4.0; todavía no lee ninguna calibración (T-05).

```python
from richelieu_dic.stereo import pack_camera_params, triangulate_ref, triangulation_jac_ref

params = pack_camera_params(mtx1, dist1, mtx2, dist2, R, T)     # (24,), orden de CAMERA_PARAM_NAMES
res = triangulate_ref(x1, x2, params)                           # res.X en mm, marco de la cámara 1
G, D = triangulation_jac_ref(res.X, params)
cov = sigma**2 * G @ G.swapaxes(-1, -2) + D @ camera_cov @ D.swapaxes(-1, -2)
```

| Nombre | Devuelve |
|---|---|
| `CAMERA_PARAM_NAMES` | Los 24 nombres, en el orden de `camera_param_names` (§5.2) |
| `pack_camera_params(mtx1, dist1, mtx2, dist2, R, T)` | `(24,)`. `ValueError` si hay sesgo entre ejes, si la distorsión no tiene 5 coeficientes o si `R` no es una rotación (tolerancia 1e-9) |
| `unpack_camera_params(params)` | `(mtx1, dist1, mtx2, dist2, R, T)`, con las formas del `.npz` |
| `rotation_matrix_ref(rvec)`, `rotation_vector_ref(R)` | Rodrigues en los dos sentidos; ángulo en [0, π] |
| `project_ref(X, intrinsics, rvec=0, T=0)` | `(..., 2)` px. `intrinsics` = `(fx, fy, cx, cy, k1, k2, p1, p2, k3)` |
| `project_jac_ref(X, intrinsics, rvec=0, T=0)` | Proyección y derivadas respecto a `X` `(..., 2, 3)`, a los intrínsecos `(..., 2, 9)` y a la pose `(rvec, T)` `(..., 2, 6)` |
| `undistort_ref(x, intrinsics)` | `(..., 2)`, coordenadas normalizadas `(X/Z, Y/Z)` |
| `triangulate_linear_ref(x1, x2, params)` | `(..., 3)` mm. Valor inicial; no minimiza el residuo en px |
| `triangulate_ref(x1, x2, params)` | `Triangulation`: `X` `(..., 3)` mm, `residual` `(..., 4)` px (observado menos proyectado) e `iterations` |
| `triangulation_jac_ref(X, params)` | `dX_dobs` `(..., 3, 4)` y `dX_dparams` `(..., 3, 24)`, a primer orden |
| `epipolar_residual_ref(x1, x2, params)` | `(...)` px, residuo de Sampson con signo |
| `CirclePattern()` | Placa de D-069, inmutable. `points` `(357, 3)` mm, `diameters` `(357,)`, `used` `(357,)` (falso en las tres marcas), `index(columna, fila)`, `mark_index("O"/"X"/"Y")` y `from_drawing(xy)`, que pasa del plano al marco del patrón |
| `check_visible_side(x, points)` | Nada; `ValueError` si la numeración es un reflejo (placa vista por detrás, D-075), o si hay menos de 3 puntos o están alineados. Las filas de `x` con `NaN` se ignoran |

- `x1` y `x2` son puntos de imagen **con** distorsión, tal como se miden.
- Un punto no calculable da `NaN` solo en él. El resultado de un punto no depende de los demás del lote.
- La parte de la covarianza que viene de las cámaras está correlacionada entre puntos. Para una longitud hay que restar las dos `dX_dparams` antes de propagar; tratarlas como independientes da otra cifra (lo comprueba un test).
- `cv2.undistortPoints`, con sus iteraciones por defecto, deja hasta 0,5 px en el borde con una focal corta y distorsión fuerte. Aquí no se usa.

### 5.6 Corrección de extrínsecos (T-15, D-070, D-080)

```python
from richelieu_dic.stereo import correct_extrinsics

r = correct_extrinsics(x1, x2, cal.params, cal.cov)   # puntos de correlate con order=1, de un par estático o de varios
X = triangulate_ref(x1, x2, r.params).X               # si no se aplica, r.params son los de cal
```

`correct_extrinsics(x1, x2, params, cov, *, drift=5e-4, max_scale_u=20e-6)` estima cuánto ha girado cada cámara alrededor de su centro desde la calibración y devuelve `ExtrinsicCorrection`. **Nada la llama por defecto.**

| Argumento | Descripción |
|---|---|
| `x1`, `x2` | `(n, 2)`, px, con distorsión. Para juntar varios pares estáticos, se concatenan |
| `params`, `cov` | `(24,)` y `(24, 24)` de la calibración |
| `drift` | Giro admitido de cada cámara, 1σ por eje, rad |
| `max_scale_u` | Incertidumbre relativa máxima (1σ) que se acepta añadir a las longitudes |

| Campo | Contenido |
|---|---|
| `applied`, `reasons` | Si se aplica; si no, los motivos |
| `params`, `cov` | Los que hay que usar: corregidos si `applied`, los de entrada si no |
| `rotation1`, `rotation2` | Giro de cada cámara, `X_ahora = R(rotation)·X_calibración`, rad, en su marco. Sin la parte común alrededor de la base, que no se ve |
| `p_value`, `significant` | Probabilidad de un giro así sin movimiento; `True` si es < 5 % |
| `scale_u_added` | Incertidumbre relativa añadida (1σ), en la peor longitud de más de media extensión |
| `residual_before`, `residual_after` | `mean_abs`, `mean` y `rms` del residuo epipolar, px, con la calibración y con el giro estimado |
| `sigma`, `correlation` | Ruido de un punto, px, y cuántos puntos equivalen a uno independiente |
| `points`, `rejected`, `zones` | Puntos recibidos, descartados y zonas de la imagen con puntos |
| `to_dict()` | Todo lo anterior, apto para JSON |

- El giro, el residuo y la incertidumbre se dan también cuando no se aplica. Con menos de 200 puntos o de 20 zonas no se estima nada y son `None`.
- **`applied` falso con `significant` cierto:** las cámaras se han movido y estos datos no bastan para corregirlo. Hay que recalibrar o juntar más pares.
- **`ValueError`:** `cov` es `None` (formato 1), no es simétrica y semidefinida, u otra entrada no válida.
- **No ve** un cambio de la longitud de la base, y **confunde con un giro** un cambio de los intrínsecos (D-080).
- ≈ 1,5 s con 25 000 puntos.

## 6. Compilación y entrega

- `pip install -e ".[dev]"` compila la extensión (scikit-build-core, pybind11, CMake ≥ 4.2; si el del sistema es más antiguo, scikit-build-core instala uno en el entorno de compilación, D-022). Hay que repetirlo tras cambiar C++. Dependencias en `pyproject.toml`: NumPy, SciPy, h5py, tifffile y `opencv-python-headless` (solo la estimación inicial por características, T-11, D-033); Python ≥ 3.10. El extra `dev` añade pytest, matplotlib, ruff y openpyxl (este último para la verdad del DIC Challenge en `validacion/`, D-033).
- Solo el núcleo C++: `cmake -S . -B build/cpp -DRDIC_BUILD_PYTHON=OFF`, `cmake --build`, `ctest`.
- Opciones de CMake: `RDIC_BUILD_PYTHON` (ON), `RDIC_BUILD_TESTS` (ON; `pyproject.toml` lo pone en OFF).
- Reproducibilidad: `/fp:precise` en MSVC y `-fno-fast-math -ffp-contract=off` en los demás (D-015, D-040); sin `-march=native`.

## 7. Pendiente en la API

Lo de las etapas 1 y 2 está hecho (sección 8).

1. Lector del `.npz` de la calibración (con `format_version`) y, cuando exista, de su covarianza (sección 5; etapa 3).
2. Imágenes externas referenciadas desde el `.rdic.h5` (D-063, P-5; etapas 3 y 4).
3. Funciones de las etapas 4 y siguientes (estéreo, deformaciones): sin implementar. El gradiente por ajuste de plano
   (§2.7) existe, pero no es API hasta la etapa 5.

## 8. Registro de cambios de API

| Fecha | Versión | Cambio |
|---|---|---|
| 2026-12-25 | 0.4.0 (en desarrollo) | `richelieu_dic.stereo`: `correct_extrinsics` y `ExtrinsicCorrection` (etapa 3, T-15; D-080; §5.6). Ampliación compatible |
| 2026-12-25 | 0.4.0 (en desarrollo) | `richelieu_dic.synthetic.SurfaceView`: superficie con speckle vista por una cámara (etapa 3, T-14; D-079; §3.6). Ampliación compatible |
| 2026-12-24 | 0.4.0 (en desarrollo) | `richelieu_dic.synthetic`: placa de círculos vista por las dos cámaras (etapa 3, T-07; D-077; §3.5): `Plate`, `Lens`, `PlateView`, `project_plate`, `render_plate_irradiance`, `render_plate_pair` y `plate_series_truth`. Ampliación compatible |
| 2026-12-23 | 0.4.0 (en desarrollo) | Lectura de la calibración (etapa 3, T-05; D-076): `stereo.load_calibration`, `StereoCalibration`, `ScaleFactor` y `CalibrationWarning` (§5.3); `Project.set_calibration` y `calibration` (§4.2). Formato `.rdic.h5` 0.3: los ficheros nuevos se crean con él; los 0.1 y 0.2 se siguen abriendo. Ampliación compatible |
| 2026-12-23 | 0.4.0 (en desarrollo) | `richelieu_dic.stereo`: nuevos `CirclePattern` y `check_visible_side` (etapa 3, T-06; D-069, D-075; §5.5). Ampliación compatible |
| 2026-12-23 | 0.4.0 (en desarrollo) | Nuevo `richelieu_dic.stereo` (etapa 3, T-04; D-074; §5.5): proyección Brown-Conrady con derivadas, corrección de la distorsión, triangulación lineal y refinada con sus sensibilidades, y residuo epipolar. Ampliación compatible; la versión del paquete sigue siendo 0.3.0 hasta el cierre de la etapa (D-073) |
| 2026-12-23 | 0.3.0 | Sin cambios de código. Sección 5: contrato de entrada de la calibración decidido, con el formato 2 del `.npz` y su covarianza (etapa 3, T-01; D-071). El lector sigue sin implementar (T-05) |
| 2026-12-23 | 0.3.0 | **Versión 0.3.0** (D-036), cierre de la etapa 2. Reúne los cambios de las filas siguientes con versión 0.3.0. Añade API sin romper la de la 0.2.0; los cambios de comportamiento de `correlate` con `initial` (D-057) y de las semillas (D-062) son dentro de la propia 0.3.0 |
| 2026-12-13 | 0.3.0 | `richelieu_dic.io`: nuevo `load_camera_tiff` (T-30, D-064; §4.1). `image_sha256` ya no depende del orden de bytes; las huellas de arrays little-endian no cambian. Dependencia nueva: `imagecodecs>=2025.3.30` |
| 2026-12-13 | 0.3.0 | `estimate_seed` y `correlate`: la semilla por características ya no falla con `cv2.error` en imágenes grandes (D-062; §2.4). Firmas iguales; con lado ≤ 512 px, resultados iguales bit a bit; en imágenes mayores pueden cambiar por debajo de la tolerancia del IC-GN |
| 2026-12-12 | 0.3.0 | Nuevo `Dic2DResult.sha256()` y nueva clave `initial_sha256` en `parameters`; `provenance` añade `core`, `opencv` y `scipy` (T-25, D-060; §2.6 y §4.2). Compatible: el formato sigue en 0.2 y los arrays no cambian |
| 2026-12-11 | 0.3.0 | `correlate` con `initial`: cambio de comportamiento, con la firma igual. Las semillas del resultado anterior deben converger a no más del radio de D-045 y ser mayoría en su componente; si no, se buscan semillas automáticas, con las de `initial` de respaldo (D-057; §2.6). Evita imágenes sin POI válidos y POI falsos con estado 0 cuando hay saltos grandes entre estados |
| 2026-12-11 | 0.3.0 | `richelieu_dic.dic2d`: nuevos `mig` y `mig_12bit` (T-17, D-052; §2.8) |
| 2026-12-11 | 0.3.0 | Sin cambio de API pública: nuevo `dic2d.strain` (`plane_fit_gradient_ref`, `PlaneFitGradient`; T-16, D-051; §2.7), sin exportar desde `dic2d` |
| 2026-12-11 | 0.3.0 | `richelieu_dic.dic2d`: nuevos `correlate`, `Dic2DResult` (con `to_project` y `from_project`) y `vsg` (T-15, D-050; §2.6). Los parámetros de cálculo y sus valores por defecto pasan a ser API (D-027, punto 4). `degree` sustituye al `interpolant` propuesto. `dic2d.propagation.auto_seeds` (no es API) recibe `tol` y `max_iter` |
| 2026-12-11 | 0.3.0 | Formato `.rdic.h5` 0.2 (T-14, D-049): `Project.add_dic2d_result`, `dic2d_result`, `results`, `frame_sha256`, `set_pattern` y `pattern`; `io.image_sha256`; `FORMAT_VERSION = "0.2"` (los ficheros 0.1 se siguen abriendo y admiten lo nuevo) y `DIC2D_PARAMETERS`. Corregidos `new_result` (grupo vacío si los parámetros no eran serializables) y el mensaje de versión incompatible de `open` |
| 2026-12-11 | 0.3.0 | `richelieu_dic.synthetic`: nueva `Quadratic` (también en `deformation_from_dict`) y `SpecklePattern.from_dict` (T-13, D-048). `Deformation.max_stretch` acepta `domain` (compatible para quien llama; una subclase propia que lo redefina debe aceptar el argumento) y `render_irradiance` le pasa `pattern.domain` |
| 2026-12-10 | 0.3.0 | Nuevo `richelieu_dic.dic2d.propagation` (rejilla, propagación y semillas automáticas; T-12, D-047; sección 2.5), sin exportar desde `dic2d`: no es API todavía. Núcleo C++: `rdic/propagation.hpp` y estados 5 y 6 en `rdic::IcgnStatus`; extensión: `_core.propagate` y `_core.transfer_params` |
| 2026-12-10 | 0.3.0 | `richelieu_dic.dic2d`: `estimate_seed`, `SeedResult` y `SeedError` (T-11, D-046; sección 2.4). Dependencia nueva: `opencv-python-headless>=4.8` (D-033) |
| 2026-12-10 | 0.3.0 | `max_iter` por defecto de 20 a 35 en `icgn_ref`, `rdic::IcgnOptions` y `_core.icgn_batch`; `tol = 1e-4` confirmado (D-045, T-10) |
| 2026-12-10 | 0.3.0 | `icgn_ref`: `tol = 0` admitido y argumento `nan_on_failure` (ampliación compatible). Núcleo C++: `rdic/shape.hpp` y `rdic/icgn.hpp`; extensión: `_core.icgn_batch` y `_core.shape_*` (T-09; sección 2.3) |
| 2026-12-10 | 0.3.0 | `richelieu_dic.dic2d`: `icgn_ref` e `IcgnResult` (T-08, D-043; sección 2.3) |
| 2026-12-10 | 0.3.0 | `richelieu_dic.dic2d`: `n_params`, `displacement_ref`, `warp_matrix_ref`, `params_from_matrix_ref`, `compose_inverse_update_ref` y `params_from_deformation` (T-07, D-032, D-042; sección 2.2). `synthetic`: método `hess(X, Y)` en todas las deformaciones (ampliación compatible; sección 3.3) |
| 2026-12-10 | 0.3.0 | Núcleo C++: `rdic::bspline_prefilter` y `rdic::BSplineImage` (`rdic/bspline.hpp`); extensión: `_core.BSplineImage` (T-05; sección 2.1). Tests C++: la macro `CHECK` pasa a `cpp/tests/check.hpp` (DE-4). Sin cambios en la API Python pública |
| 2026-12-09 | 0.3.0 | Nuevo `richelieu_dic.dic2d` con `bspline_prefilter_ref`, `bspline_value_ref` y `bspline_value_grad_ref` (T-04, D-039; sección 2.1). La versión del paquete sigue siendo 0.2.0 hasta el cierre de la etapa (D-036) |
| 2026-11-22 | 0.1.0 | Primera versión documentada: `core` (ZNSSD y ZNCC), `synthetic`, `io` y formato `.rdic.h5` 0.1. Sin versiones anteriores registradas |
| 2026-12-08 | 0.2.0 | **Versión 0.2.0** (D-029), cierre de la etapa 1. Reúne los cambios de las filas siguientes con fecha 2026-12-08 |
| 2026-12-08 | 0.2.0 | Sección 1 confirmada (D-027): qué cuenta como API pública, con `core` como módulo y `FORMAT_NAME`/`FORMAT_VERSION` fuera de la API. Sin cambios de código |
| 2026-12-08 | 0.2.0 | **Incompatible:** `Affine.from_strain(rotation_deg=...)` pasa a `rotation=...` y `Affine.rotation(angle_deg)` a `Affine.rotation(angle)`, en radianes, sin alias en grados (D-026). `describe()` no cambia (guarda `F`) |
| 2026-12-08 | 0.2.0 | `Project.new_result`: el índice es el mayor existente + 1 en lugar del número de grupos con el prefijo; ya no repite nombres tras un borrado ni cuenta grupos de otro `kind` (sección 4.2) |
| 2026-12-08 | 0.2.0 | `Project.append_frames` (D-024): `timestamps` debe tener forma `(N,)` y ser convertible a `float64`, y `frames` 2 o 3 dimensiones; si no, `ValueError` antes de escribir nada. Antes un escalar se repetía en todas las imágenes y una longitud errónea dejaba el fichero incoherente (sección 4.2) |
| 2026-12-08 | 0.2.0 | Sin cambios de código. Se fija (D-023) que ZNSSD y ZNCC aceptan entradas de forma distinta con igual número de elementos, en la referencia y en la extensión, con tests que lo comprueban (sección 2). `pyproject.toml` pide CMake ≥ 4.2 para compilar (D-022) |
| 2026-12-07 | 0.1.0 | Sin cambios de código. Sección 5 actualizada con la calibración 2.4.1: claves `format_version`, `image_set_sha256` y `richelieu_version`, `.rcproj` y limitaciones vigentes (D-020) |

## 9. API propuesta de la etapa 2 (implementada)

Diseño de D-038 y del Anexo A de `docs/plan_etapa2.md`, como se propuso. **Implementado:** §9.1 (T-15, ahora en §2.6,
con `degree` en vez de `interpolant`; `mig` en T-17, §2.8), §9.2 (§2.1, §2.3, §2.5), §9.3 (T-13, §3) y §9.4 (T-14,
§4.2). Lo que vale es lo de las secciones 2 a 4; esta se conserva como registro del diseño.

### 9.1 `richelieu_dic.dic2d`

```python
correlate(ref, cur, roi=None, *, subset=25, step=8, order=1, interpolant=<T-19>, seeds=None,
          initial=None, zncc_min=0.8, tol=1e-4, max_iter=35, grid_origin=None) -> Dic2DResult
vsg(subset, step, window) -> int          # (window − 1)·step + subset; vsg(25, 8, 7) == 73
mig(image, roi=None) -> float              # gradiente medio de intensidad, DN/px (T-17)
```

- `ref`, `cur`: imágenes 2D `uint8`, `uint16`, `float32` o `float64`; se convierten a `float64` sin reescalar.
- `roi`: máscara booleana de la forma de la imagen. Decide qué puntos se calculan; el subset usa todos sus
  píxeles (D-038).
- `order`: 1 (6 parámetros) o 2 (12). Orden de `p` según D-032:
  `(u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy)`.
- `seeds`: puntos semilla `(x, y)` o `None` (automático). `initial`: `None` o el `Dic2DResult` del estado
  anterior de una serie (solo da los valores iniciales; la referencia no cambia).
- `grid_origin`: `(x₀, y₀)`; por defecto, múltiplos del paso desde el píxel (0, 0).

`Dic2DResult`: `x`, `y` `(N,)`; `p` `(N, 6|12)`; `u`, `v` (vistas de `p`); `znssd` `(N,)`; `iterations` `(N,)`;
`status` `(N,)` `uint8`; `sigma_formal` `(N, 6|12)`; `grid_shape`; `parameters` (todos los parámetros con su
valor efectivo); `to_project(project, inputs)`.

Códigos de estado: `0` convergido · `1` sin converger en `max_iter` · `2` Hessiana singular · `3` fuera de la
imagen · `4` subset constante · `5` ZNCC bajo el umbral · `6` no alcanzado o fuera de la ROI · `7` divergencia o
valores no finitos. Con estado distinto de 0, `p = NaN`.

Funciones de referencia (`_ref`, también API como contrato de test): `bspline_prefilter_ref`,
`bspline_value_ref`, `bspline_value_grad_ref`, `icgn_ref` y las de `shape`. Las de interpolación (§2.1), las de
`shape` (§2.2) e `icgn_ref` (§2.3) ya existen.

### 9.2 Núcleo C++

Cabeceras `rdic/bspline.hpp` (clase `BSplineImage`, evaluación `const` y segura entre hilos; **implementada**, §2.1), `rdic/shape.hpp`,
`rdic/icgn.hpp` (`icgn` para un punto, `icgn_batch` para un lote, sin estado compartido; **implementadas**, §2.3) y
`rdic/propagation.hpp` (**implementada**, §2.5). Funciones puras sobre punteros y tamaños, como `core.hpp`; los bindings solo validan y
adaptan, y liberan el GIL.

### 9.3 Generador sintético

- `Quadratic`: desplazamiento polinómico de segundo orden con los coeficientes de D-032; mismos métodos que las
  demás deformaciones y soporte en `deformation_from_dict`.
- `SpecklePattern.from_dict(d)`: acepta las listas de `to_dict` o arrays.

### 9.4 Formato `.rdic.h5` 0.2 (D-034)

`/results/dic2d_NNN/` con datasets `x`, `y`, `p`, `znssd`, `iterations`, `status` y `sigma_formal` y el atributo
`grid_shape`; patrón de speckle en `/ground_truth/pattern/` (`centers`, `sigmas`, `amplitudes`). Los ficheros 0.1
se siguen abriendo.
