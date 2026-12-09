// Interpolación B-spline cúbica y quíntica con prefiltrado (T-05).
// Especificación: referencia NumPy en src/richelieu_dic/dic2d/interpolation.py (D-002, D-038, D-039).
//
// - Prefiltro recursivo separable (causal y anticausal), primero a lo largo del eje 0 (y, filas) y
//   después del eje 1 (x, columnas); borde en espejo de muestra entera, como mode="mirror" de SciPy.
// - Inicialización causal truncada a K = ceil(ln(1e-16)/ln|z|) términos si el lado tiene más de K
//   muestras; si no, fórmula exacta del espejo (D-039).
// - Coordenadas (D-016): x = columna, y = fila; el centro del píxel (r, c) está en (x = c, y = r).
//   Dominio 0 <= x <= cols-1, 0 <= y <= rows-1; fuera, o con coordenadas no finitas, NaN.
#pragma once

#include <cstddef>
#include <vector>

namespace rdic {

/// Prefiltra en el sitio una imagen de rows × cols (fila a fila) y la convierte en coeficientes
/// B-spline de grado 3 o 5. Lanza std::invalid_argument si el grado no es 3 o 5, si algún lado
/// es menor que degree + 1 o si hay valores no finitos (en ese caso no modifica los datos).
void bspline_prefilter(double* data, std::size_t rows, std::size_t cols, int degree);

/// Imagen interpolada con B-spline. La evaluación es const y no tiene estado mutable: un mismo
/// objeto se puede evaluar desde varios hilos a la vez.
class BSplineImage {
public:
    /// Copia la imagen (rows × cols, fila a fila) y la prefiltra. Mismos errores que bspline_prefilter.
    BSplineImage(const double* image, std::size_t rows, std::size_t cols, int degree);

    std::size_t rows() const { return rows_; }
    std::size_t cols() const { return cols_; }
    int degree() const { return degree_; }

    /// Coeficientes, rows × cols fila a fila.
    const double* coefficients() const { return c_.data(); }

    /// Valor en (x, y); NaN fuera del dominio.
    double value(double x, double y) const;

    /// Valor y gradiente (∂f/∂x, ∂f/∂y) en (x, y); NaN fuera del dominio.
    void value_grad(double x, double y, double& f, double& fx, double& fy) const;

    /// Evaluación de n puntos. fx y fy pueden ser nullptr (solo valor); si no, ambos deben serlo o no.
    void evaluate(const double* x, const double* y, std::size_t n, double* f, double* fx, double* fy) const;

private:
    std::vector<double> c_;
    std::size_t rows_;
    std::size_t cols_;
    int degree_;
};

}  // namespace rdic
