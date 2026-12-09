#include "rdic/bspline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace rdic {

namespace {

constexpr double kTolerance = 1e-16;  // horizonte de la inicialización causal truncada
constexpr int kMaxSupport = 6;        // n + 1 con n = 5

// Polos del prefiltro en forma cerrada, con las mismas operaciones que la referencia Python.
struct Poles {
    double z[2];
    int count;
};

Poles poles_for(int degree) {
    if (degree == 3) return {{std::sqrt(3.0) - 2.0, 0.0}, 1};
    return {{std::sqrt(135.0 / 2.0 - std::sqrt(17745.0 / 4.0)) + std::sqrt(105.0 / 4.0) - 13.0 / 2.0,
             std::sqrt(135.0 / 2.0 + std::sqrt(17745.0 / 4.0)) - std::sqrt(105.0 / 4.0) - 13.0 / 2.0},
            2};
}

std::size_t horizon(double z) {
    return static_cast<std::size_t>(std::ceil(std::log(kTolerance) / std::log(std::fabs(z))));
}

void check_degree(int degree) {
    if (degree != 3 && degree != 5)
        throw std::invalid_argument("bspline: grado no admitido: " + std::to_string(degree) + " (solo 3 y 5)");
}

void check_shape(std::size_t rows, std::size_t cols, int degree) {
    const auto support = static_cast<std::size_t>(degree) + 1;
    if (rows < support || cols < support)
        throw std::invalid_argument("bspline: la imagen de " + std::to_string(rows) + " x " +
                                    std::to_string(cols) + " es menor que el soporte del spline de grado " +
                                    std::to_string(degree) + " (" + std::to_string(support) +
                                    " muestras por eje)");
}

// Filtro de un polo sobre una señal de n muestras con paso `stride` (en el sitio).
// Misma secuencia de operaciones que _filter_axis0 de la referencia.
void filter_1d(double* s, std::size_t n, std::ptrdiff_t stride, double z) {
    auto at = [s, stride](std::size_t k) -> double& { return s[static_cast<std::ptrdiff_t>(k) * stride]; };
    const std::size_t k_max = horizon(z);
    double acc;
    if (n > k_max) {
        acc = at(0);
        double zk = z;
        for (std::size_t k = 1; k < k_max; ++k) {
            acc += zk * at(k);
            zk *= z;
        }
    } else {
        const double zn1 = std::pow(z, static_cast<double>(n - 1));
        acc = at(0) + zn1 * at(n - 1);
        double zi = z;
        for (std::size_t i = 1; i + 1 < n; ++i) {
            acc += zi * (at(i) + zn1 * at(n - 1 - i));
            zi *= z;
        }
        acc /= 1.0 - zn1 * zn1;
    }
    at(0) = acc;
    for (std::size_t k = 1; k < n; ++k) at(k) += z * at(k - 1);
    at(n - 1) = (z / (z * z - 1.0)) * (at(n - 1) + z * at(n - 2));
    for (std::size_t k = n - 1; k-- > 0;) at(k) = z * (at(k + 1) - at(k));
}

// Filtro de un polo a lo largo del eje 0 (cada columna), recorriendo la matriz fila a fila para
// aprovechar la caché. Por elemento hace exactamente las mismas operaciones que filter_1d.
void filter_axis0(double* d, std::size_t rows, std::size_t cols, double z, std::vector<double>& acc) {
    auto row = [d, cols](std::size_t k) { return d + k * cols; };
    const std::size_t k_max = horizon(z);
    acc.assign(row(0), row(0) + cols);
    if (rows > k_max) {
        double zk = z;
        for (std::size_t k = 1; k < k_max; ++k) {
            const double* r = row(k);
            for (std::size_t j = 0; j < cols; ++j) acc[j] += zk * r[j];
            zk *= z;
        }
    } else {
        const double zn1 = std::pow(z, static_cast<double>(rows - 1));
        const double* last = row(rows - 1);
        for (std::size_t j = 0; j < cols; ++j) acc[j] = acc[j] + zn1 * last[j];
        double zi = z;
        for (std::size_t i = 1; i + 1 < rows; ++i) {
            const double* a = row(i);
            const double* b = row(rows - 1 - i);
            for (std::size_t j = 0; j < cols; ++j) acc[j] += zi * (a[j] + zn1 * b[j]);
            zi *= z;
        }
        const double den = 1.0 - zn1 * zn1;
        for (std::size_t j = 0; j < cols; ++j) acc[j] /= den;
    }
    std::copy(acc.begin(), acc.end(), row(0));
    for (std::size_t k = 1; k < rows; ++k) {
        double* r = row(k);
        const double* p = row(k - 1);
        for (std::size_t j = 0; j < cols; ++j) r[j] += z * p[j];
    }
    const double g = z / (z * z - 1.0);
    double* r = row(rows - 1);
    const double* p = row(rows - 2);
    for (std::size_t j = 0; j < cols; ++j) r[j] = g * (r[j] + z * p[j]);
    for (std::size_t k = rows - 1; k-- > 0;) {
        double* c = row(k);
        const double* n = row(k + 1);
        for (std::size_t j = 0; j < cols; ++j) c[j] = z * (n[j] - c[j]);
    }
}

double gain_for(const Poles& p) {
    double gain = 1.0;
    for (int i = 0; i < p.count; ++i) gain *= (1.0 - p.z[i]) * (1.0 - 1.0 / p.z[i]);
    return gain;
}

// B-spline centrada y su derivada (mismas fórmulas por tramos que _beta y _dbeta).
double beta(double t, int degree) {
    const double a = std::fabs(t);
    if (degree == 3) {
        if (a < 1.0) return 2.0 / 3.0 - a * a + 0.5 * a * a * a;
        if (a < 2.0) {
            const double b = 2.0 - a;
            return b * b * b / 6.0;
        }
        return 0.0;
    }
    const double a2 = a * a, a3 = a2 * a, a4 = a3 * a, a5 = a4 * a;
    if (a < 1.0) return 11.0 / 20.0 - a2 / 2.0 + a4 / 4.0 - a5 / 12.0;
    if (a < 2.0) return 17.0 / 40.0 + 5.0 * a / 8.0 - 7.0 * a2 / 4.0 + 5.0 * a3 / 4.0 - 3.0 * a4 / 8.0 + a5 / 24.0;
    if (a < 3.0) {
        const double b = 3.0 - a;
        return b * b * b * b * b / 120.0;
    }
    return 0.0;
}

double dbeta(double t, int degree) {
    const double a = std::fabs(t);
    const double s = (t > 0.0) ? 1.0 : ((t < 0.0) ? -1.0 : 0.0);
    double d = 0.0;
    if (degree == 3) {
        if (a < 1.0) {
            d = -2.0 * a + 1.5 * a * a;
        } else if (a < 2.0) {
            const double b = 2.0 - a;
            d = -0.5 * b * b;
        }
        return s * d;
    }
    const double a2 = a * a, a3 = a2 * a, a4 = a3 * a;
    if (a < 1.0) {
        d = -a + a3 - 5.0 * a4 / 12.0;
    } else if (a < 2.0) {
        d = 5.0 / 8.0 - 7.0 * a / 2.0 + 15.0 * a2 / 4.0 - 3.0 * a3 / 2.0 + 5.0 * a4 / 24.0;
    } else if (a < 3.0) {
        const double b = 3.0 - a;
        d = -(b * b * b * b) / 24.0;
    }
    return s * d;
}

std::size_t mirror_index(std::int64_t j, std::size_t n) {
    const auto period = static_cast<std::int64_t>(2 * n - 2);
    std::int64_t m = (j < 0 ? -j : j) % period;
    if (m >= static_cast<std::int64_t>(n)) m = period - m;
    return static_cast<std::size_t>(m);
}

}  // namespace

void bspline_prefilter(double* data, std::size_t rows, std::size_t cols, int degree) {
    check_degree(degree);
    check_shape(rows, cols, degree);
    for (std::size_t i = 0; i < rows * cols; ++i)
        if (!std::isfinite(data[i]))
            throw std::invalid_argument("bspline: la imagen tiene valores no finitos (NaN o inf)");
    const Poles p = poles_for(degree);
    const double gain = gain_for(p);
    const std::size_t total = rows * cols;
    // A lo largo de y (cada columna), vectorizado sobre las columnas.
    for (std::size_t i = 0; i < total; ++i) data[i] *= gain;
    std::vector<double> acc;
    for (int i = 0; i < p.count; ++i) filter_axis0(data, rows, cols, p.z[i], acc);
    // A lo largo de x (cada fila, contigua).
    for (std::size_t i = 0; i < total; ++i) data[i] *= gain;
    for (std::size_t r = 0; r < rows; ++r)
        for (int i = 0; i < p.count; ++i) filter_1d(data + r * cols, cols, 1, p.z[i]);
}

BSplineImage::BSplineImage(const double* image, std::size_t rows, std::size_t cols, int degree)
    : rows_(rows), cols_(cols), degree_(degree) {
    check_degree(degree);
    check_shape(rows, cols, degree);
    c_.assign(image, image + rows * cols);
    bspline_prefilter(c_.data(), rows, cols, degree);
}

void BSplineImage::value_grad(double x, double y, double& f, double& fx, double& fy) const {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (!(std::isfinite(x) && std::isfinite(y) && x >= 0.0 && y >= 0.0 &&
          x <= static_cast<double>(cols_ - 1) && y <= static_cast<double>(rows_ - 1))) {
        f = fx = fy = nan;
        return;
    }
    const int n = degree_ + 1;
    const int half = (degree_ - 1) / 2;
    const auto jx0 = static_cast<std::int64_t>(std::floor(x)) - half;
    const auto jy0 = static_cast<std::int64_t>(std::floor(y)) - half;
    double bx[kMaxSupport], by[kMaxSupport], dbx[kMaxSupport], dby[kMaxSupport];
    std::size_t ix[kMaxSupport], iy[kMaxSupport];
    for (int k = 0; k < n; ++k) {
        const double tx = x - static_cast<double>(jx0 + k);
        const double ty = y - static_cast<double>(jy0 + k);
        bx[k] = beta(tx, degree_);
        by[k] = beta(ty, degree_);
        dbx[k] = dbeta(tx, degree_);
        dby[k] = dbeta(ty, degree_);
        ix[k] = mirror_index(jx0 + k, cols_);
        iy[k] = mirror_index(jy0 + k, rows_);
    }
    double sf = 0.0, sfx = 0.0, sfy = 0.0;
    for (int a = 0; a < n; ++a) {
        const double* row = c_.data() + iy[a] * cols_;
        double r = 0.0, rx = 0.0;
        for (int b = 0; b < n; ++b) {
            const double v = row[ix[b]];
            r += v * bx[b];
            rx += v * dbx[b];
        }
        sf += by[a] * r;
        sfx += by[a] * rx;
        sfy += dby[a] * r;
    }
    f = sf;
    fx = sfx;
    fy = sfy;
}

double BSplineImage::value(double x, double y) const {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (!(std::isfinite(x) && std::isfinite(y) && x >= 0.0 && y >= 0.0 &&
          x <= static_cast<double>(cols_ - 1) && y <= static_cast<double>(rows_ - 1)))
        return nan;
    const int n = degree_ + 1;
    const int half = (degree_ - 1) / 2;
    const auto jx0 = static_cast<std::int64_t>(std::floor(x)) - half;
    const auto jy0 = static_cast<std::int64_t>(std::floor(y)) - half;
    double bx[kMaxSupport], by[kMaxSupport];
    std::size_t ix[kMaxSupport], iy[kMaxSupport];
    for (int k = 0; k < n; ++k) {
        bx[k] = beta(x - static_cast<double>(jx0 + k), degree_);
        by[k] = beta(y - static_cast<double>(jy0 + k), degree_);
        ix[k] = mirror_index(jx0 + k, cols_);
        iy[k] = mirror_index(jy0 + k, rows_);
    }
    double sf = 0.0;
    for (int a = 0; a < n; ++a) {
        const double* row = c_.data() + iy[a] * cols_;
        double r = 0.0;
        for (int b = 0; b < n; ++b) r += row[ix[b]] * bx[b];
        sf += by[a] * r;
    }
    return sf;
}

void BSplineImage::evaluate(const double* x, const double* y, std::size_t n, double* f, double* fx,
                            double* fy) const {
    if ((fx == nullptr) != (fy == nullptr))
        throw std::invalid_argument("BSplineImage::evaluate: fx y fy deben ser ambos nulos o ambos no nulos");
    if (fx == nullptr) {
        for (std::size_t i = 0; i < n; ++i) f[i] = value(x[i], y[i]);
    } else {
        for (std::size_t i = 0; i < n; ++i) value_grad(x[i], y[i], f[i], fx[i], fy[i]);
    }
}

}  // namespace rdic
