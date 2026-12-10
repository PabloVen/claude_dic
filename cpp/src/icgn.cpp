#include "rdic/icgn.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "rdic/shape.hpp"

namespace rdic {

namespace {

constexpr double kPivotMin = 1e-12;     // pivote mínimo relativo al mayor elemento diagonal (D-043)
constexpr double kConstantRel = 1e-10;  // subset constante: Δ <= kConstantRel·√n·max(max|·|, 1) (D-043)
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// Suma compensada de Neumaier (D-015).
struct Sum {
    double s = 0.0, c = 0.0;
    void add(double v) {
        const double t = s + v;
        if (std::fabs(s) >= std::fabs(v)) c += (s - t) + v;
        else c += (v - t) + s;
        s = t;
    }
    double value() const { return s + c; }
};

// a − ā y ‖a − ā‖ (icgn._centered).
double centered(const std::vector<double>& a, std::vector<double>& c) {
    const std::size_t n = a.size();
    Sum s;
    for (double v : a) s.add(v);
    const double mean = s.value() / static_cast<double>(n);
    Sum ss;
    for (std::size_t i = 0; i < n; ++i) {
        c[i] = a[i] - mean;
        ss.add(c[i] * c[i]);
    }
    return std::sqrt(ss.value());
}

bool is_constant(const std::vector<double>& a, double spread) {
    double top = 1.0;
    for (double v : a) top = std::max(top, std::fabs(v));
    return !(spread > kConstantRel * std::sqrt(static_cast<double>(a.size())) * top);
}

bool inside(const std::vector<double>& x, const std::vector<double>& y, std::size_t rows, std::size_t cols,
            int margin) {
    const double m = margin;
    const double xmax = static_cast<double>(cols) - 1.0 - m;
    const double ymax = static_cast<double>(rows) - 1.0 - m;
    for (std::size_t i = 0; i < x.size(); ++i) {
        // Las comparaciones con NaN son falsas: un valor no finito queda fuera.
        if (!(x[i] >= m && x[i] <= xmax && y[i] >= m && y[i] <= ymax)) return false;
    }
    return true;
}

// Factores de la norma de A.5 (icgn.norm_scale).
void norm_scale(int order, int subset, double* s) {
    const double m = (subset - 1) / 2.0;
    for (int k = 0; k < 2; ++k) s[k] = 1.0;
    for (int k = 2; k < 6; ++k) s[k] = m;
    if (order == 2) {
        for (int k = 6; k < 10; ++k) s[k] = m * m / 2.0;
        for (int k = 10; k < 12; ++k) s[k] = m * m;
    }
}

double scaled_norm(const double* v, const double* s, int n) {
    double acc = 0.0;
    for (int k = 0; k < n; ++k) acc += (s[k] * v[k]) * (s[k] * v[k]);
    return std::sqrt(acc);
}

// Cholesky de H en los parámetros escalados q = s·p (icgn._Cholesky).
struct Cholesky {
    int n;
    double s[12];
    double L[144];
    bool ok;

    Cholesky(const double* H, const double* scale, int n_) : n(n_), ok(true) {
        double A[144] = {};
        for (int i = 0; i < n; ++i) {
            s[i] = scale[i];
            for (int j = 0; j < n; ++j) A[i * n + j] = H[i * n + j] / (scale[i] * scale[j]);
        }
        double top = A[0];
        for (int i = 1; i < n; ++i) top = std::max(top, A[i * n + i]);
        std::fill(L, L + 144, 0.0);
        if (!(std::isfinite(top) && top > 0.0)) {
            ok = false;
            return;
        }
        for (int k = 0; k < n; ++k) {
            double d = 0.0;
            for (int j = 0; j < k; ++j) d += L[k * n + j] * L[k * n + j];
            const double pivot = A[k * n + k] - d;
            if (!(pivot > kPivotMin * top)) {
                ok = false;
                return;
            }
            L[k * n + k] = std::sqrt(pivot);
            for (int i = k + 1; i < n; ++i) {
                double e = 0.0;
                for (int j = 0; j < k; ++j) e += L[i * n + j] * L[k * n + j];
                L[i * n + k] = (A[i * n + k] - e) / L[k * n + k];
            }
        }
    }

    // H x = b
    void solve(const double* b, double* x) const {
        double y[12];
        for (int i = 0; i < n; ++i) {
            double d = 0.0;
            for (int j = 0; j < i; ++j) d += L[i * n + j] * y[j];
            y[i] = (b[i] / s[i] - d) / L[i * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {
            double d = 0.0;
            for (int j = i + 1; j < n; ++j) d += L[j * n + i] * x[j];
            x[i] = (y[i] - d) / L[i * n + i];
        }
        for (int i = 0; i < n; ++i) x[i] /= s[i];
    }
};

}  // namespace

int icgn_margin(int degree) {
    if (degree == 3) return 6;
    if (degree == 5) return 10;
    throw std::invalid_argument("grado no admitido: " + std::to_string(degree) + " (solo 3 y 5)");
}

void icgn_check(const BSplineImage& ref, const BSplineImage& cur, const IcgnOptions& opts) {
    if (opts.order != 1 && opts.order != 2)
        throw std::invalid_argument("orden no admitido: " + std::to_string(opts.order) + " (solo 1 y 2)");
    if (opts.subset < 5 || opts.subset % 2 == 0)
        throw std::invalid_argument("el subset debe ser un entero impar >= 5; es " +
                                    std::to_string(opts.subset));
    if (!(std::isfinite(opts.tol) && opts.tol >= 0.0))
        throw std::invalid_argument("tol debe ser finito y >= 0");
    if (opts.max_iter < 1 || opts.max_iter > std::numeric_limits<std::int16_t>::max())
        throw std::invalid_argument("max_iter debe estar entre 1 y 32767; es " +
                                    std::to_string(opts.max_iter));
    if (ref.rows() != cur.rows() || ref.cols() != cur.cols())
        throw std::invalid_argument("ref y cur deben tener la misma forma");
    if (ref.degree() != cur.degree())
        throw std::invalid_argument("ref y cur deben tener el mismo grado de B-spline");
    icgn_margin(ref.degree());
}

IcgnPoint icgn(const BSplineImage& ref, const BSplineImage& cur, double xc, double yc, const double* p0,
               const IcgnOptions& opts) {
    const int order = opts.order;
    const int np = n_params(order);
    const int L = opts.subset;
    const int m = L / 2;
    const std::size_t N = static_cast<std::size_t>(L) * static_cast<std::size_t>(L);
    const int margin = icgn_margin(ref.degree());
    const std::size_t rows = ref.rows(), cols = ref.cols();

    IcgnPoint out;
    double p[12];
    for (int k = 0; k < np; ++k) p[k] = p0[k];
    for (int k = np; k < 12; ++k) p[k] = 0.0;

    auto finish_fail = [&](std::uint8_t status, int it) {
        for (int k = 0; k < 12; ++k) {
            out.p[k] = (k < np && !opts.nan_on_failure) ? p[k] : kNaN;
            out.sigma[k] = kNaN;
        }
        out.znssd = kNaN;
        out.iterations = it;
        out.status = status;
        return out;
    };

    // Subset de referencia, en orden de filas (fila = Δy), como icgn.subset_offsets.
    std::vector<double> dx(N), dy(N), xr(N), yr(N);
    for (int r = 0; r < L; ++r)
        for (int c = 0; c < L; ++c) {
            const auto i = static_cast<std::size_t>(r * L + c);
            dx[i] = static_cast<double>(c - m);
            dy[i] = static_cast<double>(r - m);
            xr[i] = xc + dx[i];
            yr[i] = yc + dy[i];
        }
    if (!inside(xr, yr, rows, cols, margin)) return finish_fail(kOutside, 0);
    std::vector<double> f(N), fx(N), fy(N), fc(N);
    ref.evaluate(xr.data(), yr.data(), N, f.data(), fx.data(), fy.data());
    const double df = centered(f, fc);
    if (is_constant(f, df)) return finish_fail(kConstant, 0);

    double scale[12];
    norm_scale(order, L, scale);

    // Jacobiano ∇f·∂W/∂p en p = 0 (icgn.warp_jacobian), N × np fila a fila; centrado y proyectado (D-043).
    const std::size_t sn = static_cast<std::size_t>(np);
    std::vector<double> J(N * sn);
    for (std::size_t i = 0; i < N; ++i) {
        double* row = &J[i * sn];
        const double gx = fx[i], gy = fy[i], ax = dx[i], ay = dy[i];
        row[0] = gx;
        row[1] = gy;
        row[2] = gx * ax;
        row[3] = gx * ay;
        row[4] = gy * ax;
        row[5] = gy * ay;
        if (order == 2) {
            row[6] = 0.5 * gx * ax * ax;
            row[7] = 0.5 * gx * ay * ay;
            row[8] = 0.5 * gy * ax * ax;
            row[9] = 0.5 * gy * ay * ay;
            row[10] = gx * ax * ay;
            row[11] = gy * ax * ay;
        }
    }
    std::vector<double> fhat(N);
    for (std::size_t i = 0; i < N; ++i) fhat[i] = fc[i] / df;
    for (int k = 0; k < np; ++k) {
        Sum s;
        for (std::size_t i = 0; i < N; ++i) s.add(J[i * sn + k]);
        const double mean = s.value() / static_cast<double>(N);
        for (std::size_t i = 0; i < N; ++i) J[i * sn + k] -= mean;
    }
    for (int k = 0; k < np; ++k) {
        Sum s;
        for (std::size_t i = 0; i < N; ++i) s.add(fhat[i] * J[i * sn + k]);
        const double proj = s.value();
        for (std::size_t i = 0; i < N; ++i) J[i * sn + k] -= fhat[i] * proj;
    }
    double H[144];
    for (int a = 0; a < np; ++a)
        for (int b = a; b < np; ++b) {
            Sum s;
            for (std::size_t i = 0; i < N; ++i) s.add(J[i * sn + a] * J[i * sn + b]);
            H[a * np + b] = H[b * np + a] = s.value();
        }
    const Cholesky chol(H, scale, np);
    if (!chol.ok) return finish_fail(kSingular, 0);
    for (int k = 0; k < np; ++k)
        if (!std::isfinite(p[k])) return finish_fail(kDiverged, 0);

    std::vector<double> xw(N), yw(N), g(N), gc(N), r(N);
    int it = 0;
    int status = -1;
    double dg = 0.0;
    for (;;) {
        for (std::size_t i = 0; i < N; ++i) {
            double ux, uy;
            displacement(p, order, dx[i], dy[i], ux, uy);
            xw[i] = xr[i] + ux;
            yw[i] = yr[i] + uy;
        }
        if (!inside(xw, yw, rows, cols, margin)) return finish_fail(kOutside, it);
        cur.evaluate(xw.data(), yw.data(), N, g.data(), nullptr, nullptr);
        dg = centered(g, gc);
        if (is_constant(g, dg)) return finish_fail(kConstant, it);
        const double ratio = df / dg;
        for (std::size_t i = 0; i < N; ++i) r[i] = fc[i] - ratio * gc[i];
        if (status >= 0) break;
        if (it == opts.max_iter) {
            status = kMaxIter;
            break;
        }
        double b[12], dp[12];
        for (int k = 0; k < np; ++k) {
            Sum s;
            for (std::size_t i = 0; i < N; ++i) s.add(J[i * sn + k] * r[i]);
            b[k] = s.value();
        }
        chol.solve(b, dp);
        for (int k = 0; k < np; ++k) dp[k] = -dp[k];
        double pn[12];
        if (!compose_inverse_update(p, dp, order, pn)) return finish_fail(kDiverged, it + 1);
        for (int k = 0; k < np; ++k) p[k] = pn[k];
        ++it;
        double diff[12];
        bool finite = true;
        for (int k = 0; k < np; ++k) {
            finite = finite && std::isfinite(p[k]);
            diff[k] = p[k] - p0[k];
        }
        if (!finite || scaled_norm(diff, scale, np) > L) return finish_fail(kDiverged, it);
        if (scaled_norm(dp, scale, np) < opts.tol) status = kConverged;
    }

    if (status != kConverged && opts.nan_on_failure)
        return finish_fail(static_cast<std::uint8_t>(status), it);
    Sum zn, rr;
    for (std::size_t i = 0; i < N; ++i) {
        const double e = fhat[i] - gc[i] / dg;
        zn.add(e * e);
        rr.add(r[i] * r[i]);
    }
    const double s2 = rr.value() / static_cast<double>(N - sn);
    for (int k = 0; k < 12; ++k) {
        out.p[k] = k < np ? p[k] : kNaN;
        out.sigma[k] = kNaN;
    }
    for (int k = 0; k < np; ++k) {
        double e[12] = {0.0}, x[12];
        e[k] = 1.0;
        chol.solve(e, x);
        out.sigma[k] = std::sqrt(s2 * x[k]);
    }
    out.znssd = zn.value();
    out.iterations = it;
    out.status = static_cast<std::uint8_t>(status);
    return out;
}

void icgn_batch(const BSplineImage& ref, const BSplineImage& cur, const double* x, const double* y,
                const double* p0, std::size_t n, const IcgnOptions& opts, double* p, double* znssd,
                std::int16_t* iterations, std::uint8_t* status, double* sigma) {
    icgn_check(ref, cur, opts);
    const auto np = static_cast<std::size_t>(n_params(opts.order));
    for (std::size_t i = 0; i < n; ++i) {
        const IcgnPoint r = icgn(ref, cur, x[i], y[i], p0 + i * np, opts);
        for (std::size_t k = 0; k < np; ++k) {
            p[i * np + k] = r.p[k];
            sigma[i * np + k] = r.sigma[k];
        }
        znssd[i] = r.znssd;
        iterations[i] = static_cast<std::int16_t>(r.iterations);
        status[i] = r.status;
    }
}

}  // namespace rdic
