// Tests de rdic::icgn y de las funciones de forma (T-09) sin dependencias externas (ctest).
//
// Autocontenidos: imagen analítica de 6 cosenos (periodos de 16 a 40 px, como en src/tests/test_icgn.py) con
// una deformación afín conocida, casos degenerados e independencia del lote. La comparación C++ = referencia
// NumPy (iteraciones fijas, parada normal, 200 POI) está en src/tests/test_icgn.py (DE-4).
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "rdic/bspline.hpp"
#include "rdic/icgn.hpp"
#include "rdic/shape.hpp"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr std::size_t kSize = 200;

double analytic(double X, double Y) {
    const double periods[6] = {16.0, 19.0, 23.0, 28.0, 34.0, 40.0};
    const double angles[6] = {5.0, 65.0, 125.0, 35.0, 95.0, 155.0};
    const double phases[6] = {0.3, 1.9, 4.1, 2.7, 5.5, 0.9};
    double v = 2000.0;
    for (int k = 0; k < 6; ++k) {
        const double a = angles[k] * kPi / 180.0;
        v += 300.0 * std::cos(2.0 * kPi / periods[k] * (std::cos(a) * X + std::sin(a) * Y) + phases[k]);
    }
    return v;
}

// Afín de T-08 alrededor de (xc, yc): x = X + u0 + H (X − Xc).
const double kP[6] = {3.37, -2.15, 0.010, 0.005, -0.004, -0.008};

std::vector<double> reference() {
    std::vector<double> img(kSize * kSize);
    for (std::size_t r = 0; r < kSize; ++r)
        for (std::size_t c = 0; c < kSize; ++c)
            img[r * kSize + c] = analytic(static_cast<double>(c), static_cast<double>(r));
    return img;
}

std::vector<double> deformed(double xc, double yc) {
    const double a = 1.0 + kP[2], b = kP[3], c = kP[4], d = 1.0 + kP[5];
    const double det = a * d - b * c;
    std::vector<double> img(kSize * kSize);
    for (std::size_t r = 0; r < kSize; ++r)
        for (std::size_t col = 0; col < kSize; ++col) {
            const double ex = static_cast<double>(col) - xc - kP[0];
            const double ey = static_cast<double>(r) - yc - kP[1];
            const double X = xc + (d * ex - b * ey) / det;
            const double Y = yc + (-c * ex + a * ey) / det;
            img[r * kSize + col] = analytic(X, Y);
        }
    return img;
}

rdic::BSplineImage spline(const std::vector<double>& img, int degree = 3) {
    return rdic::BSplineImage(img.data(), kSize, kSize, degree);
}

bool all_nan(const rdic::IcgnPoint& r, int np) {
    bool ok = std::isnan(r.znssd);
    for (int k = 0; k < np; ++k) ok = ok && std::isnan(r.p[k]) && std::isnan(r.sigma[k]);
    return ok;
}

void test_shape() {
    // Primer orden: composición exacta frente a la fórmula cerrada W(p)∘W(dp)⁻¹ en un punto.
    const double p[6] = {0.4, -0.3, 0.02, -0.01, 0.015, -0.005};
    const double dp[6] = {0.05, 0.02, -0.003, 0.004, 0.002, 0.001};
    double out[6];
    CHECK(rdic::compose_inverse_update(p, dp, 1, out));
    const double dx = 7.0, dy = -5.0;
    // W(dp)⁻¹(Δ): resolver Δ' + d(Δ'; dp) = Δ
    const double a = 1.0 + dp[2], b = dp[3], c = dp[4], d = 1.0 + dp[5], det = a * d - b * c;
    const double ex = dx - dp[0], ey = dy - dp[1];
    const double qx = (d * ex - b * ey) / det, qy = (-c * ex + a * ey) / det;
    double ux, uy, vx, vy;
    rdic::displacement(p, 1, qx, qy, ux, uy);
    rdic::displacement(out, 1, dx, dy, vx, vy);
    CHECK_NEAR(dx + vx, qx + ux, 1e-12);
    CHECK_NEAR(dy + vy, qy + uy, 1e-12);
    // Identidad, ½ de las segundas derivadas y W(dp) no invertible.
    const double zero[12] = {};
    double z[12];
    CHECK(rdic::compose_inverse_update(zero, zero, 2, z));
    for (double v : z) CHECK(v == 0.0);
    double q[12] = {};
    q[6] = 0.3;  // uxx
    rdic::displacement(q, 2, 2.0, 1.0, ux, uy);
    CHECK_NEAR(ux, 0.5 * 0.3 * 4.0, 1e-15);
    const double sing[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 0.0};
    CHECK(!rdic::compose_inverse_update(p, sing, 1, out));
    // warp_matrix y params_from_matrix son inversas.
    const double p2[12] = {0.3, -0.2, 0.01, -0.005, 0.004, 0.008, 2e-4, -1e-4, 1.5e-4, 3e-4, -2e-4, 1e-4};
    double M[36], back[12];
    rdic::warp_matrix(p2, 2, M);
    rdic::params_from_matrix(M, 2, back);
    for (int k = 0; k < 12; ++k) CHECK_NEAR(back[k], p2[k], 1e-15);
    bool threw = false;
    try {
        rdic::n_params(3);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

void test_analytic() {
    const double xc = 100.5, yc = 80.25;
    const auto f = spline(reference());
    const auto g = spline(deformed(xc, yc));
    rdic::IcgnOptions opts;
    const double p0[6] = {kP[0] + 0.3, kP[1] - 0.4, 0.0, 0.0, 0.0, 0.0};
    rdic::icgn_check(f, g, opts);
    const rdic::IcgnPoint r = rdic::icgn(f, g, xc, yc, p0, opts);
    CHECK(r.status == rdic::kConverged);
    CHECK(r.iterations >= 1 && r.iterations <= 6);
    for (int k = 0; k < 2; ++k) CHECK_NEAR(r.p[k], kP[k], 1e-4);
    for (int k = 2; k < 6; ++k) CHECK_NEAR(r.p[k], kP[k], 1e-5);
    CHECK(r.znssd >= 0.0 && r.znssd < 1e-6);
    for (int k = 0; k < 6; ++k) CHECK(std::isfinite(r.sigma[k]) && r.sigma[k] > 0.0);

    // Orden 2 sobre la misma afín: segundas derivadas ≈ 0.
    rdic::IcgnOptions o2;
    o2.order = 2;
    double p02[12] = {};
    p02[0] = p0[0];
    p02[1] = p0[1];
    const rdic::IcgnPoint r2 = rdic::icgn(f, g, xc, yc, p02, o2);
    CHECK(r2.status == rdic::kConverged);
    for (int k = 0; k < 2; ++k) CHECK_NEAR(r2.p[k], kP[k], 1e-3);
    for (int k = 6; k < 12; ++k) CHECK_NEAR(r2.p[k], 0.0, 1e-5);

    // max_iter = 1: estado 1 y NaN; con nan_on_failure = false, la p tras una actualización.
    rdic::IcgnOptions o1;
    o1.max_iter = 1;
    const rdic::IcgnPoint r1 = rdic::icgn(f, g, xc, yc, p0, o1);
    CHECK(r1.status == rdic::kMaxIter && r1.iterations == 1 && all_nan(r1, 6));
    o1.nan_on_failure = false;
    const rdic::IcgnPoint r1b = rdic::icgn(f, g, xc, yc, p0, o1);
    CHECK(r1b.status == rdic::kMaxIter && std::isfinite(r1b.p[0]) && std::isfinite(r1b.znssd));
    CHECK(std::fabs(r1b.p[0] - kP[0]) < 0.3);
}

void test_degenerate() {
    {  // valores por defecto (D-045)
        const rdic::IcgnOptions d;
        CHECK(d.subset == 25 && d.order == 1 && d.tol == 1e-4 && d.max_iter == 35 && d.nan_on_failure);
    }
    const std::vector<double> flat(kSize * kSize, 1234.0);
    // Franjas verticales (columnas de v nulas: pivote 0) y diagonales (columnas de u y v iguales), y franjas
    // con una perturbación determinista de 1e-5 DN: H casi singular con un pivote positivo diminuto, que solo
    // detecta el umbral del pivote (sin él, el IC-GN "converge" a una solución sin determinar).
    std::vector<double> fringes(kSize * kSize), diagonal(kSize * kSize), nearly(kSize * kSize);
    for (std::size_t r = 0; r < kSize; ++r)
        for (std::size_t c = 0; c < kSize; ++c) {
            const double x = static_cast<double>(c), y = static_cast<double>(r);
            fringes[r * kSize + c] = 1000.0 + 300.0 * std::cos(2.0 * kPi * x / 20.0);
            diagonal[r * kSize + c] = 1000.0 + 300.0 * std::cos(2.0 * kPi * (x + y) / 20.0);
            const double wiggle = std::cos(0.7 * y * y + 1.3 * x * y + 0.4 * x);
            nearly[r * kSize + c] = fringes[r * kSize + c] + 1e-5 * wiggle;
        }
    const auto ref = reference();
    const double zero[6] = {};
    rdic::IcgnOptions opts;

    const auto fl = spline(flat);
    CHECK(rdic::icgn(fl, fl, 100, 100, zero, opts).status == rdic::kConstant);
    const auto fr = spline(fringes);
    const rdic::IcgnPoint s = rdic::icgn(fr, fr, 100, 100, zero, opts);
    CHECK(s.status == rdic::kSingular && all_nan(s, 6));
    const auto dg = spline(diagonal);
    const auto nr = spline(nearly);
    for (int order = 1; order <= 2; ++order) {
        rdic::IcgnOptions o;
        o.order = order;
        const double z12[12] = {};
        CHECK(rdic::icgn(dg, dg, 100, 100, z12, o).status == rdic::kSingular);
        CHECK(rdic::icgn(nr, nr, 100, 100, z12, o).status == rdic::kSingular);
    }

    const auto f = spline(ref);
    const int edge = 12 + rdic::icgn_margin(3);
    CHECK(rdic::icgn(f, f, edge, 100, zero, opts).status == rdic::kConverged);
    CHECK(rdic::icgn(f, f, edge - 1, 100, zero, opts).status == rdic::kOutside);
    CHECK(rdic::icgn(f, f, 100, static_cast<double>(kSize) - edge, zero, opts).status == rdic::kOutside);
    const double far[6] = {80.0, 0, 0, 0, 0, 0};
    CHECK(rdic::icgn(f, f, 100, 100, far, opts).status == rdic::kOutside);
    const double bad[6] = {std::numeric_limits<double>::quiet_NaN(), 0, 0, 0, 0, 0};
    CHECK(rdic::icgn(f, f, 100, 100, bad, opts).status == rdic::kDiverged);

    // Opciones e imágenes inválidas
    const auto f5 = spline(ref, 5);
    const std::vector<double> small(100 * 100, 1.0);
    const rdic::BSplineImage sm(small.data(), 100, 100, 3);
    int thrown = 0;
    auto expect_throw = [&](const rdic::BSplineImage& a, const rdic::BSplineImage& b, rdic::IcgnOptions o) {
        try {
            rdic::icgn_check(a, b, o);
        } catch (const std::invalid_argument&) {
            ++thrown;
        }
    };
    rdic::IcgnOptions o = opts;
    o.subset = 24;
    expect_throw(f, f, o);
    o = opts;
    o.subset = 3;
    expect_throw(f, f, o);
    o = opts;
    o.order = 3;
    expect_throw(f, f, o);
    o = opts;
    o.tol = -1.0;
    expect_throw(f, f, o);
    o = opts;
    o.max_iter = 0;
    expect_throw(f, f, o);
    expect_throw(f, f5, opts);
    expect_throw(f, sm, opts);
    CHECK(thrown == 7);
}

void test_batch() {
    // Cada POI es idéntico bit a bit dentro de cualquier lote (D-038).
    const auto f = spline(reference());
    const auto g = spline(deformed(100.0, 80.0));
    rdic::IcgnOptions opts;
    const std::size_t n = 6;
    const double x[n] = {100.0, 60.0, 140.0, 3.0, 120.5, 90.25};
    const double y[n] = {80.0, 60.0, 120.0, 3.0, 70.75, 130.0};
    std::vector<double> p0(n * 6, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        p0[i * 6] = kP[0];
        p0[i * 6 + 1] = kP[1];
    }
    std::vector<double> p(n * 6), sg(n * 6), zn(n);
    std::vector<std::int16_t> it(n);
    std::vector<std::uint8_t> st(n);
    rdic::icgn_batch(f, g, x, y, p0.data(), n, opts, p.data(), zn.data(), it.data(), st.data(), sg.data());
    CHECK(st[3] == rdic::kOutside);
    for (std::size_t i = 0; i < n; ++i) {
        const rdic::IcgnPoint r = rdic::icgn(f, g, x[i], y[i], &p0[i * 6], opts);
        CHECK(st[i] == r.status && it[i] == r.iterations);
        for (int k = 0; k < 6; ++k) {
            const bool same = (std::isnan(p[i * 6 + k]) && std::isnan(r.p[k])) || p[i * 6 + k] == r.p[k];
            CHECK(same);
        }
    }
    // Lote invertido
    double xr[n], yr[n];
    std::vector<double> p0r(n * 6), pr(n * 6), sgr(n * 6), znr(n);
    std::vector<std::int16_t> itr(n);
    std::vector<std::uint8_t> str(n);
    for (std::size_t i = 0; i < n; ++i) {
        xr[i] = x[n - 1 - i];
        yr[i] = y[n - 1 - i];
        for (int k = 0; k < 6; ++k) p0r[i * 6 + k] = p0[(n - 1 - i) * 6 + k];
    }
    rdic::icgn_batch(f, g, xr, yr, p0r.data(), n, opts, pr.data(), znr.data(), itr.data(), str.data(),
                     sgr.data());
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t j = n - 1 - i;
        CHECK(str[i] == st[j]);
        if (st[j] == rdic::kConverged) {
            for (int k = 0; k < 6; ++k) CHECK(pr[i * 6 + k] == p[j * 6 + k]);
            CHECK(znr[i] == zn[j]);
        }
    }
}

}  // namespace

int main() {
    test_shape();
    test_analytic();
    test_degenerate();
    test_batch();
    return rdic_test::report("test_icgn");
}
