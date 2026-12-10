// Tests de rdic::propagate y rdic::transfer_params (T-12) sin dependencias externas (ctest).
//
// Autocontenidos: imagen analítica de 6 cosenos (como test_icgn.cpp) con una afín conocida, ROI con una U y un
// bloque aislado, transferencia de parámetros, argumentos inválidos e independencia del orden de las semillas.
// La comparación C++ = referencia NumPy está en src/tests/test_propagation.py (DE-4).
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "rdic/bspline.hpp"
#include "rdic/propagation.hpp"
#include "rdic/shape.hpp"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr std::size_t kSize = 200;
constexpr double kXc = 100.0, kYc = 100.0;
// x = X + u0 + H (X − Xc): (u0, v0, ux, uy, vx, vy).
const double kP[6] = {1.2, -0.8, 0.010, 0.005, -0.004, -0.008};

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

std::vector<double> reference() {
    std::vector<double> img(kSize * kSize);
    for (std::size_t r = 0; r < kSize; ++r)
        for (std::size_t c = 0; c < kSize; ++c)
            img[r * kSize + c] = analytic(static_cast<double>(c), static_cast<double>(r));
    return img;
}

std::vector<double> deformed() {
    const double a = 1.0 + kP[2], b = kP[3], c = kP[4], d = 1.0 + kP[5];
    const double det = a * d - b * c;
    std::vector<double> img(kSize * kSize);
    for (std::size_t r = 0; r < kSize; ++r)
        for (std::size_t col = 0; col < kSize; ++col) {
            const double ex = static_cast<double>(col) - kXc - kP[0];
            const double ey = static_cast<double>(r) - kYc - kP[1];
            img[r * kSize + col] = analytic(kXc + (d * ex - b * ey) / det, kYc + (-c * ex + a * ey) / det);
        }
    return img;
}

void truth(double x, double y, double* p) {
    p[0] = kP[0] + kP[2] * (x - kXc) + kP[3] * (y - kYc);
    p[1] = kP[1] + kP[4] * (x - kXc) + kP[5] * (y - kYc);
    for (int k = 2; k < 6; ++k) p[k] = kP[k];
}

// Rejilla de 20 × 20 POI, paso 8, desde (24, 24): dentro del margen de un subset de 25 con la cúbica (18 px).
rdic::GridSpec grid() {
    rdic::GridSpec g;
    g.x0 = 24;
    g.y0 = 24;
    g.step = 8;
    g.nx = 20;
    g.ny = 20;
    return g;
}

struct Out {
    std::vector<double> p, z, s;
    std::vector<std::int16_t> it;
    std::vector<std::uint8_t> st;
    explicit Out(std::size_t n) : p(n * 6), z(n), s(n * 6), it(n), st(n) {}
};

Out run(const rdic::BSplineImage& f, const rdic::BSplineImage& g, const std::vector<std::uint8_t>& eligible,
        const std::vector<std::int64_t>& seeds, const std::vector<double>& p0) {
    const rdic::GridSpec gs = grid();
    Out o(gs.nx * gs.ny);
    rdic::PropagationOptions opts;
    rdic::propagate(f, g, gs, eligible.data(), seeds.data(), p0.data(), seeds.size(), opts, o.p.data(),
                    o.z.data(), o.it.data(), o.st.data(), o.s.data());
    return o;
}

std::vector<double> seed_p0(const std::vector<std::int64_t>& seeds) {
    const rdic::GridSpec gs = grid();
    std::vector<double> p0;
    for (std::int64_t k : seeds) {
        double t[6];
        const auto kk = static_cast<std::size_t>(k);
        truth(static_cast<double>(gs.x0 + static_cast<long>(kk % gs.nx) * gs.step),
              static_cast<double>(gs.y0 + static_cast<long>(kk / gs.nx) * gs.step), t);
        p0.insert(p0.end(), {t[0] + 0.5, t[1] - 0.4, 0.0, 0.0, 0.0, 0.0});
    }
    return p0;
}

void test_afin_completa(const rdic::BSplineImage& f, const rdic::BSplineImage& g) {
    const rdic::GridSpec gs = grid();
    const std::size_t n = gs.nx * gs.ny;
    const std::vector<std::uint8_t> eligible(n, 1);
    const std::vector<std::int64_t> seeds = {210};
    const Out o = run(f, g, eligible, seeds, seed_p0(seeds));
    double maxerr = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        CHECK(o.st[k] == rdic::kConverged);
        double t[6];
        truth(static_cast<double>(gs.x0 + static_cast<long>(k % gs.nx) * gs.step),
              static_cast<double>(gs.y0 + static_cast<long>(k / gs.nx) * gs.step), t);
        maxerr = std::fmax(maxerr, std::hypot(o.p[k * 6] - t[0], o.p[k * 6 + 1] - t[1]));
        CHECK_NEAR(o.p[k * 6 + 2], t[2], 1e-4);
        CHECK(o.z[k] >= 0.0 && o.z[k] < 1e-3);
    }
    CHECK(maxerr <= 1e-3);
}

// U (columnas 2–4 y 14–16 de las filas 3–16, unidas por las filas 15–16) y un bloque aislado (filas 3–6,
// columnas 8–11). Una semilla en la U: la U entera, el bloque con estado 6 y NaN.
std::vector<std::uint8_t> u_mask() {
    const rdic::GridSpec gs = grid();
    std::vector<std::uint8_t> e(gs.nx * gs.ny, 0);
    for (std::size_t i = 0; i < gs.ny; ++i)
        for (std::size_t j = 0; j < gs.nx; ++j) {
            const bool arm = (i >= 3 && i <= 16) && ((j >= 2 && j <= 4) || (j >= 14 && j <= 16));
            const bool base = (i >= 15 && i <= 16) && (j >= 2 && j <= 16);
            const bool block = (i >= 3 && i <= 6) && (j >= 8 && j <= 11);
            e[i * gs.nx + j] = (arm || base || block) ? 1 : 0;
        }
    return e;
}

void test_u_y_bloque(const rdic::BSplineImage& f, const rdic::BSplineImage& g) {
    const rdic::GridSpec gs = grid();
    const std::vector<std::uint8_t> e = u_mask();
    const std::vector<std::int64_t> seeds = {3 * 20 + 3};  // arriba del brazo izquierdo
    const Out o = run(f, g, e, seeds, seed_p0(seeds));
    for (std::size_t i = 0; i < gs.ny; ++i)
        for (std::size_t j = 0; j < gs.nx; ++j) {
            const std::size_t k = i * gs.nx + j;
            const bool block = (i >= 3 && i <= 6) && (j >= 8 && j <= 11);
            if (e[k] && !block) {
                CHECK(o.st[k] == rdic::kConverged);
            } else {
                CHECK(o.st[k] == rdic::kUnreached);
                CHECK(std::isnan(o.p[k * 6]) && std::isnan(o.z[k]) && o.it[k] == 0);
            }
        }
    // Con una segunda semilla en el bloque, todo alcanzado; el orden de las semillas no cambia nada.
    const std::vector<std::int64_t> two = {63, 4 * 20 + 9};
    const std::vector<std::int64_t> two_r = {4 * 20 + 9, 63};
    const Out a = run(f, g, e, two, seed_p0(two));
    const Out b = run(f, g, e, two_r, seed_p0(two_r));
    for (std::size_t k = 0; k < gs.nx * gs.ny; ++k) {
        CHECK(a.st[k] == (e[k] ? rdic::kConverged : rdic::kUnreached));
        CHECK(a.st[k] == b.st[k] && a.it[k] == b.it[k]);
        for (int j = 0; j < 6; ++j) {
            const double x = a.p[k * 6 + j], y = b.p[k * 6 + j];
            CHECK((std::isnan(x) && std::isnan(y)) || x == y);
        }
    }
}

void test_umbral_zncc(const rdic::BSplineImage& f, const rdic::BSplineImage& g) {
    // Con zncc_min = 1 ningún POI se acepta: la semilla queda con estado 5 (ZNSSD conservada) y no propaga.
    const rdic::GridSpec gs = grid();
    const std::size_t n = gs.nx * gs.ny;
    const std::vector<std::uint8_t> e(n, 1);
    const std::vector<std::int64_t> seeds = {210};
    const std::vector<double> p0 = seed_p0(seeds);
    Out o(n);
    rdic::PropagationOptions opts;
    opts.zncc_min = 1.0;
    rdic::propagate(f, g, gs, e.data(), seeds.data(), p0.data(), 1, opts, o.p.data(), o.z.data(), o.it.data(),
                    o.st.data(), o.s.data());
    CHECK(o.st[210] == rdic::kLowZncc && std::isfinite(o.z[210]) && std::isnan(o.p[210 * 6]) && o.it[210] > 0);
    for (std::size_t k = 0; k < n; ++k)
        if (k != 210) CHECK(o.st[k] == rdic::kUnreached);
}

void test_transfer() {
    const double p1[6] = {1.0, -2.0, 0.01, 0.02, -0.03, 0.04};
    double q[12];
    rdic::transfer_params(p1, 8.0, -16.0, 1, q);
    CHECK_NEAR(q[0], 1.0 + 0.08 - 0.32, 1e-15);
    CHECK_NEAR(q[1], -2.0 - 0.24 - 0.64, 1e-15);
    for (int k = 2; k < 6; ++k) CHECK(q[k] == p1[k]);
    const double p2[12] = {1.0, -2.0, 0.01, 0.02, -0.03, 0.04, 1e-3, 2e-3, -1e-3, 3e-3, 5e-4, -4e-4};
    const double dx = 8.0, dy = -8.0;
    rdic::transfer_params(p2, dx, dy, 2, q);
    double ux, uy;
    rdic::displacement(p2, 2, dx, dy, ux, uy);
    CHECK_NEAR(q[0], ux, 1e-14);
    CHECK_NEAR(q[1], uy, 1e-14);
    // Derivadas por diferencias centrales del polinomio (exactas salvo redondeo en un polinomio de grado 2).
    const double h = 1e-3;
    double a1, b1, a2, b2;
    rdic::displacement(p2, 2, dx + h, dy, a1, b1);
    rdic::displacement(p2, 2, dx - h, dy, a2, b2);
    CHECK_NEAR(q[2], (a1 - a2) / (2 * h), 1e-9);
    CHECK_NEAR(q[4], (b1 - b2) / (2 * h), 1e-9);
    rdic::displacement(p2, 2, dx, dy + h, a1, b1);
    rdic::displacement(p2, 2, dx, dy - h, a2, b2);
    CHECK_NEAR(q[3], (a1 - a2) / (2 * h), 1e-9);
    CHECK_NEAR(q[5], (b1 - b2) / (2 * h), 1e-9);
    for (int k = 6; k < 12; ++k) CHECK(q[k] == p2[k]);
}

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

void test_argumentos(const rdic::BSplineImage& f, const rdic::BSplineImage& g) {
    const rdic::GridSpec gs = grid();
    const std::size_t n = gs.nx * gs.ny;
    std::vector<std::uint8_t> e(n, 1);
    const rdic::PropagationOptions opts;
    std::vector<std::int64_t> s = {5, 5};
    CHECK(throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 2, opts); }));  // repetidas
    s = {static_cast<std::int64_t>(n)};
    CHECK(throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 1, opts); }));  // fuera
    s = {-1};
    CHECK(throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 1, opts); }));
    s = {7};
    e[7] = 0;
    CHECK(throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 1, opts); }));  // no elegible
    e[7] = 1;
    CHECK(!throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 1, opts); }));
    rdic::GridSpec bad = gs;
    bad.x0 = 17;  // por debajo de 12 + 6
    CHECK(throws([&] { rdic::propagation_check(f, g, bad, e.data(), s.data(), 1, opts); }));
    bad = gs;
    bad.nx = 21;  // la última columna, 184, pasa de 199 − 18
    CHECK(throws([&] { rdic::propagation_check(f, g, bad, e.data(), s.data(), 1, opts); }));
    bad = gs;
    bad.step = 0;
    CHECK(throws([&] { rdic::propagation_check(f, g, bad, e.data(), s.data(), 1, opts); }));
    rdic::PropagationOptions o2;
    o2.zncc_min = 1.5;
    CHECK(throws([&] { rdic::propagation_check(f, g, gs, e.data(), s.data(), 1, o2); }));
}

}  // namespace

int main() {
    const std::vector<double> a = reference();
    const std::vector<double> b = deformed();
    const rdic::BSplineImage f(a.data(), kSize, kSize, 3);
    const rdic::BSplineImage g(b.data(), kSize, kSize, 3);
    test_transfer();
    test_afin_completa(f, g);
    test_u_y_bloque(f, g);
    test_umbral_zncc(f, g);
    test_argumentos(f, g);
    return rdic_test::report("test_propagation");
}
