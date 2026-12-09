// Tests de rdic::BSplineImage (T-05) sin dependencias externas (se ejecutan con ctest).
//
// Las constantes de referencia se calcularon con la referencia NumPy de T-04
// (richelieu_dic.dic2d, NumPy 2.4.6) sobre imágenes enteras deterministas:
//
//     img[r, c] = (r*37 + c*53 + r*c*11) % 97
//     c = bspline_prefilter_ref(img, degree)
//     f, fx, fy = bspline_value_grad_ref(c, x, y, degree)
//
// La imagen A (7 x 9) prueba la inicialización exacta (lados <= K) y la B (50 x 6), la truncada a lo
// largo de las filas (50 > K = 28 y 44) con el lado mínimo de la quíntica (6). La comparación masiva
// C++ = NumPy (10^4 puntos, coeficientes completos) está en src/tests/test_interpolation.py (DE-4).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "check.hpp"
#include "rdic/bspline.hpp"

namespace {

struct Coef {
    std::size_t r, c;
    double value;
};

struct Point {
    double x, y, f, fx, fy;
};

// Rango de las imágenes de prueba (0..96): la tolerancia es 1e-12 del mayor de |ref| y el rango.
constexpr double kScale = 96.0;
constexpr double kRel = 1e-12;

double tol(double ref) { return kRel * std::max(std::fabs(ref), kScale); }

std::vector<double> image(std::size_t rows, std::size_t cols) {
    std::vector<double> v(rows * cols);
    for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < cols; ++c) v[r * cols + c] = static_cast<double>((r * 37 + c * 53 + r * c * 11) % 97);
    return v;
}

// Imagen A (7 x 9), grado 3
const Coef kCoefA3[] = {
    {0, 0, -138.42953178694168},
    {3, 4, 43.500595238095194},
    {6, 8, -149.86009568180972},
};
const Point kPtsA3[] = {
    {0.0, 0.0, -1.4210854715202004e-14, 0.0, 0.0},
    {8.0, 6.0, 9.999999999999957, 0.0, -1.3322676295501878e-15},
    {3.25, 2.75, 63.90740000499093, 12.28847084205307, 45.845750272186244},
    {0.4, 5.9, 34.069489872686056, 20.828114960235673, -11.81467246017897},
    {7.6, 0.1, 51.69513143484764, -62.40100939821009, -6.509287232128726},
    {4.0, 3.0, 66.99999999999997, -6.38659793814434, -33.40384615384615},
};
// Imagen A (7 x 9), grado 5
const Coef kCoefA5[] = {
    {0, 0, -799.5509131192697},
    {3, 4, -31.510091741231925},
    {6, 8, -581.8394811341842},
};
const Point kPtsA5[] = {
    {0.0, 0.0, -3.12343900743528e-13, -1.6056600493641326e-14, 1.27675647831893e-15},
    {8.0, 6.0, 9.999999999999487, 4.864164626638967e-15, -2.3522850334245504e-15},
    {3.25, 2.75, 62.209841569041636, 12.287220830182978, 41.93003819599506},
    {0.4, 5.9, 34.166656375417205, 22.803524960276427, -9.686845630550717},
    {7.6, 0.1, 51.54847961131055, -65.29495500661126, -5.264335210124414},
    {4.0, 3.0, 66.99999999999991, -0.09233477701261478, -42.29549725721298},
};
// Imagen B (50 x 6), grado 3
const Coef kCoefB3[] = {
    {0, 0, -138.37685176012243},
    {25, 2, -119.11534673570299},
    {49, 5, 17.239553611367963},
};
const Point kPtsB3[] = {
    {0.0, 0.0, -7.105427357601002e-15, 0.0, 0.0},
    {5.0, 49.0, 19.999999999999996, 0.0, 2.220446049250313e-16},
    {2.3, 24.6, 54.97315007268658, 63.21024681371714, -69.33875904015132},
    {4.9, 1.2, 63.78016090643726, 20.154185200693004, -3.158534494591938},
    {0.7, 47.8, 35.30050774231214, -3.084169048306567, -49.58628762945301},
};
// Imagen B (50 x 6), grado 5
const Coef kCoefB5[] = {
    {0, 0, -793.6359289047474},
    {25, 2, -713.6516159774967},
    {49, 5, -68.03232138203522},
};
const Point kPtsB5[] = {
    {0.0, 0.0, -4.86846674085939e-13, -1.734723475976807e-15, -4.163336342344337e-16},
    {5.0, 49.0, 19.999999999999904, -6.938893903907228e-18, 1.0408340855860843e-16},
    {2.3, 24.6, 55.36528018508048, 65.92202309270887, -72.74605957025736},
    {4.9, 1.2, 63.9174718760698, 16.409316637561993, -3.9854209573274377},
    {0.7, 47.8, 34.62355826269762, -1.318228781493346, -46.06673343672655},
};

template <std::size_t NC, std::size_t NP>
void check_reference(std::size_t rows, std::size_t cols, int degree, const Coef (&coefs)[NC],
                     const Point (&pts)[NP]) {
    const auto img = image(rows, cols);
    const rdic::BSplineImage b(img.data(), rows, cols, degree);
    CHECK(b.rows() == rows && b.cols() == cols && b.degree() == degree);
    for (const Coef& k : coefs) CHECK_NEAR(b.coefficients()[k.r * cols + k.c], k.value, tol(k.value));
    for (const Point& p : pts) {
        double f, fx, fy;
        b.value_grad(p.x, p.y, f, fx, fy);
        CHECK_NEAR(f, p.f, tol(p.f));
        CHECK_NEAR(fx, p.fx, tol(p.fx));
        CHECK_NEAR(fy, p.fy, tol(p.fy));
        CHECK(b.value(p.x, p.y) == f);  // value y value_grad suman en el mismo orden
    }
    // bspline_prefilter en el sitio da los mismos coeficientes que la clase.
    auto c = img;
    rdic::bspline_prefilter(c.data(), rows, cols, degree);
    CHECK(std::equal(c.begin(), c.end(), b.coefficients()));
}

void check_properties(int degree) {
    const std::size_t rows = 12, cols = 17;
    const auto img = image(rows, cols);
    const rdic::BSplineImage b(img.data(), rows, cols, degree);

    // Muestras enteras: x = columna, y = fila (D-016).
    double worst = 0.0;
    for (std::size_t r = 0; r < rows; ++r)
        for (std::size_t c = 0; c < cols; ++c)
            worst = std::max(worst, std::fabs(b.value(static_cast<double>(c), static_cast<double>(r)) - img[r * cols + c]));
    CHECK(worst <= 1e-11 * kScale);

    // Constante en todo el dominio, con gradiente nulo.
    const std::vector<double> k(rows * cols, 42.5);
    const rdic::BSplineImage bk(k.data(), rows, cols, degree);
    for (double x : {0.0, 0.3, 5.5, 15.9, 16.0})
        for (double y : {0.0, 2.25, 11.0}) {
            double f, fx, fy;
            bk.value_grad(x, y, f, fx, fy);
            CHECK_NEAR(f, 42.5, 1e-10);
            CHECK_NEAR(fx, 0.0, 1e-10);
            CHECK_NEAR(fy, 0.0, 1e-10);
        }

    // Fuera del dominio o no finito: NaN en valor y gradiente.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double xs[] = {-1e-9, 16.0 + 1e-9, 3.0, 3.0, nan, inf};
    const double ys[] = {3.0, 3.0, -1e-9, 11.0 + 1e-9, 3.0, 3.0};
    double f[6], fx[6], fy[6], fv[6];
    b.evaluate(xs, ys, 6, f, fx, fy);
    b.evaluate(xs, ys, 6, fv, nullptr, nullptr);
    for (int i = 0; i < 6; ++i) CHECK(std::isnan(f[i]) && std::isnan(fx[i]) && std::isnan(fy[i]) && std::isnan(fv[i]));

    // evaluate con fx nulo y fy no nulo: error.
    bool threw = false;
    try {
        b.evaluate(xs, ys, 6, f, nullptr, fy);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);
}

template <class F>
bool throws_invalid(F fn) {
    try {
        fn();
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

void check_errors() {
    auto img = image(10, 10);
    for (int d : {0, 1, 2, 4, 6})
        CHECK(throws_invalid([&] { rdic::BSplineImage b(img.data(), 10, 10, d); }));
    CHECK(throws_invalid([&] { rdic::BSplineImage b(img.data(), 3, 10, 3); }));
    CHECK(throws_invalid([&] { rdic::BSplineImage b(img.data(), 10, 5, 5); }));
    CHECK(!throws_invalid([&] { rdic::BSplineImage b(img.data(), 4, 4, 3); }));
    CHECK(!throws_invalid([&] { rdic::BSplineImage b(img.data(), 6, 6, 5); }));
    const auto before = img;
    img[23] = std::numeric_limits<double>::quiet_NaN();
    CHECK(throws_invalid([&] { rdic::BSplineImage b(img.data(), 10, 10, 3); }));
    img[23] = before[23];
    img[57] = -std::numeric_limits<double>::infinity();
    auto copy = img;
    CHECK(throws_invalid([&] { rdic::bspline_prefilter(copy.data(), 10, 10, 5); }));
    CHECK(std::equal(copy.begin(), copy.end(), img.begin()));  // la validación va antes de modificar
}

}  // namespace

int main() {
    check_reference(7, 9, 3, kCoefA3, kPtsA3);
    check_reference(7, 9, 5, kCoefA5, kPtsA5);
    check_reference(50, 6, 3, kCoefB3, kPtsB3);
    check_reference(50, 6, 5, kCoefB5, kPtsB5);
    check_properties(3);
    check_properties(5);
    check_errors();
    return rdic_test::report("test_bspline");
}
