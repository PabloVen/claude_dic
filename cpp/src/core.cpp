#include "rdic/core.hpp"

#include <cmath>
#include <stdexcept>

namespace rdic {

std::string version() { return RDIC_VERSION; }

namespace {

// Media y desviación respecto a la media con suma compensada (Kahan) para que el
// resultado no dependa del orden de magnitud de las intensidades (12 bit o normalizadas).
struct Stats {
    double mean;
    double norm;  // sqrt(sum (x - mean)^2)
};

Stats stats(const double* x, std::size_t n) {
    double s = 0.0, c = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double y = x[i] - c;
        const double t = s + y;
        c = (t - s) - y;
        s = t;
    }
    const double mean = s / static_cast<double>(n);
    double ss = 0.0;
    c = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double d = x[i] - mean;
        const double y = d * d - c;
        const double t = ss + y;
        c = (t - ss) - y;
        ss = t;
    }
    return {mean, std::sqrt(ss)};
}

}  // namespace

double zncc(const double* f, const double* g, std::size_t n) {
    if (n < 2) throw std::invalid_argument("zncc: se necesitan al menos 2 muestras");
    const Stats sf = stats(f, n);
    const Stats sg = stats(g, n);
    if (sf.norm == 0.0 || sg.norm == 0.0)
        throw std::invalid_argument("zncc: subset de intensidad constante");
    double s = 0.0, c = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const double y = (f[i] - sf.mean) * (g[i] - sg.mean) - c;
        const double t = s + y;
        c = (t - s) - y;
        s = t;
    }
    return s / (sf.norm * sg.norm);
}

double znssd(const double* f, const double* g, std::size_t n) {
    return 2.0 * (1.0 - zncc(f, g, n));
}

}  // namespace rdic
