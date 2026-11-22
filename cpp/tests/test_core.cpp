// Tests mínimos del núcleo sin dependencias externas (se ejecutan con ctest).
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "rdic/core.hpp"

static int failures = 0;

#define CHECK(cond)                                                       \
    do {                                                                  \
        if (!(cond)) {                                                    \
            std::fprintf(stderr, "FALLO %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            ++failures;                                                   \
        }                                                                 \
    } while (0)

int main() {
    std::vector<double> f = {1, 5, 2, 8, 3, 9, 4, 7};
    std::vector<double> g(f.size());

    // Invariancia a cambio afín de intensidad: g = a f + b  ->  ZNSSD = 0.
    for (std::size_t i = 0; i < f.size(); ++i) g[i] = 3.7 * f[i] + 120.0;
    CHECK(std::abs(rdic::znssd(f.data(), g.data(), f.size())) < 1e-14);
    CHECK(std::abs(rdic::zncc(f.data(), g.data(), f.size()) - 1.0) < 1e-14);

    // Anticorrelación: g = -f  ->  ZNCC = -1, ZNSSD = 4.
    for (std::size_t i = 0; i < f.size(); ++i) g[i] = -f[i];
    CHECK(std::abs(rdic::znssd(f.data(), g.data(), f.size()) - 4.0) < 1e-14);

    // Valor de referencia calculado con NumPy: f vs g2.
    std::vector<double> g2 = {2, 4, 3, 7, 3, 8, 6, 6};
    const double ref = 0.14181298666350162;  // 2 * (1 - np.corrcoef(f, g2)[0, 1])
    CHECK(std::abs(rdic::znssd(f.data(), g2.data(), f.size()) - ref) < 1e-12);

    // Subset constante -> excepción.
    std::vector<double> c(f.size(), 5.0);
    bool threw = false;
    try {
        rdic::znssd(f.data(), c.data(), f.size());
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    CHECK(threw);

    CHECK(rdic::version() == RDIC_VERSION);

    if (failures == 0) std::printf("test_core: OK\n");
    return failures == 0 ? 0 : 1;
}
