// Macros mínimas de test sin dependencias externas (DE-4, D-033). Cada test es un ejecutable de
// un solo fichero que incluye esta cabecera y termina con `return rdic_test::report("nombre");`.
#pragma once

#include <cmath>
#include <cstdio>

namespace rdic_test {

inline int& failures() {
    static int n = 0;
    return n;
}

inline int report(const char* name) {
    if (failures() == 0) std::printf("%s: OK\n", name);
    else std::fprintf(stderr, "%s: %d fallos\n", name, failures());
    return failures() == 0 ? 0 : 1;
}

}  // namespace rdic_test

#define CHECK(cond)                                                                    \
    do {                                                                               \
        if (!(cond)) {                                                                 \
            std::fprintf(stderr, "FALLO %s:%d: %s\n", __FILE__, __LINE__, #cond);      \
            ++rdic_test::failures();                                                   \
        }                                                                              \
    } while (0)

// |a - b| <= tol, y falla si alguno es NaN.
#define CHECK_NEAR(a, b, tol)                                                          \
    do {                                                                               \
        const double rdic_a_ = (a), rdic_b_ = (b), rdic_t_ = (tol);                    \
        if (!(std::fabs(rdic_a_ - rdic_b_) <= rdic_t_)) {                              \
            std::fprintf(stderr, "FALLO %s:%d: %s = %.17g, %s = %.17g, tol %.3g\n",   \
                         __FILE__, __LINE__, #a, rdic_a_, #b, rdic_b_, rdic_t_);       \
            ++rdic_test::failures();                                                   \
        }                                                                              \
    } while (0)
