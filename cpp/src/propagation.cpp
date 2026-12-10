#include "rdic/propagation.hpp"

#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "rdic/shape.hpp"

namespace rdic {

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// (fila, columna): arriba, abajo, izquierda, derecha, como la referencia.
constexpr int kNeighbors[4][2] = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}};

}  // namespace

void transfer_params(const double* p, double dx, double dy, int order, double* out) {
    const int np = n_params(order);
    double q[12];
    for (int k = 0; k < np; ++k) q[k] = p[k];
    // Mismo orden de operaciones que transfer_params de la referencia.
    q[0] = p[0] + p[2] * dx + p[3] * dy;
    q[1] = p[1] + p[4] * dx + p[5] * dy;
    if (order == 2) {
        const double uxx = p[6], uyy = p[7], vxx = p[8], vyy = p[9], uxy = p[10], vxy = p[11];
        q[0] += 0.5 * uxx * dx * dx + 0.5 * uyy * dy * dy + uxy * dx * dy;
        q[1] += 0.5 * vxx * dx * dx + 0.5 * vyy * dy * dy + vxy * dx * dy;
        q[2] = p[2] + uxx * dx + uxy * dy;
        q[3] = p[3] + uxy * dx + uyy * dy;
        q[4] = p[4] + vxx * dx + vxy * dy;
        q[5] = p[5] + vxy * dx + vyy * dy;
    }
    for (int k = 0; k < np; ++k) out[k] = q[k];
}

void propagation_check(const BSplineImage& ref, const BSplineImage& cur, const GridSpec& grid,
                       const std::uint8_t* eligible, const std::int64_t* seeds, std::size_t n_seeds,
                       const PropagationOptions& opts) {
    icgn_check(ref, cur, opts.icgn);
    if (!(opts.zncc_min >= -1.0 && opts.zncc_min <= 1.0))
        throw std::invalid_argument("zncc_min debe estar en [-1, 1]");
    if (grid.step < 1) throw std::invalid_argument("el paso de la rejilla debe ser >= 1");
    if (grid.nx == 0 || grid.ny == 0) throw std::invalid_argument("rejilla vacía");
    const long lo = opts.icgn.subset / 2 + icgn_margin(ref.degree());
    const long last_x = grid.x0 + static_cast<long>(grid.nx - 1) * grid.step;
    const long last_y = grid.y0 + static_cast<long>(grid.ny - 1) * grid.step;
    if (grid.x0 < lo || grid.y0 < lo || last_x > static_cast<long>(ref.cols()) - 1 - lo ||
        last_y > static_cast<long>(ref.rows()) - 1 - lo)
        throw std::invalid_argument("la rejilla no corresponde a esta imagen, subset y grado");
    const std::size_t n = grid.nx * grid.ny;
    std::vector<char> seen(n, 0);
    for (std::size_t s = 0; s < n_seeds; ++s) {
        const std::int64_t k = seeds[s];
        if (k < 0 || static_cast<std::size_t>(k) >= n)
            throw std::invalid_argument("índice de semilla fuera de la rejilla");
        const auto kk = static_cast<std::size_t>(k);
        if (seen[kk]) throw std::invalid_argument("semillas repetidas");
        seen[kk] = 1;
        if (!eligible[kk]) throw std::invalid_argument("alguna semilla no es elegible (fuera de la ROI)");
    }
}

void propagate(const BSplineImage& ref, const BSplineImage& cur, const GridSpec& grid,
               const std::uint8_t* eligible, const std::int64_t* seeds, const double* seed_p0,
               std::size_t n_seeds, const PropagationOptions& opts, double* p, double* znssd,
               std::int16_t* iterations, std::uint8_t* status, double* sigma) {
    propagation_check(ref, cur, grid, eligible, seeds, n_seeds, opts);
    IcgnOptions io = opts.icgn;
    io.nan_on_failure = true;
    const auto np = static_cast<std::size_t>(n_params(io.order));
    const std::size_t nx = grid.nx, ny = grid.ny, n = nx * ny;
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < np; ++j) {
            p[k * np + j] = kNaN;
            sigma[k * np + j] = kNaN;
        }
        znssd[k] = kNaN;
        iterations[k] = 0;
        status[k] = kUnreached;
    }
    std::vector<char> evaluated(n, 0);
    using Entry = std::pair<double, std::size_t>;  // (ZNSSD, índice): desempate por índice de rejilla
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> heap;

    auto evaluate = [&](std::size_t k, const double* p0) {
        evaluated[k] = 1;
        const double x = static_cast<double>(grid.x0 + static_cast<long>(k % nx) * grid.step);
        const double y = static_cast<double>(grid.y0 + static_cast<long>(k / nx) * grid.step);
        const IcgnPoint r = icgn(ref, cur, x, y, p0, io);
        std::uint8_t st = r.status;
        iterations[k] = static_cast<std::int16_t>(r.iterations);
        if (st == kConverged && !(1.0 - r.znssd / 2.0 >= opts.zncc_min)) st = kLowZncc;
        status[k] = st;
        if (st == kConverged || st == kLowZncc) znssd[k] = r.znssd;
        if (st == kConverged) {
            for (std::size_t j = 0; j < np; ++j) {
                p[k * np + j] = r.p[j];
                sigma[k * np + j] = r.sigma[j];
            }
            heap.emplace(r.znssd, k);
        }
    };

    for (std::size_t s = 0; s < n_seeds; ++s) evaluate(static_cast<std::size_t>(seeds[s]), seed_p0 + s * np);
    double p0[12];
    while (!heap.empty()) {
        const std::size_t k = heap.top().second;
        heap.pop();
        const long i = static_cast<long>(k / nx), j = static_cast<long>(k % nx);
        for (const auto& d : kNeighbors) {
            const long a = i + d[0], b = j + d[1];
            if (a < 0 || b < 0 || a >= static_cast<long>(ny) || b >= static_cast<long>(nx)) continue;
            const auto kk = static_cast<std::size_t>(a) * nx + static_cast<std::size_t>(b);
            if (!eligible[kk] || evaluated[kk]) continue;
            transfer_params(p + k * np, static_cast<double>(d[1] * grid.step),
                            static_cast<double>(d[0] * grid.step), io.order, p0);
            evaluate(kk, p0);
        }
    }
}

}  // namespace rdic
