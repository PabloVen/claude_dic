// Propagación guiada por fiabilidad sobre una rejilla de POI (T-12). Especificación: referencia NumPy en
// src/richelieu_dic/dic2d/propagation.py (Anexo A.6 de plan_etapa2.md, D-038 y D-047).
//
// Rejilla de nx × ny POI en orden de filas: el POI k está en (x0 + (k % nx)·step, y0 + (k / nx)·step). Cada
// semilla se evalúa con el IC-GN desde su p0; los POI aceptados (estado 0 y ZNCC = 1 − ZNSSD/2 >= zncc_min)
// entran en un montículo mínimo por (ZNSSD, índice). Al sacar uno, sus vecinos a 4 elegibles y aún sin evaluar
// se evalúan una sola vez desde la función de forma del padre evaluada en el vecino (transfer_params).
#pragma once

#include <cstddef>
#include <cstdint>

#include "rdic/bspline.hpp"
#include "rdic/icgn.hpp"

namespace rdic {

// Estados: IcgnStatus de rdic/icgn.hpp, incluidos kLowZncc (5) y kUnreached (6).

struct GridSpec {
    long x0 = 0;  ///< columna del primer POI, px
    long y0 = 0;  ///< fila del primer POI, px
    long step = 8;
    std::size_t nx = 0;
    std::size_t ny = 0;
};

struct PropagationOptions {
    IcgnOptions icgn;       ///< nan_on_failure se ignora: siempre NaN con estado distinto de 0
    double zncc_min = 0.8;  ///< A.6, provisional
};

/// Valor inicial en un vecino a Δ = (dx, dy): d(Δ; p) y sus derivadas en Δ (A.6). out puede no ser p.
void transfer_params(const double* p, double dx, double dy, int order, double* out);

/// Comprueba imágenes, rejilla, opciones y semillas; lanza std::invalid_argument si no son válidas.
void propagation_check(const BSplineImage& ref, const BSplineImage& cur, const GridSpec& grid,
                       const std::uint8_t* eligible, const std::int64_t* seeds, std::size_t n_seeds,
                       const PropagationOptions& opts);

/// Propagación completa. eligible: nx·ny (0 o 1); seed_p0: n_seeds × n_params(order). Salidas de nx·ny
/// elementos (p y sigma, nx·ny × n_params(order)). Valida con propagation_check.
void propagate(const BSplineImage& ref, const BSplineImage& cur, const GridSpec& grid,
               const std::uint8_t* eligible, const std::int64_t* seeds, const double* seed_p0,
               std::size_t n_seeds, const PropagationOptions& opts, double* p, double* znssd,
               std::int16_t* iterations, std::uint8_t* status, double* sigma);

}  // namespace rdic
