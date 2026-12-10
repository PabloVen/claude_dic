// IC-GN con ZNSSD (T-09). Especificación: referencia NumPy en src/richelieu_dic/dic2d/icgn.py (T-08;
// Anexo A.3–A.7 de plan_etapa2.md, D-038, D-041 y D-043).
//
// Para cada POI (x, y) de la referencia, el subset son las posiciones (x + Δx, y + Δy) con Δ entero en
// [−M, M]², L = 2M + 1. Gauss-Newton compuesto inverso con el jacobiano centrado y proyectado
// ortogonalmente a la referencia normalizada (D-043); Hessiana factorizada por Cholesky en los parámetros
// escalados de A.5.
// Sin estado compartido entre POI (D-038): el resultado de cada uno no depende del lote. Las imágenes son
// BSplineImage (evaluación const), así que se puede llamar desde varios hilos a la vez.
#pragma once

#include <cstddef>
#include <cstdint>

#include "rdic/bspline.hpp"

namespace rdic {

/// Códigos de estado (A.7). El 5 (ZNCC bajo el umbral) y el 6 (no alcanzado) los asigna la propagación
/// (rdic/propagation.hpp), no icgn.
enum IcgnStatus : std::uint8_t {
    kConverged = 0,
    kMaxIter = 1,
    kSingular = 2,
    kOutside = 3,
    kConstant = 4,
    kLowZncc = 5,    ///< convergido, pero con ZNCC < zncc_min (se conservan znssd e iterations)
    kUnreached = 6,  ///< no elegible (fuera de la ROI) o no alcanzado
    kDiverged = 7,
};

struct IcgnOptions {
    int subset = 25;     ///< lado del subset, impar >= 5
    int order = 1;       ///< 1 (6 parámetros) o 2 (12)
    double tol = 1e-4;   ///< norma de A.5 de Δp, px; 0 = hacer exactamente max_iter actualizaciones (D-045)
    int max_iter = 35;   ///< actualizaciones como máximo, >= 1 (D-045)
    bool nan_on_failure = true;  ///< false: devolver la última p aunque el estado no sea 0 (diagnóstico)
};

struct IcgnPoint {
    double p[12];
    double sigma[12];
    double znssd;
    int iterations;
    std::uint8_t status;
};

/// Margen mínimo al borde de la imagen, px (D-041): 6 con la cúbica, 10 con la quíntica.
int icgn_margin(int degree);

/// Comprueba opciones e imágenes; lanza std::invalid_argument si no son válidas.
void icgn_check(const BSplineImage& ref, const BSplineImage& cur, const IcgnOptions& opts);

/// IC-GN en un POI. p0: n_params(order) valores. No valida (llamar antes a icgn_check).
IcgnPoint icgn(const BSplineImage& ref, const BSplineImage& cur, double x, double y, const double* p0,
               const IcgnOptions& opts);

/// IC-GN en n POI, en secuencia. p0, p, sigma: n × n_params(order) fila a fila. Valida una vez con
/// icgn_check.
void icgn_batch(const BSplineImage& ref, const BSplineImage& cur, const double* x, const double* y,
                const double* p0, std::size_t n, const IcgnOptions& opts, double* p, double* znssd,
                std::int16_t* iterations, std::uint8_t* status, double* sigma);

}  // namespace rdic
