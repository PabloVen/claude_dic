#include "rdic/shape.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace rdic {

namespace {

constexpr double kDetMin = 1e-12;  // |det(I + ∇d)| mínimo para invertir M(dp) (shape.DET_MIN)

int size_of(int order) { return order == 1 ? 3 : 6; }

// Coeficientes de x' = Δx + d_x e y' = Δy + d_y sobre la base del orden (shape._rows).
void rows(const double* p, int order, double* a, double* b) {
    const double u = p[0], v = p[1], ux = p[2], uy = p[3], vx = p[4], vy = p[5];
    if (order == 1) {  // base (Δx, Δy, 1)
        a[0] = 1.0 + ux; a[1] = uy; a[2] = u;
        b[0] = vx; b[1] = 1.0 + vy; b[2] = v;
        return;
    }
    const double uxx = p[6], uyy = p[7], vxx = p[8], vyy = p[9], uxy = p[10], vxy = p[11];
    // base (Δx², Δx·Δy, Δy², Δx, Δy, 1)
    a[0] = 0.5 * uxx; a[1] = uxy; a[2] = 0.5 * uyy; a[3] = 1.0 + ux; a[4] = uy; a[5] = u;
    b[0] = 0.5 * vxx; b[1] = vxy; b[2] = 0.5 * vyy; b[3] = vx; b[4] = 1.0 + vy; b[5] = v;
}

// Producto de dos polinomios de grado 2, truncado en grado 2 (shape._product2).
void product2(const double* c, const double* d, double* out) {
    const double c20 = c[0], c11 = c[1], c02 = c[2], c10 = c[3], c01 = c[4], c00 = c[5];
    const double d20 = d[0], d11 = d[1], d02 = d[2], d10 = d[3], d01 = d[4], d00 = d[5];
    out[0] = c10 * d10 + c20 * d00 + d20 * c00;
    out[1] = c10 * d01 + c01 * d10 + c11 * d00 + d11 * c00;
    out[2] = c01 * d01 + c02 * d00 + d02 * c00;
    out[3] = c10 * d00 + d10 * c00;
    out[4] = c01 * d00 + d01 * c00;
    out[5] = c00 * d00;
}

void check_order(int order) {
    if (order != 1 && order != 2)
        throw std::invalid_argument("orden no admitido: " + std::to_string(order) + " (solo 1 y 2)");
}

}  // namespace

int n_params(int order) {
    check_order(order);
    return order == 1 ? 6 : 12;
}

void displacement(const double* p, int order, double dx, double dy, double& ux, double& uy) {
    ux = p[0] + p[2] * dx + p[3] * dy;
    uy = p[1] + p[4] * dx + p[5] * dy;
    if (order == 2) {
        const double dx2 = dx * dx, dy2 = dy * dy, dxy = dx * dy;
        ux = ux + 0.5 * p[6] * dx2 + 0.5 * p[7] * dy2 + p[10] * dxy;
        uy = uy + 0.5 * p[8] * dx2 + 0.5 * p[9] * dy2 + p[11] * dxy;
    }
}

void warp_matrix(const double* p, int order, double* M) {
    check_order(order);
    double a[6], b[6];
    rows(p, order, a, b);
    if (order == 1) {
        for (int j = 0; j < 3; ++j) {
            M[j] = a[j];
            M[3 + j] = b[j];
        }
        M[6] = 0.0; M[7] = 0.0; M[8] = 1.0;
        return;
    }
    product2(a, a, M);
    product2(a, b, M + 6);
    product2(b, b, M + 12);
    for (int j = 0; j < 6; ++j) {
        M[18 + j] = a[j];
        M[24 + j] = b[j];
        M[30 + j] = j == 5 ? 1.0 : 0.0;
    }
}

void params_from_matrix(const double* M, int order, double* p) {
    check_order(order);
    if (order == 1) {
        const double* a = M;
        const double* b = M + 3;
        p[0] = a[2]; p[1] = b[2]; p[2] = a[0] - 1.0; p[3] = a[1]; p[4] = b[0]; p[5] = b[1] - 1.0;
        return;
    }
    const double* a = M + 18;
    const double* b = M + 24;
    p[0] = a[5]; p[1] = b[5]; p[2] = a[3] - 1.0; p[3] = a[4]; p[4] = b[3]; p[5] = b[4] - 1.0;
    p[6] = 2.0 * a[0]; p[7] = 2.0 * a[2]; p[8] = 2.0 * b[0]; p[9] = 2.0 * b[2]; p[10] = a[1]; p[11] = b[1];
}

bool compose_inverse_update(const double* p, const double* dp, int order, double* out) {
    check_order(order);
    const double det = (1.0 + dp[2]) * (1.0 + dp[5]) - dp[3] * dp[4];
    if (!std::isfinite(det) || std::fabs(det) <= kDetMin) return false;
    const int k = size_of(order);
    double Mp[36], Mdp[36];
    warp_matrix(p, order, Mp);
    warp_matrix(dp, order, Mdp);
    // M = M(p)·M(dp)⁻¹  <=>  M(dp)ᵀ·Mᵀ = M(p)ᵀ. LU con pivote parcial sobre A = M(dp)ᵀ, B = M(p)ᵀ.
    double A[36], B[36];
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            A[i * k + j] = Mdp[j * k + i];
            B[i * k + j] = Mp[j * k + i];
        }
    for (int c = 0; c < k; ++c) {
        int piv = c;
        for (int i = c + 1; i < k; ++i)
            if (std::fabs(A[i * k + c]) > std::fabs(A[piv * k + c])) piv = i;
        if (A[piv * k + c] == 0.0) return false;
        if (piv != c)
            for (int j = 0; j < k; ++j) {
                std::swap(A[c * k + j], A[piv * k + j]);
                std::swap(B[c * k + j], B[piv * k + j]);
            }
        for (int i = c + 1; i < k; ++i) {
            const double l = A[i * k + c] / A[c * k + c];
            for (int j = c; j < k; ++j) A[i * k + j] -= l * A[c * k + j];
            for (int j = 0; j < k; ++j) B[i * k + j] -= l * B[c * k + j];
        }
    }
    double X[36];  // X = Mᵀ
    for (int j = 0; j < k; ++j)
        for (int i = k - 1; i >= 0; --i) {
            double s = B[i * k + j];
            for (int m = i + 1; m < k; ++m) s -= A[i * k + m] * X[m * k + j];
            X[i * k + j] = s / A[i * k + i];
        }
    double M[36];
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) M[i * k + j] = X[j * k + i];
    params_from_matrix(M, order, out);
    return true;
}

}  // namespace rdic
