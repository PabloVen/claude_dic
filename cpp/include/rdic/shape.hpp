// Funciones de forma del subset (T-09). Especificación: referencia NumPy en
// src/richelieu_dic/dic2d/shape.py (T-07; D-032, D-042; Anexo A.1 y A.4 de plan_etapa2.md).
//
// p = (u, v, ux, uy, vx, vy, uxx, uyy, vxx, vyy, uxy, vxy); el primer orden usa los 6 primeros.
//   d_x = u + ux·Δx + uy·Δy + ½·uxx·Δx² + ½·uyy·Δy² + uxy·Δx·Δy   (d_y igual con v)
// Matriz del warp: 3 × 3 sobre (Δx, Δy, 1) (exacta) o 6 × 6 sobre (Δx², Δx·Δy, Δy², Δx, Δy, 1), truncada en
// grado 2; fila a fila. Actualización compuesta inversa: M(p)·M(dp)⁻¹.
#pragma once

namespace rdic {

/// Número de parámetros: 6 (orden 1) o 12 (orden 2). Lanza std::invalid_argument con otro orden.
int n_params(int order);

/// Desplazamiento (ux, uy) del punto Δ = (dx, dy) del subset.
void displacement(const double* p, int order, double dx, double dy, double& ux, double& uy);

/// Matriz del warp, 3 × 3 (orden 1) o 6 × 6 (orden 2), fila a fila en M.
void warp_matrix(const double* p, int order, double* M);

/// Parámetros a partir de la matriz del warp (filas de x' e y'); inversa de warp_matrix.
void params_from_matrix(const double* M, int order, double* p);

/// p ∘ dp⁻¹ = M(p)·M(dp)⁻¹ en out (n_params(order) valores; puede no coincidir con p ni dp).
/// Devuelve false, sin escribir out, si W(dp) no es invertible: |det(I + ∇d(0; dp))| <= 1e-12 o no finito.
bool compose_inverse_update(const double* p, const double* dp, int order, double* out);

}  // namespace rdic
