// Núcleo numérico de richelieu_dic.
// Las funciones trabajan sobre punteros y tamaños para no depender de Python;
// los bindings (cpp/bindings/module.cpp) se encargan de validar los arrays NumPy.
#pragma once

#include <cstddef>
#include <string>

namespace rdic {

/// Versión del núcleo (coincide con la del proyecto CMake).
std::string version();

/// Criterio ZNSSD entre dos subsets del mismo tamaño.
/// Devuelve un valor en [0, 4]; 0 = coincidencia perfecta.
/// Equivale a 2 (1 - ZNCC). Lanza std::invalid_argument si n < 2 o algún subset es constante.
double znssd(const double* f, const double* g, std::size_t n);

/// Coeficiente de correlación cruzada normalizada de media cero, en [-1, 1].
double zncc(const double* f, const double* g, std::size_t n);

}  // namespace rdic
