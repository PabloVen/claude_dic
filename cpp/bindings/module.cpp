// Bindings pybind11 del núcleo. Solo validan y adaptan arrays; la numérica vive en rdic_core.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "rdic/core.hpp"

namespace py = pybind11;

namespace {

using Array = py::array_t<double, py::array::c_style | py::array::forcecast>;

void check_pair(const Array& f, const Array& g) {
    if (f.size() != g.size())
        throw std::invalid_argument("f y g deben tener el mismo número de elementos");
}

double znssd_py(const Array& f, const Array& g) {
    check_pair(f, g);
    const double* pf = f.data();
    const double* pg = g.data();
    const auto n = static_cast<std::size_t>(f.size());
    py::gil_scoped_release release;  // el cálculo no toca objetos Python
    return rdic::znssd(pf, pg, n);
}

double zncc_py(const Array& f, const Array& g) {
    check_pair(f, g);
    const double* pf = f.data();
    const double* pg = g.data();
    const auto n = static_cast<std::size_t>(f.size());
    py::gil_scoped_release release;
    return rdic::zncc(pf, pg, n);
}

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "Núcleo numérico C++ de richelieu_dic";
    m.def("version", &rdic::version, "Versión del núcleo C++");
    m.def("znssd", &znssd_py, py::arg("f"), py::arg("g"),
          "Criterio ZNSSD entre dos subsets (0 = coincidencia perfecta).");
    m.def("zncc", &zncc_py, py::arg("f"), py::arg("g"),
          "Correlación cruzada normalizada de media cero, en [-1, 1].");
}
