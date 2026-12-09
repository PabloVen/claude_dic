// Bindings pybind11 del núcleo. Solo validan y adaptan arrays; la numérica vive en rdic_core.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <tuple>
#include <vector>

#include "rdic/bspline.hpp"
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

// ---- BSplineImage ----

std::unique_ptr<rdic::BSplineImage> make_bspline(const Array& image, int degree) {
    if (image.ndim() != 2)
        throw std::invalid_argument("la imagen debe ser 2D; tiene " + std::to_string(image.ndim()) +
                                    " dimensiones");
    const double* p = image.data();
    const auto rows = static_cast<std::size_t>(image.shape(0));
    const auto cols = static_cast<std::size_t>(image.shape(1));
    py::gil_scoped_release release;
    return std::make_unique<rdic::BSplineImage>(p, rows, cols, degree);
}

std::vector<py::ssize_t> checked_shape(const Array& x, const Array& y) {
    std::vector<py::ssize_t> sx(x.shape(), x.shape() + x.ndim());
    std::vector<py::ssize_t> sy(y.shape(), y.shape() + y.ndim());
    if (sx != sy)
        throw std::invalid_argument("x e y deben tener la misma forma (usar np.broadcast_arrays para difundir)");
    return sx;
}

py::array_t<double> bspline_value(const rdic::BSplineImage& b, const Array& x, const Array& y) {
    const auto shape = checked_shape(x, y);
    py::array_t<double> f(shape);
    const double* px = x.data();
    const double* py_ = y.data();
    double* pf = f.mutable_data();
    const auto n = static_cast<std::size_t>(x.size());
    {
        py::gil_scoped_release release;
        b.evaluate(px, py_, n, pf, nullptr, nullptr);
    }
    return f;
}

std::tuple<py::array_t<double>, py::array_t<double>, py::array_t<double>> bspline_value_grad(
    const rdic::BSplineImage& b, const Array& x, const Array& y) {
    const auto shape = checked_shape(x, y);
    py::array_t<double> f(shape), fx(shape), fy(shape);
    const double* px = x.data();
    const double* py_ = y.data();
    double* pf = f.mutable_data();
    double* pfx = fx.mutable_data();
    double* pfy = fy.mutable_data();
    const auto n = static_cast<std::size_t>(x.size());
    {
        py::gil_scoped_release release;
        b.evaluate(px, py_, n, pf, pfx, pfy);
    }
    return {f, fx, fy};
}

py::array_t<double> bspline_coefficients(py::object self) {
    const auto& b = self.cast<const rdic::BSplineImage&>();
    const auto rows = static_cast<py::ssize_t>(b.rows());
    const auto cols = static_cast<py::ssize_t>(b.cols());
    const auto item = static_cast<py::ssize_t>(sizeof(double));
    // Vista sobre los coeficientes que mantiene vivo el objeto; de solo lectura.
    py::array_t<double> a({rows, cols}, {cols * item, item}, b.coefficients(), self);
    a.attr("flags").attr("writeable") = false;
    return a;
}

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "Núcleo numérico C++ de richelieu_dic";
    m.def("version", &rdic::version, "Versión del núcleo C++");
    m.def("znssd", &znssd_py, py::arg("f"), py::arg("g"),
          "Criterio ZNSSD entre dos subsets (0 = coincidencia perfecta).");
    m.def("zncc", &zncc_py, py::arg("f"), py::arg("g"),
          "Correlación cruzada normalizada de media cero, en [-1, 1].");

    py::class_<rdic::BSplineImage>(m, "BSplineImage",
                                   "Imagen interpolada con B-spline cúbica o quíntica (T-05, D-039).")
        .def(py::init(&make_bspline), py::arg("image"), py::arg("degree") = 3,
             "Prefiltra una imagen 2D (convertida a float64 sin reescalar).")
        .def_property_readonly("rows", &rdic::BSplineImage::rows)
        .def_property_readonly("cols", &rdic::BSplineImage::cols)
        .def_property_readonly("degree", &rdic::BSplineImage::degree)
        .def_property_readonly("coefficients", &bspline_coefficients,
                               "Coeficientes (rows, cols), vista de solo lectura.")
        .def("value", &bspline_value, py::arg("x"), py::arg("y"),
             "Valor en (x, y) (x = columna, y = fila); NaN fuera de [0, cols-1] x [0, rows-1].")
        .def("value_grad", &bspline_value_grad, py::arg("x"), py::arg("y"),
             "Valor y gradiente (f, df/dx, df/dy) en (x, y); NaN fuera del dominio.");
}
