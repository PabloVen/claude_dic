// Bindings pybind11 del núcleo. Solo validan y adaptan arrays; la numérica vive en rdic_core.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cstdint>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "rdic/bspline.hpp"
#include "rdic/core.hpp"
#include "rdic/icgn.hpp"
#include "rdic/propagation.hpp"
#include "rdic/shape.hpp"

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

// ---- Funciones de forma (T-09) ----

int order_from(const Array& p) {
    if (p.ndim() != 1 || (p.size() != 6 && p.size() != 12))
        throw std::invalid_argument("p debe ser un vector de 6 o 12 parámetros");
    return p.size() == 6 ? 1 : 2;
}

std::tuple<py::array_t<double>, py::array_t<double>> shape_displacement(const Array& p, const Array& dx,
                                                                         const Array& dy) {
    const int order = order_from(p);
    const auto shape = checked_shape(dx, dy);
    py::array_t<double> ux(shape), uy(shape);
    const double* pp = p.data();
    const double* px = dx.data();
    const double* py_ = dy.data();
    double* pux = ux.mutable_data();
    double* puy = uy.mutable_data();
    for (py::ssize_t i = 0; i < dx.size(); ++i) rdic::displacement(pp, order, px[i], py_[i], pux[i], puy[i]);
    return {ux, uy};
}

py::array_t<double> shape_warp_matrix(const Array& p) {
    const int order = order_from(p);
    const py::ssize_t k = order == 1 ? 3 : 6;
    py::array_t<double> M({k, k});
    rdic::warp_matrix(p.data(), order, M.mutable_data());
    return M;
}

py::array_t<double> shape_compose_inverse_update(const Array& p, const Array& dp) {
    const int order = order_from(p);
    if (order_from(dp) != order) throw std::invalid_argument("p y dp deben tener el mismo orden");
    py::array_t<double> out(p.size());
    if (!rdic::compose_inverse_update(p.data(), dp.data(), order, out.mutable_data()))
        throw std::invalid_argument("W(dp) no es invertible");
    return out;
}

// ---- IC-GN (T-09) ----

py::tuple icgn_batch_py(const rdic::BSplineImage& ref, const rdic::BSplineImage& cur, const Array& x,
                        const Array& y, const Array& p0, int subset, int order, double tol, int max_iter,
                        bool nan_on_failure) {
    rdic::IcgnOptions opts;
    opts.subset = subset;
    opts.order = order;
    opts.tol = tol;
    opts.max_iter = max_iter;
    opts.nan_on_failure = nan_on_failure;
    rdic::icgn_check(ref, cur, opts);
    const py::ssize_t np_ = rdic::n_params(order);
    if (x.ndim() != 1 || y.ndim() != 1 || x.size() != y.size())
        throw std::invalid_argument("x e y deben ser vectores 1D de la misma longitud");
    const py::ssize_t n = x.size();
    if (p0.ndim() != 2 || p0.shape(0) != n || p0.shape(1) != np_)
        throw std::invalid_argument("p0 debe tener forma (N, " + std::to_string(np_) + ")");
    py::array_t<double> p({n, np_}), sigma({n, np_}), znssd(n);
    py::array_t<std::int16_t> iterations(n);
    py::array_t<std::uint8_t> status(n);
    const double* px = x.data();
    const double* py_ = y.data();
    const double* pp0 = p0.data();
    double* pp = p.mutable_data();
    double* ps = sigma.mutable_data();
    double* pz = znssd.mutable_data();
    std::int16_t* pi = iterations.mutable_data();
    std::uint8_t* pst = status.mutable_data();
    {
        py::gil_scoped_release release;
        rdic::icgn_batch(ref, cur, px, py_, pp0, static_cast<std::size_t>(n), opts, pp, pz, pi, pst, ps);
    }
    return py::make_tuple(p, znssd, iterations, status, sigma);
}

// ---- Propagación (T-12) ----

py::array_t<double> transfer_params_py(const Array& p, double dx, double dy) {
    const int order = order_from(p);
    py::array_t<double> out(p.size());
    rdic::transfer_params(p.data(), dx, dy, order, out.mutable_data());
    return out;
}

using U8Array = py::array_t<std::uint8_t, py::array::c_style | py::array::forcecast>;
using I64Array = py::array_t<std::int64_t, py::array::c_style | py::array::forcecast>;

py::tuple propagate_py(const rdic::BSplineImage& ref, const rdic::BSplineImage& cur, long x0, long y0,
                       long step, py::ssize_t nx, py::ssize_t ny, const U8Array& eligible, const I64Array& seeds,
                       const Array& seed_p0, int subset, int order, double tol, int max_iter,
                       double zncc_min) {
    rdic::PropagationOptions opts;
    opts.icgn.subset = subset;
    opts.icgn.order = order;
    opts.icgn.tol = tol;
    opts.icgn.max_iter = max_iter;
    opts.zncc_min = zncc_min;
    if (nx < 1 || ny < 1) throw std::invalid_argument("rejilla vacía");
    rdic::GridSpec grid;
    grid.x0 = x0;
    grid.y0 = y0;
    grid.step = step;
    grid.nx = static_cast<std::size_t>(nx);
    grid.ny = static_cast<std::size_t>(ny);
    const py::ssize_t n = nx * ny;
    if (eligible.ndim() != 1 || eligible.size() != n)
        throw std::invalid_argument("eligible debe ser un vector de nx*ny elementos");
    if (seeds.ndim() != 1) throw std::invalid_argument("seeds debe ser un vector 1D");
    rdic::icgn_check(ref, cur, opts.icgn);
    const py::ssize_t np_ = rdic::n_params(order);
    const py::ssize_t ns = seeds.size();
    if (seed_p0.ndim() != 2 || seed_p0.shape(0) != ns || seed_p0.shape(1) != np_)
        throw std::invalid_argument("seed_p0 debe tener forma (S, " + std::to_string(np_) + ")");
    py::array_t<double> p({n, np_}), sigma({n, np_}), znssd(n);
    py::array_t<std::int16_t> iterations(n);
    py::array_t<std::uint8_t> status(n);
    const std::uint8_t* pe = eligible.data();
    const std::int64_t* psd = seeds.data();
    const double* pp0 = seed_p0.data();
    double* pp = p.mutable_data();
    double* ps = sigma.mutable_data();
    double* pz = znssd.mutable_data();
    std::int16_t* pi = iterations.mutable_data();
    std::uint8_t* pst = status.mutable_data();
    {
        py::gil_scoped_release release;
        rdic::propagate(ref, cur, grid, pe, psd, pp0, static_cast<std::size_t>(ns), opts, pp, pz, pi, pst, ps);
    }
    return py::make_tuple(p, znssd, iterations, status, sigma);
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

    m.def("shape_displacement", &shape_displacement, py::arg("p"), py::arg("dx"), py::arg("dy"),
          "Desplazamiento (ux, uy) en (dx, dy); orden según len(p) (T-09).");
    m.def("shape_warp_matrix", &shape_warp_matrix, py::arg("p"), "Matriz del warp, 3 x 3 o 6 x 6 (T-09).");
    m.def("shape_compose_inverse_update", &shape_compose_inverse_update, py::arg("p"), py::arg("dp"),
          "p o dp^-1 = M(p) M(dp)^-1; ValueError si W(dp) no es invertible (T-09).");
    m.def("icgn_batch", &icgn_batch_py, py::arg("ref"), py::arg("cur"), py::arg("x"), py::arg("y"),
          py::arg("p0"), py::arg("subset") = 25, py::arg("order") = 1, py::arg("tol") = 1e-4,
          py::arg("max_iter") = 35, py::arg("nan_on_failure") = true,
          "IC-GN con ZNSSD en N POI (T-09, D-043). ref y cur: BSplineImage del mismo grado. Devuelve "
          "(p, znssd, iterations, status, sigma_formal).");
    m.def("transfer_params", &transfer_params_py, py::arg("p"), py::arg("dx"), py::arg("dy"),
          "Valor inicial en un vecino a (dx, dy): d(dx, dy; p) y sus derivadas (T-12).");
    m.def("propagate", &propagate_py, py::arg("ref"), py::arg("cur"), py::arg("x0"), py::arg("y0"),
          py::arg("step"), py::arg("nx"), py::arg("ny"), py::arg("eligible"), py::arg("seeds"),
          py::arg("seed_p0"), py::arg("subset") = 25, py::arg("order") = 1, py::arg("tol") = 1e-4,
          py::arg("max_iter") = 35, py::arg("zncc_min") = 0.8,
          "Propagación guiada por fiabilidad sobre una rejilla (T-12, D-047). Devuelve "
          "(p, znssd, iterations, status, sigma_formal) en el orden de la rejilla.");
}
