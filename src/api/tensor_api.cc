#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "algebra/tensor.h"
#include "python_int.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the Indexclass
void export_Tensor(nb::module_ &m) {
  nb::enum_<SymmetryType>(m, "sym")
      .value("symm", SymmetryType::Symmetric)
      .value("anti", SymmetryType::Antisymmetric)
      .value("none", SymmetryType::Nonsymmetric);

  nb::class_<Tensor>(m, "Tensor")
      .def(nb::init<const std::string &, const std::vector<Index> &,
                    const std::vector<Index> &, SymmetryType>())
      .def("__repr__", &Tensor::str)
      .def("__str__", &Tensor::str)
      .def("__eq__", &Tensor::operator==, nb::is_operator())
      .def("__hash__",
           [](const Tensor &t) { return hash_utils::hash_first(t); })
      .def("label", &Tensor::label)
      .def("lower", &Tensor::lower)
      .def("upper", &Tensor::upper)
      .def("symmetry", &Tensor::symmetry)
      .def("is_complex_conjugate", &Tensor::is_complex_conjugate)
      .def("latex", &Tensor::latex)
      .def("compile", &Tensor::compile)
      .def("__lt__", [](const Tensor &l, const Tensor &r) { return l < r; })
      .def("rank", &Tensor::rank)
      .def("indices", &Tensor::indices)
      .def("signature", &Tensor::signature)
      .def("symmetry_factor",
           [](const Tensor &t) {
             return to_python_int(t.symmetry_factor().numerator());
           })
      .def("adjoint", &Tensor::adjoint);

  m.def("tensor", &make_tensor, "label"_a, "lower"_a, "upper"_a, "symmetry"_a);
  m.def("tensor", &make_tensor_from_str, "s"_a, "symmetry"_a);
}