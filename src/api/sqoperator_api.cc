#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>

#include "algebra/sqoperator.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the SQOperator class
void export_SQOperator(nb::module_ &m) {
  using enum SQOperatorType;
  nb::enum_<FieldType>(m, "stat")
      .value("fermion", FieldType::Fermion)
      .value("boson", FieldType::Boson);

  nb::enum_<SQOperatorType>(m, "type")
      .value("cre", Creation)
      .value("ann", Annihilation);

  nb::class_<SQOperator>(m, "SQOperator")
      .def(nb::init<SQOperatorType, Index>())
      .def("type", &SQOperator::type)
      .def("index", &SQOperator::index)
      .def("field_type", &SQOperator::field_type)
      .def("__repr__", &SQOperator::str)
      .def("__str__", &SQOperator::str)
      .def(nb::self < nb::self)
      .def(nb::self == nb::self)
      .def("__hash__", &hash_utils::hash_first<SQOperator>)
      .def("latex", &SQOperator::latex)
      .def("compile", &SQOperator::compile)
      .def("normal_ordered_less", &SQOperator::normal_ordered_less)
      .def("space", &SQOperator::space)
      .def("op_symbol", &SQOperator::op_symbol)
      .def("is_creation", &SQOperator::is_creation)
      .def("is_quasiparticle_creation", &SQOperator::is_quasiparticle_creation)
      .def("adjoint", &SQOperator::adjoint);

  m.def("sqoperator", &make_sqoperator, "index"_a, "type"_a);
  m.def(
      "cre",
      [](const std::string &str) { return make_sqoperator(str, Creation); },
      "index"_a);
  m.def(
      "ann",
      [](const std::string &str) { return make_sqoperator(str, Annihilation); },
      "index"_a);
}
