#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>

#include "algebra/sqoperator.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the Indexclass
void export_SQOperator(nb::module_ &m) {
  nb::enum_<FieldType>(m, "stat")
      .value("fermion", FieldType::Fermion)
      .value("boson", FieldType::Boson);

  nb::enum_<SQOperatorType>(m, "type")
      .value("cre", SQOperatorType::Creation)
      .value("ann", SQOperatorType::Annihilation);

  nb::class_<SQOperator>(m, "SQOperator")
      .def(nb::init<SQOperatorType, Index>())
      .def("type", &SQOperator::type)
      .def("index", &SQOperator::index)
      .def("field_type", &SQOperator::field_type)
      .def("__repr__", &SQOperator::str)
      .def("__str__", &SQOperator::str)
      .def("__lt__",
           [](const SQOperator &l, const SQOperator &r) { return l < r; })
      .def(
          "__eq__",
          [](const SQOperator &l, const SQOperator &r) { return l == r; },
          nb::is_operator())
      .def("__hash__",
           [](const SQOperator &op) { return hash_utils::hash_first(op); })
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
      [](const std::string &str) {
        return make_sqoperator(str, SQOperatorType::Creation);
      },
      "index"_a);
  m.def(
      "ann",
      [](const std::string &str) {
        return make_sqoperator(str, SQOperatorType::Annihilation);
      },
      "index"_a);
}