#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "diagrams/operator.h"
#include "diagrams/operator_expression.h"
#include "diagrams/operator_product.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the Operator class
void export_Operator(nb::module_ &m) {
  nb::class_<Operator>(m, "Operator")
      .def(nb::init<const std::string &, const std::vector<int> &,
                    const std::vector<int> &>())
      .def("__repr__", &Operator::str)
      .def("__str__", &Operator::str)
      .def("label", &Operator::label)
      .def("cre", &Operator::cre)
      .def("ann", &Operator::ann)
      .def("num_ops", &Operator::num_ops)
      .def("factor", &Operator::factor)
      .def("adjoint", &Operator::adjoint)
      .def(nb::self == nb::self)
      .def("__hash__", &hash_utils::hash_first<Operator>)
      .def(nb::self < nb::self);

  m.def("diag_operator", &make_diag_operator, "Create a Operator object");
}

/// Export the OperatorProduct class
void export_OperatorProduct(nb::module_ &m) {
  nb::class_<OperatorProduct>(m, "OperatorProduct")
      .def(nb::init<>())
      .def("__len__", &OperatorProduct::size)
      .def("num_ops", &OperatorProduct::num_ops)
      .def("canonicalize", [](OperatorProduct &product) {
        return scalar_t(product.canonicalize());
      });
}

/// Export the OperatorExpression class
void export_OperatorExpression(nb::module_ &m) {
  nb::class_<OperatorExpression>(m, "OperatorExpression")
      .def(nb::init<>())
      .def(nb::init<const OperatorExpression &>())
      .def(nb::init<const std::vector<OperatorProduct> &, scalar_t>(),
           "vec_vec_dop"_a, "factor"_a = scalar_t(1))
      .def("size", &OperatorExpression::size)
      .def("add", &OperatorExpression::add)
      .def("adjoint", &OperatorExpression::adjoint)
      .def("add2", &OperatorExpression::add2)
      .def("terms", &OperatorExpression::sorted_terms,
           "Return a list with the products of operators and their "
           "coefficients")
      .def("__len__", &OperatorExpression::size)
      .def(nb::self + nb::self)
      .def(nb::self - nb::self)
      .def(nb::self == nb::self)
      .def("__repr__", &OperatorExpression::str)
      .def("__str__", &OperatorExpression::str)
      .def("__matmul__",
           [](const OperatorExpression &lhs, const OperatorExpression &rhs) {
             return lhs * rhs;
           })
      .def("canonicalize", &OperatorExpression::canonicalize);

  m.def("op", &make_diag_operator_expression, "label"_a, "components"_a,
        "unique"_a = false, "Create an OperatorExpression object");

  m.def(
      "commutator",
      [](nb::args args) {
        OperatorExpression result;
        for (bool is_first = true; const auto &arg : args) {
          const auto &expr = nb::cast<const OperatorExpression &>(arg);
          result = is_first ? expr : commutator(result, expr);
          is_first = false;
        }
        return result;
      },
      "Create the commutator of a list of OperatorExpression objects");

  m.def("bch_series", &bch_series,
        "Creates the Baker-Campbell-Hausdorff "
        "expansion of exp(-B) A exp(B) truncated at "
        "a given order n");
}
