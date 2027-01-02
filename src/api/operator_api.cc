#include <algorithm>

#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "diagrams/contraction.h"
#include "diagrams/operator.h"
#include "diagrams/operator_expression.h"
#include "diagrams/operator_product.h"
#include "diagrams/wick_theorem.h"

namespace nb = nanobind;
using namespace nanobind::literals;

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
      .def(
          "__eq__", [](const Operator &l, const Operator &r) { return l == r; },
          nb::is_operator())
      .def(
          "__ne__", [](const Operator &l, const Operator &r) { return l != r; },
          nb::is_operator())
      .def("__hash__",
           [](const Operator &op) { return hash_utils::hash_first(op); })
      .def("__lt__",
           [](const Operator &l, const Operator &r) { return l < r; });
  m.def("diag_operator", &make_diag_operator, "Create a Operator object");
}

void export_OperatorExpression(nb::module_ &m) {
  nb::class_<OperatorExpression>(m, "OperatorExpression")
      .def(nb::init<>())
      .def(nb::init<const OperatorExpression &>())
      .def(nb::init<const std::vector<OperatorProduct> &, scalar_t>(),
           nb::arg("vec_vec_dop"), nb::arg("factor") = rational(1))
      .def("size", &OperatorExpression::size)
      .def("add", &OperatorExpression::add)
      .def("adjoint", &OperatorExpression::adjoint)
      .def("add2", &OperatorExpression::add2)
      .def(
          "terms",
          [](const OperatorExpression &self) {
            std::vector<std::pair<OperatorProduct, scalar_t>> terms(
                self.begin(), self.end());
            std::sort(
                terms.begin(), terms.end(),
                [](const auto &a, const auto &b) { return a.first < b.first; });
            return terms;
          },
          "Return a list with the products of operators and their coefficients")
      .def("__len__", &OperatorExpression::size)
      .def("__add__",
           [](OperatorExpression rhs, const OperatorExpression &lhs) {
             rhs += lhs;
             return rhs;
           })
      .def("__sub__",
           [](OperatorExpression rhs, const OperatorExpression &lhs) {
             rhs -= lhs;
             return rhs;
           })
      .def(
          "__eq__",
          [](const OperatorExpression &rhs, const OperatorExpression &lhs) {
            return rhs.is_equal(lhs);
          },
          nb::is_operator())
      .def("__repr__", &OperatorExpression::str)
      .def("__str__", &OperatorExpression::str)
      .def("__matmul__",
           [](const OperatorExpression &lhs, const OperatorExpression &rhs) {
             return lhs * rhs;
           })
      .def("canonicalize", &OperatorExpression::canonicalize);
  // m.def("op", &make_diag_operator_expression, "label"_a, "components"_a,
  //       "unique"_a = false,
  //       nb::call_guard<nb::scoped_ostream_redirect,
  //                      nb::scoped_estream_redirect>(),
  //       "Create a OperatorExpression object");

  m.def("op", &make_diag_operator_expression, nb::arg("label"),
        nb::arg("components"), nb::arg("unique") = false,
        // nb::call_guard<nb::ostream_redirect>(),
        "Create an OperatorExpression object");

  m.def(
      "commutator",
      [](nb::args args) {
        int k = 0;
        OperatorExpression result;
        for (const auto &arg : args) {
          OperatorExpression &object = nb::cast<OperatorExpression &>(arg);
          if (k == 0) {
            result = object;
          } else {
            result = commutator(result, object);
          }
          k += 1;
        }
        return result;
      },
      "Create the commutator of a list of OperatorExpression objects");

  m.def("bch_series", &bch_series,
        "Creates the Baker-Campbell-Hausdorff "
        "expansion of exp(-B) A exp(B) truncated at "
        "a given order n");
}

void export_OperatorProduct(nb::module_ &m) {
  nb::class_<OperatorProduct>(m, "OperatorProduct")
      .def(nb::init<>())
      .def("__len__", &OperatorProduct::size)
      .def("num_ops", &OperatorProduct::num_ops)
      .def("canonicalize", &OperatorProduct::canonicalize);
}