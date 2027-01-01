#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "algebra/expression.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the Indexclass
void export_Expression(nb::module_ &m) {
  nb::class_<Expression>(m, "Expression")
      .def(nb::init<>())
      .def("__repr__", &Expression::str)
      .def("__str__", &Expression::str)
      .def("repr", &Expression::repr)
      .def("__len__", &Expression::size)
      .def(nb::self == nb::self)
      .def(-nb::self)
      .def(nb::self + nb::self)
      .def(nb::self - nb::self)
      .def(nb::self * scalar_t())
      .def("__matmul__", [](const Expression &lhs,
                            const Expression &rhs) { return lhs * rhs; })
      .def(
          "__iadd__",
          [](Expression &lhs, const Term &term) -> Expression & {
            lhs.add(term.symterm(), term.coefficient());
            return lhs;
          },
          nb::is_operator()) // Bind in-place addition with Term
      .def(
          "__iadd__",
          [](Expression &lhs,
             const std::pair<SymbolicTerm, scalar_t> &term) -> Expression & {
            lhs += term;
            return lhs;
          },
          nb::is_operator()) // Bind in-place addition with Term
      .def(
          "__iadd__",
          [](Expression &lhs, const SymbolicTerm &term) -> Expression & {
            lhs.add(term);
            return lhs;
          },
          nb::is_operator()) // Bind in-place addition with Term
      .def("__iter__",
           [](const Expression &e) {
             return nb::iter(nb::cast(e.sorted_terms()));
           })
      .def("dot", &Expression::dot, "rhs"_a)
      .def("norm", &Expression::norm)
      .def("latex", &Expression::latex, "sep"_a = " \\\\ \n")
      .def("to_manybody_equation", &Expression::to_manybody_equation)
      .def("to_manybody_equations", &Expression::to_manybody_equation)
      .def("canonicalize", &Expression::canonicalize)
      .def("adjoint", &Expression::adjoint,
           "Return the adjoint of this expression")
      .def("vacuum_normal_ordered", &Expression::vacuum_normal_ordered,
           "only_same_index_contractions"_a = false,
           "Return a vacuum normal ordered version of this expression")
      .def("is_vacuum_normal_ordered", &Expression::is_vacuum_normal_ordered,
           "Return true if this expression is vacuum normal ordered")
      .def("add_from_string", &Expression::add_from_string,
           "Add a term to the expression from a string")
      .def(
          "add_from_strings",
          [](Expression &self,
             const std::vector<std::string_view> &strings) -> Expression & {
            for (const auto &s : strings) {
              self.add_from_string(s);
            }
            return self;
          },
          nb::rv_policy::reference);

  m.def("operator_expr", &make_operator_expr, "label"_a, "components"_a,
        "normal_ordered"_a, "symmetry"_a = SymmetryType::Antisymmetric,
        "coefficient"_a = scalar_t(1));

  m.def("expression", &make_expression, "s"_a,
        "symmetry"_a = SymmetryType::Antisymmetric);
}
