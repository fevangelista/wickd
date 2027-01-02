#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include "diagrams/operator.h"
#include "diagrams/operator_expression.h"
#include "helpers/rational.h"
#include "python_int.h"

namespace nb = nanobind;
using namespace nanobind::literals;

void export_rational(nb::module_ &m) {

  nb::class_<rational>(m, "rational")
      .def(nb::init<>())
      .def(nb::init<long long int>())
      .def(nb::init<long long int, long long int>())
      .def("latex", &rational::latex)
      .def("compile", &rational::compile)
      .def("numerator",
           [](const rational &r) { return to_python_int(r.numerator()); })
      .def("denominator",
           [](const rational &r) { return to_python_int(r.denominator()); })
      .def("__float__", &rational::to_double)
      .def(
          "__eq__",
          [](const rational &lhs, const rational &rhs) { return lhs == rhs; },
          nb::is_operator())
      .def(
          "__eq__",
          [](const rational &lhs, const nb::int_ &rhs) {
            return lhs.denominator() == 1 and
                   to_python_int(lhs.numerator()).equal(rhs);
          },
          nb::is_operator()) // Python defines != from ==
      .def("__hash__",
           [](const rational &r) {
             const nb::int_ num = to_python_int(r.numerator());
             const nb::int_ den = to_python_int(r.denominator());
             // equal to a Python int, so the hash must be the same
             return r.denominator() == 1
                        ? PyObject_Hash(num.ptr())
                        : PyObject_Hash(nb::make_tuple(num, den).ptr());
           })
      .def("__neg__", [](const rational &r) { return -r; })
      .def("__add__",
           [](const rational &lhs, const rational &rhs) { return lhs + rhs; })
      .def("__sub__",
           [](const rational &lhs, const rational &rhs) { return lhs - rhs; })
      .def("__mul__",
           [](const rational &lhs, const rational &rhs) { return lhs * rhs; })
      .def(
          "__mul__",
          [](const rational &lhs, OperatorExpression rhs) {
            rhs *= lhs;
            return rhs;
          },
          nb::is_operator())
      .def("__truediv__",
           [](const rational &lhs, const rational &rhs) { return lhs / rhs; })
      .def("__repr__", &rational::repr)
      .def("str", &rational::str, "sign"_a = false);

  m.def("make_rational", &make_rational_from_str);
  m.def("use_boost_1024_int", &use_boost_1024_int,
        "Return true if 1024-bit integers are used");
}