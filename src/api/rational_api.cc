#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/string.h>

#include "diagrams/operator_expression.h"
#include "helpers/rational.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the rational class
void export_rational(nb::module_ &m) {
  auto numerator = [](const rational &r) {
    return static_cast<long long int>(r.numerator());
  };
  auto denominator = [](const rational &r) {
    return static_cast<long long int>(r.denominator());
  };

  nb::class_<rational>(m, "rational")
      .def(nb::init<>())
      .def(nb::init<int>())
      .def(nb::init<int, int>())
      .def("latex", &rational::latex)
      .def("numerator", numerator)
      .def("denominator", denominator)
      .def("__float__", &rational::to_double)
      .def(nb::self == nb::self)
      .def(
          "__eq__",
          [](const rational &lhs, long long int rhs) {
            return lhs == rational(rhs);
          },
          nb::is_operator())
      .def("__hash__",
           [=](const rational &r) {
             const nb::int_ num(numerator(r));
             const nb::int_ den(denominator(r));
             // equal to a Python int, so the hash must be the same
             return r.denominator() == 1
                        ? PyObject_Hash(num.ptr())
                        : PyObject_Hash(nb::make_tuple(num, den).ptr());
           })
      .def(-nb::self)
      .def(nb::self + nb::self)
      .def(nb::self - nb::self)
      .def(nb::self * nb::self)
      .def(
          "__mul__",
          [](const rational &lhs, const OperatorExpression &rhs) {
            return rhs * lhs;
          },
          nb::is_operator())
      .def(nb::self / nb::self)
      .def("__repr__", &rational::repr)
      .def("str", &rational::str, "sign"_a = false);

  m.def("make_rational", &make_rational_from_str);
  m.def("use_boost_1024_int", &use_boost_1024_int,
        "Return true if 1024-bit integers are used");
}
