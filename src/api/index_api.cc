#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "algebra/index.h"
#include "wickd-def.h"

namespace nb = nanobind;
using namespace nanobind::literals;

/// Export the Index class
void export_Index(nb::module_ &m) {
  nb::class_<Index>(m, "Index")
      .def(nb::init<int, int>())
      .def("space", &Index::space)
      .def("pos", &Index::pos)
      .def("__repr__", &Index::str)
      .def("__str__", &Index::str)
      .def(nb::self < nb::self)
      .def(nb::self == nb::self)
      .def("__hash__", &hash_utils::hash_first<Index>)
      .def("latex", &Index::latex);

  m.def("index", &make_index_from_str, "index"_a);
  m.def("indices", &make_indices_from_str, "indices"_a);
  m.def("canonicalize_indices", [](std::vector<Index> indices, bool reverse) {
    const scalar_t sign = canonicalize_indices(indices, reverse);
    return std::pair(sign, indices);
  });
}
