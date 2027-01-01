#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>

#include "helpers/combinatorics.h"

namespace nb = nanobind;

/// Export the combinatorics functions
void export_combinatorics(nb::module_ &m) {
  m.def("integer_partitions", &integer_partitions);
}
