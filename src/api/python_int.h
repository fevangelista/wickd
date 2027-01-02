#pragma once

#include <nanobind/nanobind.h>

#include "helpers/rational.h"

/// Convert the numerator or denominator of a rational to a Python integer. With
/// Boost, they can have more than 64 bits
inline nanobind::int_ to_python_int(const rational_t &n) {
#if USE_BOOST_1024_INT
  return nanobind::int_(nanobind::str(n.str().c_str()));
#else
  return nanobind::int_(n);
#endif
}
