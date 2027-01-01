#pragma once

#include <cstddef>

/// Maximum number of orbital spaces supported by graph-matrix storage.
inline constexpr std::size_t max_orbital_spaces = 8;

/// Rational numbers
#include "helpers/rational.h"
using scalar_t = rational;
