#pragma once

#include <cstddef>

#include "helpers/rational.h"

/// Maximum number of orbital spaces supported by graph-matrix storage.
inline constexpr std::size_t max_orbital_spaces = 8;

/// The type of the coefficients
using scalar_t = rational;
