#pragma once

#include <algorithm>
#include <compare>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "helpers/combinatorics.h"
#include "helpers/hash_utils.hpp"
#include "helpers/orbital_space.h"
#include "wickd-def.h"

/**
 * @brief A class to represent orbital indices.
 *
 * This class represents an orbital index that appears in a second quantized
 * expression.  It holds the space type (via an index to the corresponding
 * space defined in the OrbitalSpaceInfo object) and the numerical label of
 * index.
 *
 * For example, if OrbitalSpaceInfo defines an occupied space ("o"),
 * the index o_1 corresponds to:
 *
 *     "o_1" -> Index(0,1)
 *
 */
class Index {
public:
  // ==> Constructors <==
  Index() = default;

  Index(int space, int p) : space_(space), pos_(p) {}

  // ==> Class public interface <==

  /// @return the orbital space type
  int space() const { return space_; }

  /// @return the position within a space
  int pos() const { return pos_; }

  /// Comparison operator used for sorting
  auto operator<=>(const Index &) const = default;

  /// @return a string representation
  /// (e.g., for index 1 of space 'o' returns 'o1')
  std::string str() const;

  /// @return a LaTeX representation
  /// This function either returns a pretty index (e.g., 'i')
  /// or a generic index (e.g., 'o1')
  std::string latex() const;

private:
  // ==> Class private data <==

  /// Store the orbital space type and position in the space
  int space_ = -1;
  int pos_ = -1;
};

// Hash specialization for Index (pair<int,int>)
template <> struct ankerl::unordered_dense::hash<Index> {
  using is_avalanching = void; // skip internal mixing step
  // pack [space, pos] into a 64-bit integer and hash it
  uint64_t operator()(Index const &idx) const noexcept {
    // Encode space and pos as a 64-bit integer and hash it via wyhash.
    std::uint64_t v =
        (static_cast<std::uint64_t>(idx.space()) << 32) |
        static_cast<std::uint64_t>(static_cast<uint32_t>(idx.pos()));
    return hash_utils::hash_first(v);
  }
};

// A Index -> Index map used for reindexing (flat open-addressed hash map)
using index_map_t = ankerl::unordered_dense::map<Index, Index>;

// Helper functions

/// Helper function to make an Index object from a space label and position
/// Accepts inputs of the form "o0", "o_0"
Index make_index_from_str(const std::string &index);
std::vector<Index> make_indices_from_str(const std::string &index);

/// Print to an output stream
std::ostream &operator<<(std::ostream &os, const Index &idx);

// Special functions

/// Reindex an index, if it is in the map
void reindex(Index &index, const index_map_t &index_map);

/// Sort a vector of indices or operators and return the sign of the permutation
/// @param get_space a function that returns the orbital space of an element
template <class T, class GetSpace>
int sort_and_get_sign(std::vector<T> &elements, GetSpace get_space,
                      bool reversed = false) {
  if (elements.size() < 2) {
    return 1;
  }

  std::vector<std::pair<T, int>> element_pos;
  element_pos.reserve(elements.size());
  for (int n = 0; const auto &element : elements) {
    element_pos.emplace_back(element, n++);
  }
  // when reversed == false, we sort in increasing order
  // when reversed == true, we sort in decreasing order
  if (reversed) {
    std::ranges::sort(element_pos, std::ranges::greater{});
  } else {
    std::ranges::sort(element_pos);
  }
  // only the permutations of fermionic operators contribute to the sign
  std::vector<int> perm;
  elements.clear();
  for (const auto &[element, pos] : element_pos) {
    elements.push_back(element);
    if (orbital_subspaces->is_fermionic(std::invoke(get_space, element))) {
      perm.push_back(pos);
    }
  }
  return permutation_sign(perm);
}

/// Canonicalize a set of indices and return the sign of the permutation. Only
/// the permutations of fermionic indices contribute to the sign
inline int canonicalize_indices(std::vector<Index> &indices,
                                bool reversed = false) {
  return sort_and_get_sign(indices, &Index::space, reversed);
}

/// Helper function that counts the number of spaces in a vector of indices
std::vector<int> num_indices_per_space(const std::vector<Index> &indices);

/// Return the symmetry factor of a product of indices
/// This is the product n1! x n2! x n3! x ... where ni is the number of
/// indices that belong to orbital space i
scalar_t symmetry_factor(const std::vector<Index> &indices);
