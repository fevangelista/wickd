#pragma once

#include <compare>
#include <string>
#include <utility>
#include <vector>

#include "helpers/hash_utils.hpp"
#include "index.h"
#include "wickd-def.h"

/// The symmetry of a tensor with respect to permutations of its upper or lower
/// indices. An antisymmetric tensor is antisymmetric with respect to fermionic
/// indices and symmetric with respect to bosonic indices
enum class SymmetryType { Symmetric, Antisymmetric, Nonsymmetric };

/// This class represents a tensor labeled with orbital indices.
/// It holds information about the label and the indices of the tensor.
class Tensor {

public:
  // ==> Constructors <==
  Tensor(const std::string &label, const std::vector<Index> &lower,
         const std::vector<Index> &upper, SymmetryType symmetry,
         bool is_complex_conjugate = false)
      : label_(label), lower_(lower), upper_(upper), symmetry_(symmetry),
        is_complex_conjugate_(is_complex_conjugate) {}

  // ==> Class public interface <==

  /// Return a reference to the label
  const std::string &label() const { return label_; }

  /// Return a reference to the lower indices
  const std::vector<Index> &lower() const { return lower_; }

  /// Return a reference to the upper indices
  const std::vector<Index> &upper() const { return upper_; }

  /// Is this tensor complex conjugated?
  bool is_complex_conjugate() const { return is_complex_conjugate_; }

  /// Return a reference to the symmetry
  SymmetryType symmetry() const { return symmetry_; }

  /// Return a sorted vector containing all the indices without repetitions
  std::vector<Index> indices() const;

  /// Reindex this tensor
  void reindex(const index_map_t &idx_map);

  /// Canonicalize this tensor and return the sign of the permutation of the
  /// indices
  int canonicalize();

  /// Return the adjoint of this tensor
  Tensor adjoint() const;

  /// Return the rank of the tensor
  int rank() const { return static_cast<int>(lower_.size() + upper_.size()); }

  /// return the signature (number of upper/lower indices in each space)
  std::vector<std::pair<int, int>> signature() const;

  /// Return the symmetry factor of this tensor
  int symmetry_factor() const;

  /// Comparison operators used for sorting. The members are compared in the
  /// order in which they are declared
  auto operator<=>(const Tensor &) const = default;

  /// Return a string representation
  std::string str() const;

  /// Return a LaTeX representation
  std::string latex() const;

private:
  // ==> Class private data <==

  std::string label_;        // label of the tensor
  std::vector<Index> lower_; // lower indices
  std::vector<Index> upper_; // upper indices
  SymmetryType symmetry_; // symmetry of the tensor (symmetric, antisymmetric,
                          // or nonsymmetric)
  bool is_complex_conjugate_; // is this tensor complex conjugated?
};

/// A function to construct a tensor
Tensor make_tensor(const std::string &label,
                   const std::vector<std::string> &lower,
                   const std::vector<std::string> &upper,
                   SymmetryType symmetry);

/// Helper function to make a Tensor object from a string
/// Accepts inputs of the form "t_{o0}^{v_0}"
Tensor make_tensor_from_str(const std::string &index, SymmetryType symmetry);

/// Print to an output stream
std::ostream &operator<<(std::ostream &os, const Tensor &tensor);

/// Hash function for Tensor
template <> struct ankerl::unordered_dense::hash<Tensor> {
  uint64_t operator()(Tensor const &t) const noexcept {
    auto h = hash_utils::hash_first(t.label());
    hash_utils::hash_range(h, t.lower());
    hash_utils::hash_range(h, t.upper());
    hash_utils::hash_combine(h, std::to_underlying(t.symmetry()));
    hash_utils::hash_combine(h, t.is_complex_conjugate());
    return h;
  }
};
