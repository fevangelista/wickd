#pragma once

#include <compare>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "helpers/product.hpp"
#include "index.h"
#include "sqoperator.h"
#include "tensor.h"
#include "wickd-def.h"

/// A class to represent a term in a SQ expression. A term includes:
/// 1) a product of tensors
/// 2) a product of operators normal ordered with respect to the vacuum
class SymbolicTerm {
public:
  // ==> Constructor <==

  SymbolicTerm() = default;

  SymbolicTerm(bool normal_ordered, const std::vector<SQOperator> &op,
               const std::vector<Tensor> &tensors)
      : normal_ordered_(normal_ordered), operators_(op), tensors_(tensors) {}

  // ==> Class public interface <==

  /// Set the operators
  void set_normal_ordered(bool val) { normal_ordered_ = val; }
  void set(const std::vector<SQOperator> &ops) { operators_ = ops; }

  /// Add one or more SQOperators to the right
  void add(const SQOperator &op) { operators_.push_back(op); }
  void add(const std::vector<SQOperator> &ops) { operators_ *= ops; }

  /// Add a tensor
  void add(const Tensor &tensor) { tensors_.push_back(tensor); }

  /// Return the number of SQ operators
  int nops() const { return static_cast<int>(operators_.size()); }

  /// @return is the SQ operator product normal ordered?
  bool normal_ordered() const { return normal_ordered_; }

  /// Return the SQ operators
  const std::vector<SQOperator> &ops() const { return operators_.vec(); }

  /// Return the tensors
  const std::vector<Tensor> &tensors() const { return tensors_; }

  /// Apply a re-indexing map to this symbolic term
  void reindex(const index_map_t &idx_map);

  /// Canonicalize this term and return the sign of the permutation of the
  /// indices and of the operators
  int canonicalize();

  /// Return the adjoint of this symbolic term
  SymbolicTerm adjoint() const;

  /// @return is the SQ operator product normal ordered?
  bool is_vacuum_normal_ordered() const;

  /// @return is the SQ operator product sorted in such a way that creation
  /// operators are to the left of annihilation operators?
  bool is_creation_then_annihilation() const;

  /// @brief Check if the product of operators is normal ordered with respect
  /// to the vacuum. The result of this function is independent of the value
  /// of the normal_ordered_ flag.
  bool is_labeled_normal_ordered() const { return normal_ordered_; }

  /// Sort tensors into a canonical order (does not reindex)
  void sort_tensors();

  /// Comparison operators used for sorting. The tensors are compared first
  auto operator<=>(const SymbolicTerm &other) const {
    return std::tie(tensors_, operators_, normal_ordered_) <=>
           std::tie(other.tensors_, other.operators_, other.normal_ordered_);
  }
  bool operator==(const SymbolicTerm &) const = default;

  /// @brief Multiplication assignment operator
  /// @param rhs the term to multiply by
  SymbolicTerm &operator*=(const SymbolicTerm &rhs);

  /// Return a string representation
  std::string str() const;

  /// Return a LaTeX representation
  std::string latex() const;

  /// Return a normal ordered version of this term
  std::vector<std::pair<SymbolicTerm, scalar_t>>
  vacuum_normal_order(bool only_same_index_contractions = false) const;

private:
  // ==> Class private data <==
  bool normal_ordered_ = false;
  Product<SQOperator> operators_;
  std::vector<Tensor> tensors_;

  // ==> Class private functions <==

  /// For each of the other tensors, the label and the number of indices per
  /// space that are shared with a tensor
  using connectivity_t = std::vector<std::pair<std::string, std::vector<int>>>;

  /// Used in the canonicalization routine to find how the lower or the upper
  /// indices of a tensor connect to all the other tensors
  connectivity_t tensor_connectivity(const Tensor &t, bool upper) const;

  /// Sort the tensors in an order that depends as little as possible on the
  /// names of the indices
  void sort_tensors_by_connectivity();

  /// Assign new names to the indices in the order in which they appear
  void relabel_indices();

  /// Return true if the operators can be reordered without generating
  /// contractions
  bool can_reorder_operators() const;
};

// Helper functions

/// @brief Return the product of two symbolic terms
/// @param lhs the left-hand side term
/// @param rhs the right-hand side term
SymbolicTerm operator*(SymbolicTerm lhs, const SymbolicTerm &rhs);

/// Print to an output stream
std::ostream &operator<<(std::ostream &os, const SymbolicTerm &term);

/// Hash specialization for SymbolicTerm
template <> struct ankerl::unordered_dense::hash<SymbolicTerm> {
  uint64_t operator()(SymbolicTerm const &t) const noexcept {
    auto h = hash_utils::hash_first(t.normal_ordered());
    hash_utils::hash_range(h, t.ops());
    hash_utils::hash_range(h, t.tensors());
    return h;
  }
};
