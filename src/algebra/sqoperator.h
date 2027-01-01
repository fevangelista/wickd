#pragma once

#include <compare>
#include <string>
#include <utility>

#include "helpers/hash_utils.hpp"
#include "helpers/orbital_space.h"
#include "helpers/product.hpp"
#include "index.h"
#include "wickd-def.h"

enum class SQOperatorType {
  Creation,
  Annihilation,
};

class SQOperator {
public:
  SQOperator(SQOperatorType type, Index index) : type_(type), index_(index) {}

  /// @brief Compare two operators. This comparison is used to sort operators
  /// and places creation operators (with respect to the true vacuum) before
  /// annihilation operators.
  /// @param other the operator to compare to
  std::strong_ordering operator<=>(const SQOperator &other) const {
    // Here we compare the operators in the following order:
    // 1. creation operators go to the left of annihilation operators
    if (is_creation() != other.is_creation()) {
      return is_creation() ? std::strong_ordering::less
                           : std::strong_ordering::greater;
    }
    // 2. if both operators are creation or annihilation operators, then we
    // compare the space and the index. The space is compared in the reverse
    // order for annihilation operators.
    return is_creation() ? index_ <=> other.index_ : other.index_ <=> index_;
  }
  bool operator==(const SQOperator &) const = default;

  /// @brief Normal-ordered comparison of two operators. This comparison is used
  /// to define the normal ordering of a product of operators and it is
  /// different from the comparison based on the < operator (used to sort
  /// operators).
  /// @param other the operator to compare to
  bool normal_ordered_less(SQOperator const &other) const;

  /// @brief Return the type of this operator
  SQOperatorType type() const { return type_; }

  /// @brief Return the space type of this operator
  SpaceType space_type() const {
    return orbital_subspaces->space_type(space());
  }

  /// @return the symbol of the operator
  std::string_view op_symbol() const {
    return orbital_subspaces->op_symbol(space());
  }

  /// @return is this a creation operator
  bool is_creation() const { return type_ == SQOperatorType::Creation; }

  /// @return is this a quasi-particle creation operator
  bool is_quasiparticle_creation() const {
    return is_creation() != (space_type() == SpaceType::Occupied);
  }

  /// Return the type of this operator
  FieldType field_type() const {
    return orbital_subspaces->field_type(space());
  }

  /// Return the index of this operator
  const Index &index() const { return index_; }

  /// Return the space on which this operator acts
  int space() const { return index_.space(); }

  /// Reindex this operator
  void reindex(const index_map_t &idx_map) { ::reindex(index_, idx_map); }

  /// Return a string representation
  std::string str() const;

  /// Return a LaTeX representation
  std::string latex() const;

  /// Return a compilable representation
  std::string compile(const std::string &format) const;

  /// Return the adjoint of this operator
  SQOperator adjoint() const;

  /// Return the scalar factor that multiplies the commutator of two operators
  scalar_t commutator_factor(const SQOperator &other) const;

private:
  SQOperatorType type_;
  Index index_;
};

// Helper functions

/// Helper function to make an SQOperator object from an index and the type
SQOperator make_sqoperator(const std::string &index, SQOperatorType type);

/// Print to an output stream
std::ostream &operator<<(std::ostream &os, const SQOperator &op);

/// Canonicalize a product of operators and return the sign of the permutation.
/// This function ignores the contractions of the operators that are swapped
inline int canonicalize_sqops(Product<SQOperator> &sqops) {
  return sort_and_get_sign(sqops.vec(), &SQOperator::space);
}

// Hash specialization for SQOperator (pair<SQOperatorType, Index>)
template <> struct ankerl::unordered_dense::hash<SQOperator> {
  using is_avalanching = void;
  uint64_t operator()(SQOperator const &op) const noexcept {
    auto h = hash_utils::hash_first(op.index());
    hash_utils::hash_combine(h, std::to_underlying(op.type()));
    return h;
  }
};
