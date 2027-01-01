#pragma once

#include <compare>
#include <string>
#include <vector>

#include "graph_matrix.h"
#include "helpers/hash_utils.hpp"
#include "wickd-def.h"

/// A class to represent operators
class Operator {

public:
  /// Constructor
  /// @param label: the label of the operator
  /// @param cre: the number of creation operators per orbital space
  /// @param ann: the number of annihilation operators per orbital space
  Operator(const std::string &label, const std::vector<int> &cre,
           const std::vector<int> &ann)
      : label_(label), graph_matrix_(cre, ann) {}

  Operator(const std::string &label, const GraphMatrix &graph_matrix)
      : label_(label), graph_matrix_(graph_matrix) {}

  /// Return the label of the operator
  const std::string &label() const { return label_; }

  /// The graph matrix object
  const GraphMatrix &graph_matrix() const { return graph_matrix_; }

  /// One over the number of permutations of equivalent operators
  scalar_t factor() const;

  Operator adjoint() const { return Operator(label_, graph_matrix_.adjoint()); }

  /// Return the number of creation operators in space
  int cre(int space) const;

  /// Return the number of annihilation operators in space
  int ann(int space) const;

  /// Return the number of creation + annilation operators represented by this
  /// graph_matrix
  int num_ops() const { return graph_matrix_.num_ops(); }

  /// Return the number of fermionic creation + annihilation operators
  int num_fermionic_ops() const;

  /// Comparison operator used for sorting
  auto operator<=>(const Operator &) const = default;

  /// Return a string representation of the operator
  std::string str() const;

  /// Write a string representation of the operator to a stream
  friend std::ostream &operator<<(std::ostream &os, const Operator &op);

private:
  /// The label of the operator
  std::string label_;

  /// The number of creation/annihilation operators in each space
  GraphMatrix graph_matrix_;
};

/// Check if two operators commute
bool do_operators_commute(const Operator &a, const Operator &b);

bool operator_noncommuting_less(const Operator &a, const Operator &b);

// Helper functions

/// Create an operator
Operator make_diag_operator(const std::string &label,
                            const std::vector<char> &cre_labels,
                            const std::vector<char> &ann_labels);

/// Hash function for Operator
template <> struct ankerl::unordered_dense::hash<Operator> {
  using is_avalanching = void;
  uint64_t operator()(Operator const &op) const noexcept {
    auto h = hash_utils::hash_first(op.label());
    hash_utils::hash_combine(h, op.graph_matrix());
    return h;
  }
};
