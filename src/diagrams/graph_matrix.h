#pragma once

#include <array>
#include <compare>
#include <string>
#include <string_view>
#include <vector>

#include "helpers/hash_utils.hpp"
#include "wickd-def.h"

/// A class to keep track of creation and annilation operators,
/// and their contractions, which we call a graph matrix.
/// This object stores a vector of pairs of number for each space
class GraphMatrix {
  // Here we use an optimized way to store the graph matrix
  // We assume that we work at most with 8 different spaces, which
  // should be enough for virtually any type of application
  using graph_matrix_t = std::array<std::pair<int, int>, max_orbital_spaces>;

public:
  /// Constructor
  GraphMatrix() = default;

  /// Constructor. Set number of creation and annihilation operators
  GraphMatrix(const std::vector<int> &cre, const std::vector<int> &ann);

  /// Return a vector of pairs of creation/annihilation operators
  const graph_matrix_t &elements() const { return elements_; }

  /// Return a pair of creation/annihilation operators in space
  const std::pair<int, int> &elements(int space) const {
    return elements_[space];
  }

  /// Return the number of creation operators in space
  int cre(int space) const { return elements_[space].first; }

  /// Return the number of annihilation operators in space
  int ann(int space) const { return elements_[space].second; }

  /// Set the number of creation operators in space
  void set_cre(int space, int value) { elements_[space].first = value; }

  /// Set the number of annihilation operators in space
  void set_ann(int space, int value) { elements_[space].second = value; }

  /// Return the number of creation + annilation operators represented by this
  /// graph matrix
  int num_ops() const;

  /// Return the number of creation + annilation operators represented by this
  /// graph matrix in a given space
  int num_ops(int space) const { return cre(space) + ann(space); }

  /// Comparison operators used for sorting
  auto operator<=>(const GraphMatrix &) const = default;

  // Adds the operator count of another object
  GraphMatrix &operator+=(const GraphMatrix &rhs);

  // Subtracts the operator count of another object
  GraphMatrix &operator-=(const GraphMatrix &rhs);

  // Return the hermitian conjugate of this operator
  GraphMatrix adjoint() const;

  /// Return a string representation of the operator
  std::string str() const;

  /// Write a string representation of the operator to a stream
  friend std::ostream &operator<<(std::ostream &os, const GraphMatrix &v);

private:
  /// This object stores the number of creation/annihilation
  /// operators in each space. This initializes it to all zeros
  graph_matrix_t elements_ = {};
};

// Helper functions

/// Return the sum of the number creation and annihilation operator for a vector
/// of graph matrices
int sum_num_ops(const std::vector<GraphMatrix> &graph_matrix);

/// Return a nice string representation of a vector of graph matrices
std::string to_string(const std::vector<GraphMatrix> &elements_vec);

std::string signature(const GraphMatrix &graph_matrix);

std::string signature(const std::vector<GraphMatrix> &elements_vec);

/// Hash function for GraphMatrix
template <> struct ankerl::unordered_dense::hash<GraphMatrix> {
  using is_avalanching = void;
  uint64_t operator()(GraphMatrix const &gm) const noexcept {
    const auto &e = gm.elements();
    return hash_utils::hash_first(
        std::string_view{reinterpret_cast<const char *>(e.data()), sizeof(e)});
  }
};
