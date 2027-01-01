#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "helpers/unordered_dense.h"

/// Represents a vector space of objects of type T over the field F
template <typename Derived, class T, class F> class Algebra {

public:
  /// @brief A type used to store an element of the algebra. Uses a map from
  /// elements of type T to field elements of type F
  using vecspace_t = ankerl::unordered_dense::map<T, F>;

  /// @brief Default constructor
  Algebra() = default;

  /// @brief Construct from a map
  /// @param v the element of the algebra
  Algebra(const vecspace_t &v) : terms_(v) {}

  /// @brief The number of elements in the term
  size_t size() const { return terms_.size(); }
  /// @brief Return the terms as a map
  const vecspace_t &terms() const { return terms_; }
  /// @brief Return the terms as a map
  vecspace_t &terms() { return terms_; }

  /// @brief Return the terms as a sorted vector
  std::vector<std::pair<T, F>> sorted_terms() const {
    std::vector<std::pair<T, F>> result(terms_.begin(), terms_.end());
    std::ranges::sort(result, {}, &std::pair<T, F>::first);
    return result;
  }

  /// @brief Add a term
  /// @param e an element of the vector space
  /// @param c an element of the field
  void add(const T &e, const F &c = F(1)) {
    // don't add a zero term
    if (c == 0) {
      return;
    }
    const auto [term, is_new] = terms_.try_emplace(e, c);
    if (not is_new) {
      // found key: just add the factor to the existing term
      term->second += c;
      // if after addition the result is zero, eliminate from map
      if (term->second == 0) {
        terms_.erase(term);
      }
    }
  }

  /// test if element is in the space
  bool contains(const T &e) const { return terms_.contains(e); }

  /// @brief Is this term equal to another term?
  bool operator==(const Algebra &) const = default;

  /// @brief Dot product of two terms
  F dot(const Derived &rhs) const {
    F result(0);
    for (const auto &[e, c] : terms()) {
      if (const auto it = rhs.terms().find(e); it != rhs.terms().end()) {
        result += c * it->second;
      }
    }
    return result;
  }

  /// @brief Norm of the term
  double norm() const {
    double result = 0;
    for (const auto &[e, c] : terms()) {
      result += (c * c).to_double();
    }
    return std::sqrt(result);
  }

  /// @brief Unary minus operator
  Derived operator-() const {
    Derived result;
    for (const auto &[e, c] : terms()) {
      result.add(e, -c);
    }
    return result;
  }

  /// @brief Addition assignment operator
  /// @param rhs the term to add
  Algebra &operator+=(const std::pair<T, F> &rhs) {
    add(rhs.first, rhs.second);
    return *this;
  }

  /// @brief Addition assignment operator
  /// @param rhs the term to add
  Algebra &operator+=(const Algebra &rhs) {
    for (const auto &[e, c] : rhs.terms()) {
      add(e, c);
    }
    return *this;
  }

  /// @brief Subtraction assignment operator
  /// @param rhs the term to subtract
  Algebra &operator-=(const Algebra &rhs) {
    for (const auto &[e, c] : rhs.terms()) {
      add(e, -c);
    }
    return *this;
  }

  /// @brief Multiplication assignment operator
  /// @param rhs the term to multiply by
  Algebra &operator*=(const Algebra &rhs) {
    Algebra result;
    for (const auto &[e, c] : terms()) {
      for (const auto &[er, cr] : rhs.terms()) {
        result.add(e * er, c * cr);
      }
    }
    terms_ = std::move(result.terms_);
    return *this;
  }

  /// @brief Scalar multiplication assignment operator
  /// @param rhs the scalar to multiply by
  Algebra &operator*=(F factor) {
    // terms with a zero coefficient are not stored
    if (factor == 0) {
      terms_.clear();
    }
    for (auto &[e, c] : terms()) {
      c *= factor;
    }
    return *this;
  }

  /// @brief Scalar division assignment operator
  Algebra &operator/=(F factor) {
    if (factor == 0) {
      throw std::runtime_error("division by zero");
    }
    for (auto &[e, c] : terms()) {
      c /= factor;
    }
    return *this;
  }

  /// @brief Addition operator
  /// @param rhs the term to add
  friend Derived operator+(Derived lhs, const Derived &rhs) {
    lhs += rhs;
    return lhs;
  }

  /// @brief Subtraction operator
  friend Derived operator-(Derived lhs, const Derived &rhs) {
    lhs -= rhs;
    return lhs;
  }

  /// @brief Multiplication operator
  friend Derived operator*(Derived lhs, const Derived &rhs) {
    lhs *= rhs;
    return lhs;
  }

  /// @brief Scalar multiplication operator
  friend Derived operator*(Derived lhs, const F &rhs) {
    lhs *= rhs;
    return lhs;
  }

  auto begin() { return terms_.begin(); }
  auto begin() const { return terms_.begin(); }
  auto end() { return terms_.end(); }
  auto end() const { return terms_.end(); }

protected:
  vecspace_t terms_;
};
