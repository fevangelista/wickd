#pragma once

#include <initializer_list>
#include <ranges>
#include <vector>

/// A product of noncommuting elements
template <class T> class Product {
public:
  Product() = default;
  Product(const std::vector<T> &elements) : elements_(elements) {}
  Product(std::initializer_list<T> elements) : elements_(elements) {}

  void clear() { elements_.clear(); }

  size_t size() const { return elements_.size(); }

  void push_back(const T &e) { elements_.push_back(e); }

  /// Products are compared element by element
  auto operator<=>(const Product &) const = default;

  /// Return the product of the adjoint of the elements in the opposite order
  Product adjoint() const {
    Product result;
    for (const auto &e : elements_ | std::views::reverse) {
      result.push_back(e.adjoint());
    }
    return result;
  }

  T &operator[](size_t n) { return elements_[n]; }
  const T &operator[](size_t n) const { return elements_[n]; }

  auto begin() { return elements_.begin(); }
  auto begin() const { return elements_.begin(); }
  auto end() { return elements_.end(); }
  auto end() const { return elements_.end(); }

  const std::vector<T> &vec() const { return elements_; }
  std::vector<T> &vec() { return elements_; }

  /// @brief Multiplication assignment operator
  /// @param rhs the product to multiply by
  Product &operator*=(const Product &rhs) {
    elements_.insert(elements_.end(), rhs.elements_.begin(),
                     rhs.elements_.end());
    return *this;
  }

protected:
  std::vector<T> elements_;
};

template <class T> Product<T> operator*(Product<T> lhs, const Product<T> &rhs) {
  lhs *= rhs;
  return lhs;
}
