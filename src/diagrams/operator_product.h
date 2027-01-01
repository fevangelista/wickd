#pragma once

#include "helpers/product.hpp"
#include "operator.h"
#include "wickd-def.h"

class OperatorProduct : public Product<Operator> {
public:
  /// Constructors
  using Product<Operator>::Product;
  OperatorProduct(const Product<Operator> &product)
      : Product<Operator>(product) {}

  scalar_t canonicalize();

  int num_ops() const;
};

OperatorProduct operator*(OperatorProduct lhs, const OperatorProduct &rhs);

/// Hash function for OperatorProduct
template <> struct ankerl::unordered_dense::hash<OperatorProduct> {
  uint64_t operator()(OperatorProduct const &op) const noexcept {
    uint64_t h = 0;
    hash_utils::hash_range(h, op);
    return h;
  }
};
