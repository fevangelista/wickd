#include <cstdint>

#include "operator_product.h"

int OperatorProduct::num_ops() const {
  int r = 0;
  for (const auto &op : elements_) {
    r += op.num_ops();
  }
  return r;
}

scalar_t OperatorProduct::canonicalize() {
  std::int64_t nperm = 0;
  std::int64_t n = static_cast<std::int64_t>(elements_.size());
  for (std::int64_t i = 0; i < n - 1; i++) {
    // Last i elements are already in place
    for (std::int64_t j = 0; j < n - i - 1; j++) {
      if (operator_noncommuting_less(elements_[j + 1], elements_[j])) {
        nperm += elements_[j].num_fermionic_ops() *
                 elements_[j + 1].num_fermionic_ops();
        std::swap(elements_[j], elements_[j + 1]);
      }
    }
  }
  return nperm % 2 == 0 ? scalar_t(1, 1) : scalar_t(-1, 1);
}

OperatorProduct operator*(OperatorProduct lhs, const OperatorProduct &rhs) {
  lhs *= rhs;
  return lhs;
}
