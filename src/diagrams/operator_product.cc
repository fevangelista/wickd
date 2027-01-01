#include <utility>

#include "operator_product.h"

int OperatorProduct::num_ops() const {
  int result = 0;
  for (const auto &op : elements_) {
    result += op.num_ops();
  }
  return result;
}

int OperatorProduct::canonicalize() {
  int sign = 1;
  for (auto last = elements_.size(); last > 1; --last) {
    // the elements from last onwards are already in place
    for (auto i = 1uz; i < last; ++i) {
      auto &left = elements_[i - 1];
      auto &right = elements_[i];
      if (right < left and do_operators_commute(left, right)) {
        // swapping two odd operators changes the sign
        if (left.num_fermionic_ops() * right.num_fermionic_ops() % 2 != 0) {
          sign = -sign;
        }
        std::swap(left, right);
      }
    }
  }
  return sign;
}

OperatorProduct operator*(OperatorProduct lhs, const OperatorProduct &rhs) {
  lhs *= rhs;
  return lhs;
}
