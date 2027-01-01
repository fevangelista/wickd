#include <algorithm>
#include <ranges>
#include <stdexcept>

#include "expression.h"

bool Expression::is_vacuum_normal_ordered() const {
  return std::ranges::all_of(terms_ | std::views::keys,
                             &SymbolicTerm::is_vacuum_normal_ordered);
}

Expression
Expression::vacuum_normal_ordered(bool only_same_index_contractions) const {
  // this function cannot be applied to terms that are labeled as normal ordered
  if (std::ranges::any_of(terms_ | std::views::keys,
                          &SymbolicTerm::is_labeled_normal_ordered)) {
    throw std::runtime_error("Expression::vacuum_normal_ordered: "
                             "this function can be applied only to "
                             "non-normal ordered expressions");
  }
  Expression result;
  for (const auto &[symterm, c] : terms_) {
    for (auto &[new_symterm, new_c] :
         symterm.vacuum_normal_order(only_same_index_contractions)) {
      new_symterm.sort_tensors();
      result.add(new_symterm, c * new_c);
    }
  }
  return result;
}
