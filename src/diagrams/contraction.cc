#include <algorithm>
#include <cassert>
#include <numeric>
#include <ranges>

#include "contraction.h"
#include "helpers/orbital_space.h"

std::vector<int>
ElementaryContraction::spaces_in_elementary_contraction() const {
  std::vector<int> spaces;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    if (std::ranges::any_of(elements_, [s](const GraphMatrix &g) {
          return g.num_ops(s) > 0;
        })) {
      spaces.push_back(s);
    }
  }
  return spaces;
}

int CompositeContraction::num_ops() const {
  int result = 0;
  for (const auto &contraction : elements_) {
    result += contraction.num_ops();
  }
  return result;
}

bool canonical_contraction_less(const ElementaryContraction &lhs,
                                const std::vector<int> &lhs_operator_order,
                                const ElementaryContraction &rhs,
                                const std::vector<int> &rhs_operator_order) {
  assert(lhs_operator_order.size() == rhs_operator_order.size());
  assert(lhs.size() == lhs_operator_order.size());
  assert(rhs.size() == rhs_operator_order.size());

  // the contraction with the largest graph matrices comes first
  for (const auto [l, r] :
       std::views::zip(lhs_operator_order, rhs_operator_order)) {
    if (const auto order = rhs[r] <=> lhs[l]; order != 0) {
      return order < 0;
    }
  }
  return false;
}

CompositeContraction
canonical_contraction_order(const CompositeContraction &contractions) {
  CompositeContraction ordered_contractions(contractions);
  if (ordered_contractions.size() < 2) {
    return ordered_contractions;
  }

  std::vector<int> operator_order(ordered_contractions[0].size());
  std::iota(operator_order.begin(), operator_order.end(), 0);
  std::ranges::stable_sort(
      ordered_contractions,
      [&](const ElementaryContraction &lhs, const ElementaryContraction &rhs) {
        return canonical_contraction_less(lhs, operator_order, rhs,
                                          operator_order);
      });
  return ordered_contractions;
}
