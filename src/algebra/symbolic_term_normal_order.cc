#include <algorithm>

#include "symbolic_term.h"

static void recursive_vacuum_normal_order(
    const SymbolicTerm &term, scalar_t c,
    std::vector<std::pair<SymbolicTerm, scalar_t>> &new_terms,
    bool only_same_index_contractions) {
  const auto &ops = term.ops();

  // check that the term is valid (no adjacent identical fermionic operators)
  const auto identical = std::ranges::adjacent_find(
      ops, [](SQOperator const &a, SQOperator const &b) {
        return a == b and a.field_type() == FieldType::Fermion;
      });
  if (identical != ops.end())
    return;

  // find the first pair of operators that are not in normal order
  const auto it = std::ranges::adjacent_find(ops, std::ranges::greater{});
  const bool is_normal_ordered = (it == ops.end());

  if (is_normal_ordered) {
    new_terms.push_back({term, c});
  } else {
    const size_t pos = std::distance(ops.begin(), it);
    const auto a = ops[pos];
    const auto b = ops[pos + 1];

    // 1. swap the operators at position pos and pos+1

    // compute the sign of the commutator
    const scalar_t sign = a.commutator_factor(b);
    // create a new term with the operators swapped
    auto swap_ops = ops;
    std::swap(swap_ops[pos], swap_ops[pos + 1]);
    auto swap_term = SymbolicTerm(false, swap_ops, term.tensors());
    // normal order the new term
    recursive_vacuum_normal_order(swap_term, c * sign, new_terms,
                                  only_same_index_contractions);

    // 2. contract the operators at position pos and pos+1

    // Insert a delta if we swap a creation and annihilation of the same space
    if ((a.is_creation() != b.is_creation()) and (a.space() == b.space())) {
      bool is_same_index = a.index() == b.index();
      if (not only_same_index_contractions or is_same_index) {
        std::vector<SQOperator> cont_ops;
        cont_ops.insert(cont_ops.end(), ops.begin(), ops.begin() + pos);
        cont_ops.insert(cont_ops.end(), ops.begin() + pos + 2, ops.end());
        auto removed_term = SymbolicTerm(false, cont_ops, term.tensors());
        // add the delta tensor if the indices are different
        if (not is_same_index) {
          auto lower = b.is_creation() ? a.index() : b.index();
          auto upper = b.is_creation() ? b.index() : a.index();
          Tensor t("delta", {lower}, {upper}, SymmetryType::Nonsymmetric);
          removed_term.add(t);
        }
        recursive_vacuum_normal_order(removed_term, c, new_terms,
                                      only_same_index_contractions);
      }
    }
  }
}

std::vector<std::pair<SymbolicTerm, scalar_t>>
SymbolicTerm::vacuum_normal_order(bool only_same_index_contractions) const {
  std::vector<std::pair<SymbolicTerm, scalar_t>> new_terms;
  recursive_vacuum_normal_order(*this, 1, new_terms,
                                only_same_index_contractions);
  return new_terms;
}
