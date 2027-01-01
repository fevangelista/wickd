#include <algorithm>

#include "symbolic_term.h"

namespace {

using terms_t = std::vector<std::pair<SymbolicTerm, scalar_t>>;

void recursive_vacuum_normal_order(const SymbolicTerm &term, scalar_t c,
                                   terms_t &new_terms,
                                   bool only_same_index_contractions) {
  const auto &ops = term.ops();

  // a product with two adjacent identical fermionic operators is zero
  const auto repeated = std::ranges::adjacent_find(
      ops, [](const SQOperator &a, const SQOperator &b) {
        return a == b and a.field_type() == FieldType::Fermion;
      });
  if (repeated != ops.end()) {
    return;
  }

  // find the first pair of operators that are not in normal order
  const auto it = std::ranges::adjacent_find(ops, std::ranges::greater{});
  if (it == ops.end()) {
    new_terms.emplace_back(term, c);
    return;
  }
  const auto pos = std::distance(ops.begin(), it);
  const SQOperator a = ops[pos];
  const SQOperator b = ops[pos + 1];

  // 1. swap the operators at position pos and pos+1
  auto swap_ops = ops;
  std::swap(swap_ops[pos], swap_ops[pos + 1]);
  recursive_vacuum_normal_order(SymbolicTerm(false, swap_ops, term.tensors()),
                                c * a.commutator_factor(b), new_terms,
                                only_same_index_contractions);

  // 2. contract the operators at position pos and pos+1

  // Insert a delta if we swap a creation and annihilation of the same space
  const bool is_same_index = a.index() == b.index();
  if (a.is_creation() == b.is_creation() or a.space() != b.space() or
      (only_same_index_contractions and not is_same_index)) {
    return;
  }
  auto contracted_ops = ops;
  contracted_ops.erase(contracted_ops.begin() + pos,
                       contracted_ops.begin() + pos + 2);
  SymbolicTerm contracted_term(false, contracted_ops, term.tensors());
  // add the delta tensor if the indices are different
  if (not is_same_index) {
    const auto &creation = a.is_creation() ? a : b;
    const auto &annihilation = a.is_creation() ? b : a;
    contracted_term.add(Tensor("delta", {annihilation.index()},
                               {creation.index()}, SymmetryType::Nonsymmetric));
  }
  recursive_vacuum_normal_order(contracted_term, c, new_terms,
                                only_same_index_contractions);
}

} // namespace

std::vector<std::pair<SymbolicTerm, scalar_t>>
SymbolicTerm::vacuum_normal_order(bool only_same_index_contractions) const {
  terms_t new_terms;
  recursive_vacuum_normal_order(*this, 1, new_terms,
                                only_same_index_contractions);
  return new_terms;
}
