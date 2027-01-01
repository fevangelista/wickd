#include <algorithm>
#include <iostream>
#include <numeric>
#include <optional>
#include <ranges>

#include "helpers/helpers.h"
#include "wick_theorem.h"
#include "wick_theorem_print.h"

namespace {

/// Return the vector [0, 1, ..., n - 1]
std::vector<int> identity_permutation(std::size_t n) {
  std::vector<int> result(n);
  std::iota(result.begin(), result.end(), 0);
  return result;
}

/// Return the sign of a permutation of operators, or nothing if the permutation
/// swaps operators that do not commute
/// @param num_fermionic_ops the number of fermions in each operator
std::optional<int>
ops_permutation_sign(std::vector<int> ops_perm,
                     const std::vector<int> &num_fermionic_ops,
                     const std::vector<std::vector<bool>> &commutable) {
  // Here we reorder the operators one by one and in the process check if
  // this permutation is allowed. We also keep track of the sign, which
  // depends on the number of fermionic second quantized operators permuted
  int sign = 1;
  for (auto last = ops_perm.size(); last > 1; --last) {
    // the elements from last onwards are already in place
    for (auto i = 1uz; i < last; ++i) {
      int &left = ops_perm[i - 1];
      int &right = ops_perm[i];
      if (right < left) {
        if (not commutable[right][left]) {
          return std::nullopt;
        }
        if (num_fermionic_ops[left] * num_fermionic_ops[right] % 2 != 0) {
          sign = -sign;
        }
        std::swap(left, right);
      }
    }
  }
  return sign;
}

/// Return true if rearranging two operators does not change the result of a
/// contraction. This is the case if they are not connected by a contraction of
/// one creation and one annihilation operator
bool do_contractions_commute(int i, int j,
                             const CompositeContraction &contractions) {
  // Check if this operator has a creation/annihilation leg. The two legs may
  // belong to different general spaces
  auto has_cre = [](const GraphMatrix &g) {
    return std::ranges::any_of(g.elements(),
                               [](auto p) { return p.first > 0; });
  };
  auto has_ann = [](const GraphMatrix &g) {
    return std::ranges::any_of(g.elements(),
                               [](auto p) { return p.second > 0; });
  };
  return std::ranges::none_of(
      contractions, [&](const ElementaryContraction &contraction) {
        return contraction.num_ops() == 2 and
               ((has_cre(contraction[i]) and has_ann(contraction[j])) or
                (has_ann(contraction[i]) and has_cre(contraction[j])));
      });
}

} // namespace

std::tuple<OperatorProduct, CompositeContraction, int>
WickTheorem::canonicalize_contraction_graph(
    const OperatorProduct &ops,
    const CompositeContraction &contractions) const {
  const int nops = static_cast<int>(ops.size());

  if (prints(PrintLevel::Detailed)) {
    std::cout << "  Graph of the contraction to canonicalize:" << std::endl;
    print_contraction_graph(ops, contractions, identity_permutation(nops),
                            identity_permutation(contractions.size()));
  }

  // create a matrix that tells us if we can permute the position of two
  // operators
  std::vector<std::vector<bool>> commutable(nops,
                                            std::vector<bool>(nops, false));
  for (int i = 0; i < nops; ++i) {
    for (int j = 0; j < nops; ++j) {
      commutable[i][j] = do_contractions_commute(i, j, contractions);
    }
  }
  if (prints(PrintLevel::Detailed)) {
    std::cout << "\n  Commutable operator matrix:" << std::endl;
    for (const auto &row : commutable) {
      print_elements(row, "    ");
      std::cout << std::endl;
    }
    std::cout << std::endl;
  }

  std::vector<int> num_fermionic_ops;
  for (const auto &op : ops) {
    num_fermionic_ops.push_back(op.num_fermionic_ops());
  }

  // 1. Generate all the allowed permutations of operators and their sign
  std::vector<std::pair<std::vector<int>, int>> ops_perms;
  auto ops_perm = identity_permutation(nops);
  do {
    const auto sign =
        ops_permutation_sign(ops_perm, num_fermionic_ops, commutable);
    if (sign) {
      ops_perms.emplace_back(ops_perm, *sign);
    }
    if (prints(PrintLevel::Detailed)) {
      print_elements(ops_perm, "  Operator permutation: ");
      if (sign) {
        std::cout << ", sign = " << scalar_t(*sign).repr() << " (allowed)"
                  << std::endl;
      } else {
        std::cout << " (not allowed)" << std::endl;
      }
    }
  } while (std::ranges::next_permutation(ops_perm).found);

  if (prints(PrintLevel::Detailed)) {
    std::cout << "\n  Found " << ops_perms.size()
              << " valid operator permutations\n"
              << std::endl;
  }

  // The graph order is lexicographic: operators first, then contractions. We
  // exploit this to consider contraction order only for operator permutations
  // that produce the minimum operator sequence.

  // 2. Find the permutations that give the minimum sequence of operators. There
  // is only one if the operators are distinguishable, which is the common case.
  auto operator_sequence_less = [&ops](const auto &lhs, const auto &rhs) {
    auto get_op = [&ops](int i) -> const Operator & { return ops[i]; };
    return std::ranges::lexicographical_compare(lhs.first, rhs.first, {},
                                                get_op, get_op);
  };
  const auto minimum =
      std::ranges::min_element(ops_perms, operator_sequence_less);
  auto tied_perms = ops_perms | std::views::filter([&](const auto &perm) {
                      // no permutation is smaller than the minimum
                      return not operator_sequence_less(*minimum, perm);
                    });

  if (prints(PrintLevel::Detailed)) {
    std::cout << "  Tie set size: " << std::ranges::distance(tied_perms)
              << " op permutation(s)\n"
              << std::endl;
  }

  // 3. Sort the contractions once for each tied operator permutation.
  // This directly gives the minimum contraction sequence for that operator
  // order and avoids enumerating all c! contraction permutations.
  const std::pair<std::vector<int>, int> *canonical_ops_perm = nullptr;
  std::vector<int> canonical_contr_perm;

  auto is_smaller_than_canonical = [&](const std::vector<int> &ops_perm,
                                       const std::vector<int> &contr_perm) {
    const auto &canonical_perm = canonical_ops_perm->first;
    for (const auto [c, canonical_c] :
         std::views::zip(contr_perm, canonical_contr_perm)) {
      const auto &lhs = contractions[c];
      const auto &rhs = contractions[canonical_c];
      if (canonical_contraction_less(lhs, ops_perm, rhs, canonical_perm)) {
        return true;
      }
      if (canonical_contraction_less(rhs, canonical_perm, lhs, ops_perm)) {
        return false;
      }
    }
    return false;
  };

  for (const auto &perm : tied_perms) {
    auto contr_perm = identity_permutation(contractions.size());
    std::ranges::stable_sort(contr_perm, [&](int lhs, int rhs) {
      return canonical_contraction_less(contractions[lhs], perm.first,
                                        contractions[rhs], perm.first);
    });
    if (not canonical_ops_perm or
        is_smaller_than_canonical(perm.first, contr_perm)) {
      canonical_ops_perm = &perm;
      canonical_contr_perm = std::move(contr_perm);
    }
  }

  // 4. Apply the permutations. The order of the operators determines also the
  // order of the graph matrices of each contraction
  const auto &[canonical_order, canonical_sign] = *canonical_ops_perm;
  OperatorProduct canonical_ops;
  for (int o : canonical_order) {
    canonical_ops.push_back(ops[o]);
  }
  CompositeContraction canonical_contr;
  for (int c : canonical_contr_perm) {
    std::vector<GraphMatrix> permuted_contr;
    for (int o : canonical_order) {
      permuted_contr.push_back(contractions[c][o]);
    }
    canonical_contr.push_back(permuted_contr);
  }

  if (prints(PrintLevel::Detailed)) {
    std::cout << "\n  Canonical form of the contraction:" << std::endl;
    std::cout << "    Sign = " << scalar_t(canonical_sign).repr() << std::endl;
    print_elements(canonical_order, "    Operator permutation: ");
    std::cout << std::endl;
    print_elements(canonical_contr_perm, "    Contraction permutation: ");
    std::cout << std::endl;
    std::cout << "    Graph of the canonical contraction:" << std::endl;
    print_contraction_graph(ops, contractions, canonical_order,
                            canonical_contr_perm);
    std::cout << std::endl;
  }

  return {canonical_ops, canonical_contr, canonical_sign};
}
