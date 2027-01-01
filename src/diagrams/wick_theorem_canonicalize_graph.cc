#include <algorithm>
#include <iostream>
#include <numeric>
#include <optional>

#include "helpers/helpers.h"

#include "wick_theorem.h"
#include "wick_theorem_helpers.h"

/// Return the sign of a permutation of operators, if it is allowed
static std::optional<int>
ops_permutation_sign(const std::vector<int> &num_fermionic_ops,
                     std::vector<int> ops_perm,
                     const std::vector<std::vector<bool>> &permutable) {
  // ok, so we are given a permutation of some operators and a matrix that tells
  // us which operators/contractions commute. Let's find out if this permutation
  // is consistent with the allowed permutations.

  // Here we reorder the operators one by one and in the process check if
  // this permutation is allowed. We also keep track of the sign, which
  // depends on the number of fermionic second quantized operators permuted
  int sign = 1;
  int n = ops_perm.size();
  for (int i = 0; i < n - 1; i++) {
    // Last i elements are already in place
    for (int j = 0; j < n - i - 1; j++) {
      if (ops_perm[j + 1] < ops_perm[j]) {
        // permutable
        if (permutable[ops_perm[j + 1]][ops_perm[j]]) {
          // the parity is given by the product of number of operators
          sign *= 1 - 2 * ((num_fermionic_ops[ops_perm[j + 1]] *
                            num_fermionic_ops[ops_perm[j]]) %
                           2);
          std::swap(ops_perm[j], ops_perm[j + 1]);
        } else {
          // this permutation is not valid
          return std::nullopt;
        }
      }
    }
  }
  return sign;
}

static bool do_contractions_commute(int i, int j,
                                    const CompositeContraction &contractions) {
  // contractions commute if rearranging two operators does not change the final
  // result
  // loop over all elementary contractions
  for (const auto &el_contr : contractions) {
    // Check if this is a single contraction. Its creation and annihilation
    // legs may belong to different general spaces, so determine the role of
    // each operator across all spaces before comparing them.
    if (el_contr.num_ops() == 2) {
      int i_cre = 0;
      int i_ann = 0;
      int j_cre = 0;
      int j_ann = 0;
      for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
        i_cre += el_contr[i].cre(s);
        i_ann += el_contr[i].ann(s);
        j_cre += el_contr[j].cre(s);
        j_ann += el_contr[j].ann(s);
      }
      if (i_cre * j_ann > 0 || i_ann * j_cre > 0) {
        return false;
      }
    }
  }
  return true;
}

static std::vector<int> iota_vector(std::size_t n) {
  std::vector<int> v(n);
  std::iota(v.begin(), v.end(), 0);
  return v;
}

std::tuple<OperatorProduct, CompositeContraction, int>
WickTheorem::canonicalize_contraction_graph(
    const OperatorProduct &ops,
    const CompositeContraction &contractions) const {

  if (prints(PrintLevel::Detailed)) {
    std::cout << "  Graph of the contraction to canonicalize:" << std::endl;
    print_contraction_graph(ops, contractions, iota_vector(ops.size()),
                            iota_vector(contractions.size()));
  }

  const int nops = ops.size();

  // create a matrix that tells us if we can permute the position of two
  // operators
  std::vector<std::vector<bool>> commutable(nops,
                                            std::vector<bool>(nops, false));
  for (int i = 0; i < nops; i++) {
    for (int j = 0; j < nops; j++) {
      // check if commuting operators i and j changes the contraction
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

  // 1. Generate all possible permutation of operators
  // these vectors store the allowed permutations
  std::vector<std::vector<int>> ops_perms;
  std::vector<int> ops_perms_sign;

  // Loop over all permutations of operators
  auto ops_perm = iota_vector(nops);
  do {
    const auto sign =
        ops_permutation_sign(num_fermionic_ops, ops_perm, commutable);
    if (sign) {
      ops_perms.push_back(ops_perm);
      ops_perms_sign.push_back(*sign);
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

  // Pass 1: find the minimum operator sequence among all valid op permutations.
  // Cost: O(|ops_perms| × nops).
  auto get_op = [&](int i) -> const Operator & { return ops[i]; };
  auto ops_seq_less = [&](int a, int b) {
    return std::ranges::lexicographical_compare(ops_perms[a], ops_perms[b], {},
                                                get_op, get_op);
  };

  int min_ops_idx = 0;
  for (int a = 1; a < static_cast<int>(ops_perms.size()); a++) {
    if (ops_seq_less(a, min_ops_idx))
      min_ops_idx = a;
  }

  // Pass 2: collect the tie set - all op permutations with the same minimum
  // operator sequence.  k == 1 whenever the operators are distinguishable,
  // which is the common case.
  std::vector<int> tied_ops;
  for (int a = 0; a < static_cast<int>(ops_perms.size()); a++) {
    if ((not ops_seq_less(a, min_ops_idx)) and
        (not ops_seq_less(min_ops_idx, a))) {
      tied_ops.push_back(a);
    }
  }

  if (prints(PrintLevel::Detailed)) {
    std::cout << "  Tie set size: " << tied_ops.size() << " op permutation(s)\n"
              << std::endl;
  }

  // Pass 3: sort the contractions once for each tied operator permutation.
  // This directly gives the minimum contraction sequence for that operator
  // order and avoids enumerating all c! contraction permutations.
  int canonical_ops_perm_idx = tied_ops[0];
  std::vector<int> canonical_contr_perm;
  bool have_canonical_contr_perm = false;

  auto contraction_sequence_less =
      [&](int lhs_ops_idx, const std::vector<int> &lhs_perm, int rhs_ops_idx,
          const std::vector<int> &rhs_perm) {
        for (std::size_t c = 0; c < lhs_perm.size(); ++c) {
          const auto &lhs = contractions[lhs_perm[c]];
          const auto &rhs = contractions[rhs_perm[c]];
          if (canonical_contraction_less(lhs, ops_perms[lhs_ops_idx], rhs,
                                         ops_perms[rhs_ops_idx])) {
            return true;
          }
          if (canonical_contraction_less(rhs, ops_perms[rhs_ops_idx], lhs,
                                         ops_perms[lhs_ops_idx])) {
            return false;
          }
        }
        return false;
      };

  for (int oi : tied_ops) {
    auto con_perm = iota_vector(contractions.size());
    std::ranges::stable_sort(con_perm, [&](int lhs, int rhs) {
      return canonical_contraction_less(contractions[lhs], ops_perms[oi],
                                        contractions[rhs], ops_perms[oi]);
    });

    if (!have_canonical_contr_perm ||
        contraction_sequence_less(oi, con_perm, canonical_ops_perm_idx,
                                  canonical_contr_perm)) {
      canonical_ops_perm_idx = oi;
      canonical_contr_perm = std::move(con_perm);
      have_canonical_contr_perm = true;
    }
  }

  // Get the sign associated with rearranging the operators
  const int canonical_sign = ops_perms_sign[canonical_ops_perm_idx];

  // Get the canonical order of the operators
  OperatorProduct canonical_ops;
  for (int o : ops_perms[canonical_ops_perm_idx]) {
    canonical_ops.push_back(ops[o]);
  }

  // Get the canonical order of the contractions
  // permute the order and operator upon a contraction acts
  CompositeContraction canonical_contr;
  for (int c : canonical_contr_perm) {
    std::vector<GraphMatrix> permuted_contr;
    for (int o : ops_perms[canonical_ops_perm_idx]) {
      permuted_contr.push_back(contractions[c][o]);
    }
    canonical_contr.push_back(permuted_contr);
  }

  if (prints(PrintLevel::Detailed)) {
    std::cout << "\n  Canonical form of the contraction:" << std::endl;
    std::cout << "    Sign = " << scalar_t(canonical_sign).repr() << std::endl;
    print_elements(ops_perms[canonical_ops_perm_idx],
                   "    Operator permutation: ");
    std::cout << std::endl;
    print_elements(canonical_contr_perm, "    Contraction permutation: ");
    std::cout << std::endl;
    std::cout << "    Graph of the canonical contraction:" << std::endl;
    print_contraction_graph(ops, contractions,
                            ops_perms[canonical_ops_perm_idx],
                            canonical_contr_perm);
    std::cout << std::endl;
  }

  return {canonical_ops, canonical_contr, canonical_sign};
}
