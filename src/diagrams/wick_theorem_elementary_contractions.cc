#include <algorithm>
#include <iostream>
#include <numeric>
#include <ranges>

#include <fmt/core.h>

#include "helpers/combinatorics.h"
#include "helpers/helpers.h"
#include "wick_theorem.h"

namespace {

void generate_bounded_allocations_backtrack(
    const std::vector<int> &capacities,
    const std::vector<int> &suffix_capacities, std::size_t pos, int remaining,
    std::vector<int> &allocation, std::vector<std::vector<int>> &allocations) {
  if (remaining < 0 or remaining > suffix_capacities[pos]) {
    return;
  }
  if (pos == capacities.size()) {
    allocations.push_back(allocation);
    return;
  }

  const int max_count = std::min(capacities[pos], remaining);
  for (int count = 0; count <= max_count; ++count) {
    allocation[pos] = count;
    generate_bounded_allocations_backtrack(capacities, suffix_capacities,
                                           pos + 1, remaining - count,
                                           allocation, allocations);
  }
  allocation[pos] = 0;
}

/// Return all the ways to divide total into parts that do not exceed the
/// capacities
std::vector<std::vector<int>>
generate_bounded_allocations(int total, const std::vector<int> &capacities) {
  // the total capacity from each position to the end
  std::vector<int> suffix_capacities(capacities.size() + 1, 0);
  for (auto pos = capacities.size(); pos > 0; --pos) {
    suffix_capacities[pos - 1] = suffix_capacities[pos] + capacities[pos - 1];
  }

  std::vector<std::vector<int>> allocations;
  std::vector<int> allocation(capacities.size(), 0);
  generate_bounded_allocations_backtrack(capacities, suffix_capacities, 0,
                                         total, allocation, allocations);
  return allocations;
}

} // namespace

void WickTheorem::generate_elementary_contractions(const OperatorProduct &ops) {
  const int num_spaces = orbital_subspaces->num_spaces();

  if (prints(PrintLevel::Summary)) {
    std::cout << "\n- Step 1. Generating elementary contractions\n"
              << "\n  Operator   Space   Cre.   Ann."
              << "\n  ------------------------------";
    for (int v = 0; const auto &op : ops) {
      for (int s = 0; s < num_spaces; ++s) {
        std::cout << fmt::format("\n      {}        {}      {}      {}", v,
                                 orbital_subspaces->label(s), op.cre(s),
                                 op.ann(s));
      }
      ++v;
    }
    std::cout << "\n";
  }

  // Fermionic general spaces that may participate in mixed-space cumulants.
  // The existing per-space generator remains responsible for contractions
  // confined to a single general space.
  std::vector<int> general_spaces;

  for (int s = 0; s < num_spaces; ++s) {
    if (prints(PrintLevel::Summary)) {
      std::cout << "\n  Elementary contractions for space "
                << orbital_subspaces->label(s) << ": ";
    }

    using enum SpaceType;
    switch (orbital_subspaces->space_type(s)) {
    case Occupied:
      // 1. Pairwise contractions 1 cre + 1 ann operator:
      // ┌───┐
      // a^+ a
      elementary_contractions_pair(ops, s, SQOperatorType::Creation);
      break;
    case Unoccupied:
      // 2. Pairwise contractions 1 ann + 1 cre operator:
      // ┌───┐
      // a   a^+
      elementary_contractions_pair(ops, s, SQOperatorType::Annihilation);
      break;
    case General:
      // 3. 2k-legged contractions (k >= 1) of k cre + k ann operators:
      // ┌───┬───┬───┐
      // a^+ a   a   a^+
      elementary_contractions_general(ops, s);
      if (orbital_subspaces->is_fermionic(s)) {
        general_spaces.push_back(s);
      }
      break;
    }
  }

  if (mixed_general_contractions_ and general_spaces.size() > 1) {
    elementary_contractions_general_mixed(ops, general_spaces);
  }
}

void WickTheorem::add_elementary_contraction(
    const ElementaryContraction &contraction) {
  elementary_contractions_.push_back(contraction);
  if (prints(PrintLevel::Summary)) {
    std::cout << fmt::format("\n    {:5d}:", elementary_contractions_.size());
    print_elements(contraction, " ");
  }
}

void WickTheorem::elementary_contractions_pair(const OperatorProduct &ops,
                                               int s,
                                               SQOperatorType left_type) {
  const bool left_is_creation = left_type == SQOperatorType::Creation;
  for (auto l = 0uz; l < ops.size(); ++l) {
    for (auto r = l + 1; r < ops.size(); ++r) {
      // the operators that provide the creation and the annihilation operator
      const auto cre = left_is_creation ? l : r;
      const auto ann = left_is_creation ? r : l;
      if (ops[cre].cre(s) > 0 and ops[ann].ann(s) > 0) {
        std::vector<GraphMatrix> contraction(ops.size());
        contraction[cre].set_cre(s, 1);
        contraction[ann].set_ann(s, 1);
        add_elementary_contraction(contraction);
      }
    }
  }
}

void WickTheorem::elementary_contractions_general(const OperatorProduct &ops,
                                                  int s) {
  const int nops = static_cast<int>(ops.size());
  // compute the largest possible cumulant for this space
  int sumcre = 0;
  int sumann = 0;
  for (const auto &op : ops) {
    sumcre += op.cre(s);
    sumann += op.ann(s);
  }
  // the number of legs is limited by the smallest of number of cre/ann
  // operators and the maximum cumulant level allowed
  const int max_half_legs = std::min({sumcre, sumann, maxcumulant_});

  // in this algorithm we loop over all possible lengths of half-leg
  // contractions, partition this number into integers, permute these integers
  // to generate elementary contractions, and test if these are valid
  for (int half_legs = 1; half_legs <= max_half_legs; ++half_legs) {
    if (prints(PrintLevel::Summary)) {
      std::cout << "\n    " << 2 * half_legs << "-legs contractions";
    }
    // create lists of leg partitionings among all operators that are
    // compatible with the number of creation and annihilation operators
    //
    // these vectors store the number of cre/ann operators contracted per
    // operator
    std::vector<std::vector<int>> cre_legs_vec;
    std::vector<std::vector<int>> ann_legs_vec;
    // loop over the partitions of the number of half legs into at most nops
    // numbers. For half_legs = 2 and nops = 2, these are [2] and [1,1]
    for (auto &legs : integer_partitions(half_legs, nops)) {
      // permute the partition (with added zeros, which signify no contraction)
      legs.resize(nops, 0);
      std::ranges::sort(legs);
      do {
        // check if compatible with creation/annihilation operators
        bool is_cre_compatible = true;
        bool is_ann_compatible = true;
        for (const auto &[op, num_legs] : std::views::zip(ops, legs)) {
          is_cre_compatible = is_cre_compatible and num_legs <= op.cre(s);
          is_ann_compatible = is_ann_compatible and num_legs <= op.ann(s);
        }
        if (is_cre_compatible) {
          cre_legs_vec.push_back(legs);
        }
        if (is_ann_compatible) {
          ann_legs_vec.push_back(legs);
        }
      } while (std::ranges::next_permutation(legs).found);
    }

    // combine the creation and annihilation operators
    for (const auto &cre_legs : cre_legs_vec) {
      for (const auto &ann_legs : ann_legs_vec) {
        std::vector<GraphMatrix> contraction(nops);
        int nops_contracted = 0;
        for (int v = 0; v < nops; ++v) {
          contraction[v].set_cre(s, cre_legs[v]);
          contraction[v].set_ann(s, ann_legs[v]);
          nops_contracted += cre_legs[v] + ann_legs[v] > 0;
        }
        // exclude contractions that have legs only on one operator
        if (nops_contracted > 1) {
          add_elementary_contraction(contraction);
        }
      }
    }
  }
}

void WickTheorem::elementary_contractions_general_mixed(
    const OperatorProduct &ops, const std::vector<int> &spaces) {
  const int nops = static_cast<int>(ops.size());
  const int nspaces = static_cast<int>(spaces.size());

  // Flatten the (operator, space) pairs into a list of slots. These vectors
  // store the maximum number of creation/annihilation legs that can be taken
  // from each slot. The slot corresponding to operator v and spaces[p] is
  // stored at v * nspaces + p.
  std::vector<int> cre_capacities;
  std::vector<int> ann_capacities;
  for (const auto &op : ops) {
    for (int s : spaces) {
      cre_capacities.push_back(op.cre(s));
      ann_capacities.push_back(op.ann(s));
    }
  }

  // The number of half legs is limited by the total number of available
  // creation and annihilation operators across all general spaces and by the
  // maximum cumulant level allowed.
  auto sum = [](const std::vector<int> &v) {
    return std::accumulate(v.begin(), v.end(), 0);
  };
  const int max_half_legs =
      std::min({sum(cre_capacities), sum(ann_capacities), maxcumulant_});

  if (prints(PrintLevel::Summary)) {
    std::cout << "\n  Elementary contractions spanning general spaces:";
  }

  // Loop over all possible cumulant ranks. A contraction with half_legs = k
  // contains k creation and k annihilation operators and produces a 2k-legged
  // density/cumulant tensor.
  for (int half_legs = 1; half_legs <= max_half_legs; ++half_legs) {
    // Generate every distribution of half_legs creation/annihilation operators
    // over the flattened slots that is compatible with the available legs.
    // Bounded allocations generate each distribution once, without padding
    // and permuting integer partitions.
    const auto cre_allocations =
        generate_bounded_allocations(half_legs, cre_capacities);
    const auto ann_allocations =
        generate_bounded_allocations(half_legs, ann_capacities);

    // Combine the creation and annihilation distributions.
    for (const auto &cre : cre_allocations) {
      for (const auto &ann : ann_allocations) {
        // Convert the flattened allocations into one GraphMatrix per operator
        // block. Unlike the one-space case, a GraphMatrix may have nonzero
        // entries in several general spaces. Mark the operator blocks and
        // orbital spaces touched by this contraction.
        std::vector<GraphMatrix> contraction(nops);
        std::vector<bool> touched_ops(nops, false);
        std::vector<bool> touched_spaces(nspaces, false);
        for (int v = 0; v < nops; ++v) {
          for (int p = 0; p < nspaces; ++p) {
            const int slot = v * nspaces + p;
            contraction[v].set_cre(spaces[p], cre[slot]);
            contraction[v].set_ann(spaces[p], ann[slot]);
            if (cre[slot] + ann[slot] > 0) {
              touched_ops[v] = true;
              touched_spaces[p] = true;
            }
          }
        }

        // As for the one-space generator, exclude contractions internal to a
        // single normal-ordered operator block. Also require at least two
        // spaces so this generator does not duplicate contractions produced
        // by elementary_contractions_general.
        if (std::ranges::count(touched_ops, true) > 1 and
            std::ranges::count(touched_spaces, true) > 1) {
          add_elementary_contraction(contraction);
        }
      }
    }
  }
}
