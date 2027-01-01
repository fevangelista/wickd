#include <algorithm>
#include <array>
#include <atomic>
#include <future>
#include <iostream>
#include <ranges>
#include <stdexcept>
#include <thread>

#include <fmt/core.h>

#include "helpers/combinatorics.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"
#include "helpers/timer.hpp"
#include "wick_theorem.h"
#include "wick_theorem_print.h"

namespace {

/// The second quantized operators (legs) of a product of operators, and the
/// tensors that multiply them
struct OperatorLegs {
  std::vector<Tensor> tensors;
  std::vector<SQOperator> sqops;

  /// The position in sqops of the first creation leg and of the last
  /// annihilation leg of each operator in each space
  using positions_t = std::array<int, max_orbital_spaces>;
  std::vector<positions_t> first_cre;
  std::vector<positions_t> last_ann;

  /// Return the position in sqops of the ith creation or annihilation leg of
  /// operator v in space s. The annihilation legs are in the opposite order
  int position(int v, int s, bool creation, int i) const {
    return creation ? first_cre[v][s] + i : last_ann[v][s] - i;
  }
};

/// Create the second quantized operators and the tensors of a product
OperatorLegs make_legs(const OperatorProduct &ops, bool print) {
  const int num_spaces = orbital_subspaces->num_spaces();
  OperatorLegs legs;
  // the number of indices used in each space
  std::vector<int> num_indices(num_spaces, 0);

  for (int v = 0; const auto &op : ops) {
    auto add_leg = [&](SQOperatorType type, int s, int i,
                       std::vector<Index> &indices) {
      if (print) {
        print_leg(v, s, type == SQOperatorType::Creation, i, legs.sqops.size());
      }
      const Index index(s, num_indices[s]++);
      legs.sqops.emplace_back(type, index);
      indices.push_back(index);
    };

    // Creation operators (lower indices)
    auto &first_cre = legs.first_cre.emplace_back();
    std::vector<Index> lower;
    for (int s = 0; s < num_spaces; ++s) {
      first_cre[s] = static_cast<int>(legs.sqops.size());
      for (int i = 0; i < op.cre(s); ++i) {
        add_leg(SQOperatorType::Creation, s, i, lower);
      }
    }

    // Annihilation operators (upper indices). These are laid out in the
    // opposite order, hence the need to reverse the upper indices of the tensor
    auto &last_ann = legs.last_ann.emplace_back();
    std::vector<Index> upper;
    for (int s = num_spaces - 1; s >= 0; --s) {
      for (int i = op.ann(s) - 1; i >= 0; --i) {
        add_leg(SQOperatorType::Annihilation, s, i, upper);
      }
      last_ann[s] = static_cast<int>(legs.sqops.size()) - 1;
    }
    std::ranges::reverse(upper);

    legs.tensors.emplace_back(op.label(), lower, upper,
                              SymmetryType::Antisymmetric);
    ++v;
  }
  return legs;
}

/// Return the positions of the creation or of the annihilation operators of an
/// elementary contraction
/// @param contracted the legs consumed by the previous contractions
std::vector<int> find_positions(const ElementaryContraction &contraction,
                                bool creation, const OperatorLegs &legs,
                                const std::vector<GraphMatrix> &contracted,
                                bool print) {
  if (print) {
    std::cout << "\n  GraphMatrix to position:" << std::endl;
  }
  // Creation operators are laid out with spaces in ascending order, while
  // annihilation operators use descending space order
  auto spaces = contraction.spaces_in_elementary_contraction();
  if (not creation) {
    std::ranges::reverse(spaces);
  }
  std::vector<int> positions;
  for (int v = 0; const auto &graph_matrix : contraction) {
    for (const int s : spaces) {
      const int first = creation ? contracted[v].cre(s) : contracted[v].ann(s);
      const int nlegs = creation ? graph_matrix.cre(s) : graph_matrix.ann(s);
      for (int i = first; i < first + nlegs; ++i) {
        positions.push_back(legs.position(v, s, creation, i));
        if (print) {
          print_leg(v, s, creation, i, positions.back());
        }
      }
    }
    ++v;
  }
  return positions;
}

/// Return the combinatorial factor corresponding to a contraction pattern
scalar_t combinatorial_factor(const OperatorProduct &ops,
                              const CompositeContraction &contractions) {
  scalar_t factor = 1;

  // the operators that are not contracted
  std::vector<GraphMatrix> free_ops;
  for (const auto &op : ops) {
    free_ops.push_back(op.graph_matrix());
  }

  // for each contraction find the combinatorial factor associated to
  // permutations of contracted indices
  for (const auto &contraction : contractions) {
    for (const auto &[free, contracted] :
         std::views::zip(free_ops, contraction)) {
      for (const auto &[nfree, ncontracted] :
           std::views::zip(free.elements(), contracted.elements())) {
        if (ncontracted.first > 0) {
          factor *= binomial(nfree.first, ncontracted.first);
        }
        if (ncontracted.second > 0) {
          factor *= binomial(nfree.second, ncontracted.second);
        }
      }
      free -= contracted;
    }
  }

  // This last factor accounts for permutations of contractions with
  // multiplicity higher than one
  std::map<ElementaryContraction, int> contraction_count;
  for (const auto &contraction : contractions) {
    contraction_count[contraction] += 1;
  }
  for (const int multiplicity : contraction_count | std::views::values) {
    factor /= factorial(multiplicity);
  }
  return factor;
}

} // namespace

Expression WickTheorem::process_contractions(scalar_t factor,
                                             const OperatorProduct &ops) {
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n- Step 3. Processing contractions" << std::endl;
    if (contractions_.empty()) {
      std::cout << "\n  No contractions generated\n" << std::endl;
    }
  }

  Expression result;

  // Use at most one thread per core. Messages are written to std::cout while a
  // contraction is processed, so use only the calling thread when printing
  const std::size_t ncontractions = contractions_.size();
  const std::size_t nworkers =
      std::min<std::size_t>(ncontractions, std::thread::hardware_concurrency());
  if (single_threaded_ or print_ != PrintLevel::None or nworkers < 2) {
    for (auto n = 0uz; n < ncontractions; ++n) {
      const auto [term, c] = process_contraction(factor, ops, n, timers_);
      result.add(term, c);
    }
    return result;
  }

  // Every contraction writes only to its own slot, so that the terms can be
  // added in the same order no matter which worker produced them
  std::vector<std::pair<SymbolicTerm, scalar_t>> terms(ncontractions);

  // Each worker takes the next available contraction until none are left and
  // returns its own timers. The workers must not touch timers_, because
  // std::map::operator[] inserts missing keys
  std::atomic<std::size_t> next_contraction{0};
  auto work = [&] {
    std::map<std::string, double> timers;
    for (std::size_t n = next_contraction++; n < ncontractions;
         n = next_contraction++) {
      terms[n] = process_contraction(factor, ops, n, timers);
    }
    return timers;
  };

  // Launch one future per worker. The first one is deferred, so it runs on the
  // calling thread. The others run on their own threads, but are deferred too
  // if the system cannot create more threads
  std::vector<std::future<std::map<std::string, double>>> futures;
  for (auto worker = 0uz; worker < nworkers; ++worker) {
    const auto policy = worker == 0
                            ? std::launch::deferred
                            : std::launch::async | std::launch::deferred;
    futures.push_back(std::async(policy, work));
  }

  // Wait for all the workers and add up their timers
  for (auto &future : futures) {
    for (const auto &[label, time] : future.get()) {
      timers_[label] += time;
    }
  }

  for (const auto &[term, c] : terms) {
    result.add(term, c);
  }
  return result;
}

std::pair<SymbolicTerm, scalar_t>
WickTheorem::process_contraction(scalar_t factor, const OperatorProduct &ops,
                                 std::size_t n,
                                 std::map<std::string, double> &timers) const {
  CompositeContraction contractions;
  for (const int c : contractions_[n]) {
    contractions.push_back(elementary_contractions_[c]);
  }

  if (prints(PrintLevel::Basic)) {
    std::cout << "\n\n  Contraction: " << n + 1
              << "  Operator rank: " << ops.num_ops() - contractions.num_ops()
              << std::endl;
  }

  timer tc;
  const auto [best_ops, best_contractions, ops_sign] =
      do_canonicalize_graph_
          ? canonicalize_contraction_graph(ops, contractions)
          : std::tuple(ops, canonical_contraction_order(contractions), 1);
  timers["canonicalize_contraction_graph"] += tc.get();

  timer te;
  auto result =
      evaluate_contraction(best_ops, best_contractions, factor * ops_sign);
  timers["evaluate_contraction"] += te.get();

  auto &[term, coefficient] = result;
  const scalar_t initial_coefficient = coefficient;
  coefficient *= term.canonicalize();
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n    term: " << Term(initial_coefficient * coefficient, term)
              << std::endl;
  }
  return result;
}

std::pair<SymbolicTerm, scalar_t>
WickTheorem::evaluate_contraction(const OperatorProduct &ops,
                                  const CompositeContraction &contractions,
                                  scalar_t factor) const {
  // 1. Get the tensors and the second quantized operators corresponding to the
  // uncontracted term
  const bool print_legs = prints(PrintLevel::All);
  OperatorLegs legs = make_legs(ops, print_legs);
  const auto &sqops = legs.sqops;

  // 2. Apply the contractions to the second quantized operators and add new
  // tensors (density matrices, cumulants)

  // The operators are sorted by moving the ones of each contraction to the
  // left. This is the new position of each operator
  std::vector<int> sorted_position(sqops.size(), -1);
  int num_sorted = 0;

  // the sign that results from sorting the operators
  int sign = 1;

  // the legs consumed by the contractions
  std::vector<GraphMatrix> contracted(ops.size());

  // the indices that are equal because of a contraction
  index_map_t pair_contraction_reindex_map;

  // the operators that belong to each contraction (used for printing)
  std::vector<std::vector<bool>> bit_map_vec;

  for (const ElementaryContraction &contraction : contractions) {
    const auto cre =
        find_positions(contraction, true, legs, contracted, print_legs);
    const auto ann =
        find_positions(contraction, false, legs, contracted, print_legs);
    for (const auto &[total, graph_matrix] :
         std::views::zip(contracted, contraction)) {
      total += graph_matrix;
    }

    // creation operators come before annihilation operators
    auto &bit_map = bit_map_vec.emplace_back(sqops.size(), false);
    for (const auto *positions : {&cre, &ann}) {
      for (const int position : *positions) {
        bit_map[position] = true;
        sorted_position[position] = num_sorted++;
      }
    }

    // Occupied and unoccupied contractions act in exactly one space. A
    // contraction may span several spaces only when all of them are general.
    const auto spaces = contraction.spaces_in_elementary_contraction();
    const SpaceType space_type = orbital_subspaces->space_type(spaces.at(0));
    if (spaces.size() > 1 and std::ranges::any_of(spaces, [](int s) {
          return orbital_subspaces->space_type(s) != SpaceType::General;
        })) {
      throw std::runtime_error(
          "WickTheorem::evaluate_contraction: a multi-space contraction "
          "may contain only general spaces");
    }

    // In the contractions of an annihilation operator with a creation operator
    // to its right, the two operators were swapped
    const int swap_sign = orbital_subspaces->is_fermionic(spaces[0]) ? -1 : 1;

    switch (space_type) {
    case SpaceType::Occupied:
      // ________
      // |      |
      // a^+(i) a(j) = delta(i,j)
      // Reindex the annihilator (j) to the creator (i)
      pair_contraction_reindex_map[sqops[ann[0]].index()] =
          sqops[cre[0]].index();
      break;

    case SpaceType::Unoccupied:
      // ______
      // |    |
      // a(i) a^+(j) = delta(i,j)
      // Reindex the creator (j) to the annihilator (i)
      pair_contraction_reindex_map[sqops[cre[0]].index()] =
          sqops[ann[0]].index();
      sign *= swap_sign;
      break;

    case SpaceType::General: {
      // 2k-legged contractions (k >= 1) of k creation and k annihilation
      // operators:
      // _____________
      // |   |   |   |
      // a^+ a   a   a^+
      // The upper indices are those of the creation operators, and the lower
      // indices those of the annihilation operators in the opposite order
      std::vector<Index> upper;
      for (const int position : cre) {
        upper.push_back(sqops[position].index());
      }
      std::vector<Index> lower;
      for (const int position : ann | std::views::reverse) {
        lower.push_back(sqops[position].index());
      }
      std::string label;
      if (cre.size() > 1) {
        label = fmt::format("lambda{}", cre.size());
      } else if (cre[0] < ann[0]) {
        label = "gamma1";
      } else {
        label = "eta1";
        sign *= swap_sign;
      }
      // add the density matrix or cumulant to the list of tensors
      legs.tensors.emplace_back(label, lower, upper,
                                SymmetryType::Antisymmetric);
      break;
    }
    }
  }

  // 3. Sort the uncontracted operators. Creation operators come before
  // annihilation operators, and the spaces are in ascending order
  std::vector<int> uncontracted;
  for (auto i = 0uz; i < sqops.size(); ++i) {
    if (sorted_position[i] == -1) {
      uncontracted.push_back(static_cast<int>(i));
    }
  }
  std::ranges::stable_sort(uncontracted, {}, [&sqops](int i) {
    return std::pair(sqops[i].type(), sqops[i].space());
  });
  for (const int i : uncontracted) {
    sorted_position[i] = num_sorted++;
  }

  if (prints(PrintLevel::Basic)) {
    print_contraction(legs.tensors, bit_map_vec, sqops, sorted_position);
  }
  if (prints(PrintLevel::All)) {
    print_elements(sorted_position, "\n  positions: ");
  }

  // only the permutations of fermionic operators contribute to the sign
  std::vector<int> fermion_positions;
  for (const auto &[sqop, position] : std::views::zip(sqops, sorted_position)) {
    if (sqop.field_type() == FieldType::Fermion) {
      fermion_positions.push_back(position);
    }
  }
  sign *= permutation_sign(fermion_positions);

  // 4. Create the term and find its factor
  SymbolicTerm term;
  for (const auto &tensor : legs.tensors) {
    term.add(tensor);
  }
  for (const int i : uncontracted) {
    term.add(sqops[i]);
  }
  term.reindex(pair_contraction_reindex_map);

  for (const auto &op : ops) {
    factor *= op.factor();
  }
  const scalar_t comb_factor = combinatorial_factor(ops, contractions);

  if (prints(PrintLevel::Summary)) {
    std::cout << fmt::format("  sign =                 {}\n", sign)
              << fmt::format("  factor =               {}\n", factor.repr())
              << fmt::format("  combinatorial factor = {}\n",
                             comb_factor.repr())
              << std::flush;
  }

  return {term, sign * factor * comb_factor};
}
