#include <algorithm>
#include <atomic>
#include <future>
#include <iostream>
#include <map>
#include <stdexcept>
#include <thread>

#include "helpers/combinatorics.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"
#include "helpers/timer.hpp"

#include <fmt/core.h> // for fmt::format

#include "wick_theorem.h"
#include "wick_theorem_helpers.h"

Expression WickTheorem::process_contractions(scalar_t factor,
                                             const OperatorProduct &ops) {
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n- Step 3. Processing contractions" << std::endl;
  }

  const std::size_t ncontractions = contractions_.size();

  // Use at most one thread per core. Messages are written to std::cout while a
  // contraction is processed, so use only the calling thread when printing
  const std::size_t max_workers =
      single_threaded_ or print_ != PrintLevel::None
          ? 1
          : std::max(1u, std::thread::hardware_concurrency());
  const std::size_t nworkers = std::min(ncontractions, max_workers);

  // Every contraction writes only to its own slot, so that the results can be
  // combined in the same order no matter which worker produced them
  std::vector<std::pair<SymbolicTerm, scalar_t>> results(ncontractions);

  // Each worker takes the next available contraction until none are left and
  // returns its own timers. The workers must not touch timers_, because
  // std::map::operator[] inserts missing keys
  std::atomic<std::size_t> next_contraction{0};
  auto work = [&] {
    std::map<std::string, double> timers;
    for (std::size_t i = next_contraction++; i < ncontractions;
         i = next_contraction++) {
      results[i] = process_single_contraction(ops, i, factor, timers);
    }
    return timers;
  };

  // Launch one future per worker. The first one is deferred, so it runs on the
  // calling thread. The others run on their own threads, but are deferred too
  // if the system cannot create more threads
  std::vector<std::future<std::map<std::string, double>>> futures;
  for (std::size_t worker = 0; worker < nworkers; ++worker) {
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

  // Combine the results into a single Expression
  Expression result;
  for (const auto &contraction_result : results) {
    result += contraction_result;
  }

  // Check if any contractions were processed
  if (ncontractions == 0 and prints(PrintLevel::Summary)) {
    std::cout << "\n  No contractions generated\n" << std::endl;
  }

  return result;
}

std::pair<SymbolicTerm, scalar_t> WickTheorem::process_single_contraction(
    const OperatorProduct &ops, std::size_t n, scalar_t factor,
    std::map<std::string, double> &timers) const {
  CompositeContraction contraction;
  for (int c : contractions_[n]) {
    contraction.push_back(elementary_contractions_[c]);
  }

  if (prints(PrintLevel::Basic)) {
    std::cout << "\n\n  Contraction: " << n + 1
              << "  Operator rank: " << ops.num_ops() - contraction.num_ops()
              << std::endl;
  }

  timer tc;
  const auto [best_ops, best_contractions, sign] =
      do_canonicalize_graph_
          ? canonicalize_contraction_graph(ops, contraction)
          : std::make_tuple(ops, canonical_contraction_order(contraction), 1);
  timers["canonicalize_contraction_graph"] += tc.get();

  timer te;
  std::pair<SymbolicTerm, scalar_t> term_factor =
      evaluate_contraction(best_ops, best_contractions, factor * sign);
  timers["evaluate_contraction"] += te.get();

  term_factor.second *= term_factor.first.canonicalize();

  if (prints(PrintLevel::Summary)) {
    std::cout << "\n    term: " << Term(term_factor.second, term_factor.first)
              << std::endl;
  }
  return term_factor;
}

std::pair<SymbolicTerm, scalar_t>
WickTheorem::evaluate_contraction(const OperatorProduct &ops,
                                  const CompositeContraction &contractions,
                                  scalar_t factor) const {
  // 1. Get the Tensor objects and SQOperator vector corresponding to the
  // uncontracted term
  auto [tensors, sqops, op_legs] = contraction_tensors_sqops(ops);

  // 2. Apply the contractions to the second quantized operators and add new
  // tensors (density matrices, cumulants)

  // counts of how many second quantized operators are not contracted
  std::vector<GraphMatrix> ops_offset(ops.size());

  // a counter to keep track of the positions assigned to operators
  int sorted_position = 0;

  // a sign factor that keeps into account a negative sign introduced by
  // sorting the operators in a unoccupied-unoccupied contraction
  int unoccupied_sign = 1;

  index_map_t pair_contraction_reindex_map;

  // vector to store the order of operators
  std::vector<int> sign_order(sqops.size(), -1);
  std::vector<std::vector<bool>> bit_map_vec;

  // Loop over elementary contractions
  for (const ElementaryContraction &contraction : contractions) {
    // a bit array to keep track of which operators are contracted
    std::vector<bool> bit_map(sqops.size(), false);

    // Find the rank and spaces of this contraction
    int rank = contraction.num_ops();
    const auto spaces = contraction.spaces_in_elementary_contraction();
    if (spaces.empty()) {
      throw std::runtime_error(
          "WickTheorem::evaluate_contraction: empty elementary contraction");
    }

    // find the position of the creation operators
    std::vector<int> pos_cre_sqops =
        elements_vec_to_pos(contraction, ops_offset, op_legs, true);
    // find the position of the annihilation operators
    std::vector<int> pos_ann_sqops =
        elements_vec_to_pos(contraction, ops_offset, op_legs, false);

    if (static_cast<int>(pos_cre_sqops.size() + pos_ann_sqops.size()) != rank) {
      throw std::runtime_error(
          "WickTheorem::evaluate_contraction: mapped operator count does not "
          "match the elementary contraction rank");
    }

    // mark the creation operators contracted and their order
    for (int c : pos_cre_sqops) {
      bit_map[c] = true;
      sign_order[c] = sorted_position;
      sorted_position += 1;
    }
    // mark the annihilation operators contracted and their order
    for (int a : pos_ann_sqops) {
      bit_map[a] = true;
      sign_order[a] = sorted_position;
      sorted_position += 1;
    }

    // Occupied and unoccupied contractions act in exactly one space. A
    // contraction may span several spaces only when all of them are general.
    SpaceType dmstruc = orbital_subspaces->space_type(spaces[0]);
    if (spaces.size() > 1) {
      const bool all_general = std::ranges::all_of(spaces, [](int s) {
        return orbital_subspaces->space_type(s) == SpaceType::General;
      });
      if (not all_general) {
        throw std::runtime_error(
            "WickTheorem::evaluate_contraction: a multi-space contraction "
            "may contain only general spaces");
      }
      dmstruc = SpaceType::General;
    }

    // The sign of a swap of two operators of this contraction
    const int exchange_sign =
        orbital_subspaces->is_fermionic(spaces[0]) ? -1 : 1;

    // Pairwise contractions creation-annihilation:
    // ________
    // |      |
    // a^+(i) a(j) = delta(i,j)

    if (dmstruc == SpaceType::Occupied) {
      // Reindex the annihilator (j) to the creator (i)
      Index cre_index = sqops[pos_cre_sqops[0]].index();
      Index ann_index = sqops[pos_ann_sqops[0]].index();
      pair_contraction_reindex_map[ann_index] = cre_index;
    }

    // Pairwise contractions creation-annihilation:
    // ______
    // |    |
    // a(i) a^+(j) = delta(i,j)

    if (dmstruc == SpaceType::Unoccupied) {
      // Reindex the creator (j) to the annihilator (i)
      Index cre_index = sqops[pos_cre_sqops[0]].index();
      Index ann_index = sqops[pos_ann_sqops[0]].index();
      pair_contraction_reindex_map[cre_index] = ann_index;
      // this factor is to compensate for the fact that we order operators in a
      // canonical form in which creation operators are to the left of
      // annihilation operators
      unoccupied_sign *= exchange_sign;
    }

    // 2k-legged contractions (k >= 2) of k creation and k annihilation
    // operators:
    // _____________
    // |   |   |   |
    // a^+ a   a   a^+

    if (dmstruc == SpaceType::General) {
      std::vector<Index> lower;
      std::vector<Index> upper;
      // collect indices of creation operators for the upper indices
      for (int c : pos_cre_sqops) {
        upper.push_back(sqops[c].index());
      }
      // collect indices of annihilation operators for the lower indices
      for (int a : pos_ann_sqops) {
        lower.push_back(sqops[a].index());
      }
      // reverse the lower indices
      std::ranges::reverse(lower);
      // prepare the label
      std::string label;
      if (rank == 2) {
        if (pos_cre_sqops[0] < pos_ann_sqops[0]) {
          label = "gamma1";
        } else {
          label = "eta1";
          // this factor is to compensate for the fact that we order operators
          // in a canonical form in which creation operators are to the left of
          // annihilation operators
          unoccupied_sign *= exchange_sign;
        }
      } else {
        label = "lambda" + std::to_string(rank / 2);
      }
      // add the cumulant to the list of tensors
      tensors.push_back(
          Tensor(label, lower, upper, SymmetryType::Antisymmetric));
    }
    bit_map_vec.push_back(bit_map);
  }

  // assign an order to the uncontracted operators
  // creation operators come before annihilation operators
  std::vector<SQOperator> uncontracted_sqops;
  for (SQOperatorType type :
       {SQOperatorType::Creation, SQOperatorType::Annihilation}) {
    for (int s = 0; s < orbital_subspaces->num_spaces(); s++) {
      for (std::size_t i = 0; i < sqops.size(); i++) {
        if ((sign_order[i] == -1) and (sqops[i].index().space() == s) and
            (sqops[i].type() == type)) {
          sign_order[i] = sorted_position;
          sorted_position += 1;
          uncontracted_sqops.push_back(sqops[i]);
        }
      }
    }
  }

  if (prints(PrintLevel::Basic)) {
    print_contraction(tensors, bit_map_vec, sqops, sign_order);
  }

  // only the permutations of fermionic operators contribute to the sign
  std::vector<int> fermionic_sign_order;
  for (std::size_t i = 0; i < sqops.size(); i++) {
    if (sqops[i].field_type() == FieldType::Fermion) {
      fermionic_sign_order.push_back(sign_order[i]);
    }
  }
  int sign = unoccupied_sign * permutation_sign(fermionic_sign_order);

  if (prints(PrintLevel::All)) {
    print_elements(sign_order, "\n  positions: ");
  }

  // find the combinatorial factor associated with this contraction
  scalar_t comb_factor = combinatorial_factor(ops, contractions);

  SymbolicTerm term;

  for (const auto &tensor : tensors) {
    term.add(tensor);
  }
  term.add(uncontracted_sqops);
  for (const auto &op : ops) {
    factor *= op.factor();
  }

  term.reindex(pair_contraction_reindex_map);

  if (prints(PrintLevel::Summary)) {
    std::cout << "  sign =                 " << sign << std::endl;
    std::cout << "  factor =               " << factor.repr() << std::endl;
    std::cout << "  combinatorial factor = " << comb_factor.repr() << std::endl;
  }

  return {term, sign * factor * comb_factor};
}

std::tuple<std::vector<Tensor>, std::vector<SQOperator>,
           std::vector<WickTheorem::OpLegs>>
WickTheorem::contraction_tensors_sqops(const OperatorProduct &ops) const {

  std::vector<SQOperator> sqops;
  std::vector<Tensor> tensors;
  std::vector<OpLegs> op_legs(ops.size());

  std::vector<int> index_count(orbital_subspaces->num_spaces(), 0);

  // Loop over all operators
  int n = 0;
  for (int o = 0; const auto &op : ops) {
    // Loop over creation operators (lower indices)
    std::vector<Index> lower;
    for (int s = 0; s < orbital_subspaces->num_spaces(); s++) {
      op_legs[o].cre[s] = {n, n + op.cre(s)};
      for (int c = 0; c < op.cre(s); c++) {
        Index idx(s, index_count[s]++); // get next available index
        sqops.push_back(SQOperator(SQOperatorType::Creation, idx));
        lower.push_back(idx);
        if (prints(PrintLevel::All)) {
          print_key(o, s, true, c, n);
        }
        n += 1;
      }
    }

    // Loop over annihilation operators (upper indices)
    // the annihilation operators are layed out in a reversed order (hence the
    // need to reverse the upper indices of the tensor, see below)
    std::vector<Index> upper;
    for (int s = orbital_subspaces->num_spaces() - 1; s >= 0; s--) {
      op_legs[o].ann[s] = {n, n + op.ann(s)};
      for (int a = op.ann(s) - 1; a >= 0; a--) {
        Index idx(s, index_count[s]++); // get next available index
        sqops.push_back(SQOperator(SQOperatorType::Annihilation, idx));
        upper.push_back(idx);
        if (prints(PrintLevel::All)) {
          print_key(o, s, false, a, n);
        }
        n += 1;
      }
    }

    // reverse the order of the upper indices
    std::ranges::reverse(upper);
    tensors.push_back(
        Tensor(op.label(), lower, upper, SymmetryType::Antisymmetric));
    o += 1;
  }
  return {tensors, sqops, op_legs};
}

std::vector<int>
WickTheorem::elements_vec_to_pos(const ElementaryContraction &elements_vec,
                                 std::vector<GraphMatrix> &ops_offset,
                                 const std::vector<OpLegs> &op_legs,
                                 bool creation) const {

  std::vector<int> result;

  const auto spaces = elements_vec.spaces_in_elementary_contraction();

  if (prints(PrintLevel::All)) {
    std::cout << "\n  GraphMatrix to position:" << std::endl;
  }

  // Loop over all graph matrices. Creation operators are laid out with spaces
  // in ascending order, while annihilation operators use descending space
  // order. This is the same ordering used by contraction_tensors_sqops.
  for (int v = 0; const auto &graph_matrix : elements_vec) {
    for (int p = 0; p < static_cast<int>(spaces.size()); ++p) {
      const int space_pos =
          creation ? p : static_cast<int>(spaces.size()) - p - 1;
      const int s = spaces[space_pos];
      const int nops = creation ? graph_matrix.cre(s) : graph_matrix.ann(s);

      // Assign the explicit operator positions for this block and space. The
      // offset records legs already consumed by earlier contractions.
      const int ops_off =
          creation ? ops_offset[v].cre(s) : ops_offset[v].ann(s);
      const auto [begin, end] =
          creation ? op_legs[v].cre[s] : op_legs[v].ann[s];
      if (ops_off + nops > end - begin) {
        throw std::runtime_error(
            "WickTheorem::elements_vec_to_pos: operator position not found");
      }
      for (int i = ops_off; i < ops_off + nops; i++) {
        const int sqop_pos = creation ? begin + i : end - 1 - i;
        result.push_back(sqop_pos);
        if (prints(PrintLevel::All)) {
          print_key(v, s, creation, i, sqop_pos);
        }
      }

      // Update the offset independently for every operator and space.
      if (creation) {
        ops_offset[v].set_cre(s, ops_off + nops);
      } else {
        ops_offset[v].set_ann(s, ops_off + nops);
      }
    }
    v += 1;
  }
  return result;
}

scalar_t WickTheorem::combinatorial_factor(
    const OperatorProduct &ops,
    const CompositeContraction &contractions) const {

  scalar_t factor = 1;

  // stores the offset for each uncontracted operator
  std::vector<GraphMatrix> free_graph_matrix;
  for (const auto &op : ops) {
    free_graph_matrix.push_back(op.graph_matrix());
  }

  // for each contraction find the combinatorial factor associated to
  // permutations of contracted indices
  for (const auto &contraction : contractions) {
    for (std::size_t v = 0; v < contraction.size(); v++) {
      const auto &graph_matrix = contraction[v];
      for (int s = 0; s < orbital_subspaces->num_spaces(); s++) {
        const auto &[kcre, kann] = graph_matrix.elements()[s];
        const auto &[ncre, nann] = free_graph_matrix[v].elements()[s];
        factor *= binomial(ncre, kcre);
        factor *= binomial(nann, kann);
      }
      free_graph_matrix[v] -= graph_matrix;
    }
  }

  // This last factor accounts for permutations of contractions with
  // multiplicity higher than one
  std::map<ElementaryContraction, int> contraction_count;
  for (const auto &contraction : contractions) {
    contraction_count[contraction] += 1;
  }
  for (const auto &kv : contraction_count) {
    factor /= factorial(kv.second);
  }
  return factor;
}
