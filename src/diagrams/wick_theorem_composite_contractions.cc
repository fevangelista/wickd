#include <algorithm>
#include <iostream>
#include <ranges>

#include <fmt/core.h> // for fmt::format

#include "wick_theorem.h"

void WickTheorem::generate_composite_contractions(const OperatorProduct &ops,
                                                  const int minrank,
                                                  const int maxrank) {
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n- Step 2. Generating composite contractions" << std::endl;
  }

  // this vector is used in the backtracking algorithm to hold the list of
  // elementary contractions
  std::vector<int> solution;
  // create a vector that keeps track of the free (uncontracted graph matrices)
  std::vector<GraphMatrix> free_graph_matrix_vec;
  for (const auto &op : ops) {
    free_graph_matrix_vec.push_back(op.graph_matrix());
  }
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n    Contractions found by backtracking:";
    std::cout
        << "\n\n      N   Op. Rank  Elementary      Uncontracted operators";
    std::cout << "\n                    Contractions ";
    std::cout << "\n    "
                 "----------------------------------------------------------";
  }

  // generate all contractions by backtracking
  generate_contractions_backtrack(solution, free_graph_matrix_vec, minrank,
                                  maxrank);
  if (prints(PrintLevel::Summary)) {
    std::cout << "\n\n    Total contractions: " << contractions_.size()
              << std::endl;
  }
}

void WickTheorem::generate_contractions_backtrack(
    std::vector<int> &solution, std::vector<GraphMatrix> &free_graph_matrix_vec,
    const int minrank, const int maxrank) {

  const int free_rank = sum_num_ops(free_graph_matrix_vec);

  // process this contraction
  if (free_rank >= minrank and free_rank <= maxrank) {
    process_contraction(solution, free_graph_matrix_vec, free_rank);
  }

  // Every additional contraction removes operator legs. Once the current
  // solution reaches the minimum requested rank, all of its descendants fall
  // below that rank and cannot contribute.
  if (free_rank <= minrank) {
    return;
  }

  // determine the last elementary contraction used
  const int minc = solution.empty() ? 0 : solution.back();
  const int maxc = elementary_contractions_.size();

  // loop over all potentially viable contractions
  for (int c = minc; c < maxc; c++) {
    const auto &el_contr = elementary_contractions_[c];

    // test if this contraction is valid: check that the number of
    // operators to contract is less than or equal to the number of
    // free (uncontracted) operators
    bool is_valid_contraction = true;
    for (const auto &[free, contracted] :
         std::views::zip(free_graph_matrix_vec, el_contr)) {
      is_valid_contraction = is_valid_contraction and free.contains(contracted);
    }
    if (not is_valid_contraction) {
      continue;
    }

    // add this contraction to the solution
    solution.push_back(c);
    // update the number of uncontracted operators
    for (const auto &[free, contracted] :
         std::views::zip(free_graph_matrix_vec, el_contr)) {
      free -= contracted;
    }

    generate_contractions_backtrack(solution, free_graph_matrix_vec, minrank,
                                    maxrank);

    // remove this contraction from the solution
    solution.pop_back();
    // update the number of uncontracted operators
    for (const auto &[free, contracted] :
         std::views::zip(free_graph_matrix_vec, el_contr)) {
      free += contracted;
    }
  }
}

void WickTheorem::process_contraction(
    const std::vector<int> &solution,
    const std::vector<GraphMatrix> &free_graph_matrix_vec,
    const int free_rank) {
  contractions_.push_back(solution);
  if (prints(PrintLevel::Summary)) {
    GraphMatrix free_ops;
    for (const auto &free_graph_matrix : free_graph_matrix_vec) {
      free_ops += free_graph_matrix;
    }
    std::cout << fmt::format("\n  {:5d}    {:3d}    ", contractions_.size(),
                             free_rank);
    for (int c : solution) {
      std::cout << fmt::format(" {:3d}", c);
    }
    const int k = solution.size();
    std::cout << std::string(std::max(24 - 4 * k, 2), ' ') << free_ops;
  }
}
