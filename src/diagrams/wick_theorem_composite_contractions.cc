#include <algorithm>
#include <iostream>
#include <ranges>

#include <fmt/core.h>

#include "wick_theorem.h"

void WickTheorem::generate_composite_contractions(const OperatorProduct &ops,
                                                  int minrank, int maxrank) {
  if (prints(PrintLevel::Summary)) {
    std::cout
        << "\n- Step 2. Generating composite contractions\n"
        << "\n    Contractions found by backtracking:"
        << "\n\n      N   Op. Rank  Elementary      Uncontracted operators"
        << "\n                    Contractions "
        << "\n    "
           "----------------------------------------------------------";
  }

  // generate all contractions by backtracking
  std::vector<int> solution;
  std::vector<GraphMatrix> free_ops;
  for (const auto &op : ops) {
    free_ops.push_back(op.graph_matrix());
  }
  generate_contractions_backtrack(solution, free_ops, minrank, maxrank);

  if (prints(PrintLevel::Summary)) {
    std::cout << "\n\n    Total contractions: " << contractions_.size()
              << std::endl;
  }
}

void WickTheorem::generate_contractions_backtrack(
    std::vector<int> &solution, std::vector<GraphMatrix> &free_ops, int minrank,
    int maxrank) {
  const int free_rank = sum_num_ops(free_ops);
  if (free_rank >= minrank and free_rank <= maxrank) {
    add_contraction(solution, free_ops, free_rank);
  }

  // Every additional contraction removes operator legs. Once the current
  // solution reaches the minimum requested rank, all of its descendants fall
  // below that rank and cannot contribute.
  if (free_rank <= minrank) {
    return;
  }

  // The elementary contractions of a solution are sorted, so that each solution
  // is generated only once. The same contraction can appear more than once
  const auto first = solution.empty() ? 0uz : solution.back();
  for (auto c = first; c < elementary_contractions_.size(); ++c) {
    const auto &contraction = elementary_contractions_[c];

    // skip this contraction if there are not enough uncontracted operators
    bool is_valid = true;
    for (const auto &[free, contracted] :
         std::views::zip(free_ops, contraction)) {
      is_valid = is_valid and free.contains(contracted);
    }
    if (not is_valid) {
      continue;
    }

    // add this contraction, find all the solutions that contain it, and then
    // remove it
    solution.push_back(static_cast<int>(c));
    for (const auto &[free, contracted] :
         std::views::zip(free_ops, contraction)) {
      free -= contracted;
    }
    generate_contractions_backtrack(solution, free_ops, minrank, maxrank);
    for (const auto &[free, contracted] :
         std::views::zip(free_ops, contraction)) {
      free += contracted;
    }
    solution.pop_back();
  }
}

void WickTheorem::add_contraction(const std::vector<int> &solution,
                                  const std::vector<GraphMatrix> &free_ops,
                                  int free_rank) {
  contractions_.push_back(solution);
  if (prints(PrintLevel::Summary)) {
    std::cout << fmt::format("\n  {:5d}    {:3d}    ", contractions_.size(),
                             free_rank);
    for (int c : solution) {
      std::cout << fmt::format(" {:3d}", c);
    }
    // align the last column
    const int nspaces = 24 - 4 * static_cast<int>(solution.size());
    GraphMatrix sum_free_ops;
    for (const auto &free : free_ops) {
      sum_free_ops += free;
    }
    std::cout << std::string(std::max(nspaces, 2), ' ') << sum_free_ops;
  }
}
