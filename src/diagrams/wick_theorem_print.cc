#include <algorithm>
#include <iomanip>
#include <iostream>
#include <map>

#include <fmt/core.h>

#include "wick_theorem_print.h"

void print_contraction_graph(const OperatorProduct &ops,
                             const CompositeContraction &contractions,
                             const std::vector<int> &ops_perm,
                             const std::vector<int> &contr_perm) {
  for (int c : contr_perm) {
    std::vector<GraphMatrix> permuted_contr;
    for (int o : ops_perm) {
      permuted_contr.push_back(contractions[c][o]);
    }
    std::cout << "\n" << to_string(permuted_contr) << std::endl;
  }
  std::cout << std::endl;

  std::vector<GraphMatrix> permuted_ops;
  for (int o : ops_perm) {
    permuted_ops.push_back(ops[o].graph_matrix());
  }
  std::cout << to_string(permuted_ops) << std::endl;
  for (int o : ops_perm) {
    std::cout << std::setw(2) << ops[o].label() << "    ";
  }
  std::cout << std::endl;
}

void print_leg(int v, int s, bool creation, int i, std::size_t position) {
  std::cout << fmt::format(
                   "key[graph_matrix = {}, space = {}, creation = {:d}, num = "
                   "{}] -> {}",
                   v, s, creation, i, position)
            << std::endl;
}

void print_contraction(const std::vector<Tensor> &tensors,
                       const std::vector<std::vector<bool>> &bit_map_vec,
                       const std::vector<SQOperator> &sqops,
                       const std::vector<int> &sign_order) {
  // 1. Draw the contraction legs
  for (const auto &bit_map : bit_map_vec) {
    const int first = static_cast<int>(
        std::distance(bit_map.begin(), std::ranges::find(bit_map, true)));
    const int last = static_cast<int>(std::distance(
        std::find(bit_map.rbegin(), bit_map.rend(), true), bit_map.rend()));
    std::cout << "          ";
    for (int k = 0; k < first; ++k) {
      std::cout << "   ";
    }
    std::cout << " ┌─";
    for (int k = first + 1; k < last - 1; ++k) {
      std::cout << (bit_map[k] ? "─┬─" : "───");
    }
    std::cout << "─┐ " << std::endl;
  }

  // 2. Show the type of operator (+ = creation, - = annihilation)
  std::cout << "  type    ";
  for (const auto &sqop : sqops) {
    std::cout << (sqop.is_creation() ? " + " : " - ");
  }
  std::cout << std::endl;

  // 3. Show the operator index
  std::cout << "  indices ";
  for (const auto &sqop : sqops) {
    std::cout << fmt::format("{:3s}", sqop.index().str());
  }
  std::cout << std::endl;

  // 4. Show the permutation of the operators
  std::cout << "  order  ";
  for (int order : sign_order) {
    std::cout << fmt::format("{:3d}", order);
  }
  std::cout << "\n" << std::endl;

  // 5. Show the indices of the tensors involved
  std::map<Index, int> index_map;
  for (int k = 0; const auto &sqop : sqops) {
    index_map[sqop.index()] = k++;
  }
  for (const auto &tensor : tensors) {
    std::vector<std::string_view> symbols(index_map.size(), "───");
    for (const auto &idx : tensor.upper()) {
      symbols[index_map[idx]] = "─┸─";
    }
    for (const auto &idx : tensor.lower()) {
      symbols[index_map[idx]] = "─┰─";
    }
    std::cout << "          ";
    for (const auto symbol : symbols) {
      std::cout << symbol;
    }
    std::cout << "── " << tensor.str() << std::endl;
  }
  std::cout << std::endl;
}
