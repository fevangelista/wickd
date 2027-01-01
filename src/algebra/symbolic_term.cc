#include <algorithm>
#include <iterator>
#include <ranges>
#include <stdexcept>

#include <fmt/core.h>

#include "helpers/helpers.h"
#include "helpers/orbital_space.h"
#include "symbolic_term.h"

bool SymbolicTerm::is_vacuum_normal_ordered() const {
  return std::ranges::is_sorted(operators_);
}

bool SymbolicTerm::is_creation_then_annihilation() const {
  return std::ranges::is_partitioned(operators_, &SQOperator::is_creation);
}

SymbolicTerm SymbolicTerm::adjoint() const {
  SymbolicTerm result;
  result.set_normal_ordered(normal_ordered_);
  for (const auto &tensor : tensors_) {
    result.add(tensor.adjoint());
  }
  result.add(operators_.adjoint().vec());
  return result;
}

SymbolicTerm &SymbolicTerm::operator*=(const SymbolicTerm &rhs) {
  if (normal_ordered_ or rhs.normal_ordered_) {
    throw std::runtime_error("Multiplication of symbolic terms that are normal "
                             "ordered is not (yet) implemented.");
  }
  operators_ *= rhs.operators_;
  tensors_.insert(tensors_.end(), rhs.tensors_.begin(), rhs.tensors_.end());
  return *this;
}

SymbolicTerm operator*(SymbolicTerm lhs, const SymbolicTerm &rhs) {
  lhs *= rhs;
  return lhs;
}

void SymbolicTerm::reindex(const index_map_t &idx_map) {
  for (auto &t : tensors_) {
    t.reindex(idx_map);
  }
  for (auto &op : operators_) {
    op.reindex(idx_map);
  }
}

void SymbolicTerm::sort_tensors() { std::ranges::sort(tensors_); }

int SymbolicTerm::canonicalize() {
  int sign = 1;

  // 1. Sort the tensors according to a score function
  sort_tensors_by_score();

  // 2. Relabel indices of tensors and operators
  relabel_indices();

  // 3. Sort tensor indices according to canonical form
  for (auto &tensor : tensors_) {
    sign *= tensor.canonicalize();
  }

  // 4. Sort operators according to canonical form, unless this changes the
  // value of the product
  if (normal_ordered_ or can_reorder()) {
    sign *= canonicalize_sqops(operators_);
  }

  return sign;
}

void SymbolicTerm::sort_tensors_by_score() {
  struct Score {
    // a) label
    std::string label;
    // b) rank
    int rank;
    // c) number of indices per space
    std::vector<int> num_low;
    std::vector<int> num_upp;
    // d) connectivity of lower indices
    connectivity_t lower_conn;
    // d) connectivity of upper indices
    connectivity_t upper_conn;
    Tensor tensor;
    auto operator<=>(const Score &) const = default;
  };

  std::vector<Score> scores;
  for (const auto &tensor : tensors_) {
    // e) store the score
    scores.push_back({.label = tensor.label(),
                      .rank = tensor.rank(),
                      .num_low = num_indices_per_space(tensor.lower()),
                      .num_upp = num_indices_per_space(tensor.upper()),
                      .lower_conn = tensor_connectivity(tensor, false),
                      .upper_conn = tensor_connectivity(tensor, true),
                      .tensor = tensor});
  }

  // sort and rearrange tensors
  std::ranges::sort(scores);
  tensors_.clear();
  for (auto &score : scores) {
    tensors_.push_back(std::move(score.tensor));
  }
}

void SymbolicTerm::relabel_indices() {
  // vector to keep track of how many indices in each space
  std::vector<int> sqop_index_count(orbital_subspaces->num_spaces(), 0);
  // vector to keep track of how many indices in each space
  std::vector<int> tens_index_count(orbital_subspaces->num_spaces(), 0);
  index_map_t index_map;
  std::vector<Index> operator_indices;

  // a. Find the indices of the operators. An index that is not on any tensor is
  // not relabeled, so the new indices must be different from it
  std::vector<Index> fixed_indices;
  for (const auto &sqop : operators_) {
    orbital_subspaces->check_space(sqop.space());
    tens_index_count[sqop.space()] += 1;
    operator_indices.push_back(sqop.index());
    const bool is_on_tensor =
        std::ranges::any_of(tensors_, [&sqop](const Tensor &tensor) {
          return contains(tensor.lower(), sqop.index()) or
                 contains(tensor.upper(), sqop.index());
        });
    if (not is_on_tensor) {
      fixed_indices.push_back(sqop.index());
    }
  }

  // b. Assign indices to tensors and operators
  auto relabel = [&](const Index &index) {
    if (index_map.contains(index)) {
      return;
    }
    // is this index shared with an operator?
    auto &index_count =
        contains(operator_indices, index) ? sqop_index_count : tens_index_count;
    const int s = index.space();
    Index new_index(s, index_count[s]++);
    while (contains(fixed_indices, new_index)) {
      new_index = Index(s, index_count[s]++);
    }
    index_map[index] = new_index;
  };
  for (const auto &tensor : tensors_) {
    std::ranges::for_each(tensor.lower(), relabel);
    std::ranges::for_each(tensor.upper(), relabel);
  }
  // reindex the tensor
  reindex(index_map);
}

bool SymbolicTerm::can_reorder() const {
  std::vector<bool> has_annihilation(orbital_subspaces->num_spaces(), false);
  for (const auto &op : operators_) {
    if (not op.is_creation()) {
      has_annihilation[op.space()] = true;
    } else if (has_annihilation[op.space()]) {
      return false;
    }
  }
  return true;
}

std::string SymbolicTerm::str() const {
  std::vector<std::string> str_vec;
  for (const Tensor &tensor : tensors_) {
    str_vec.push_back(tensor.str());
  }
  if (nops()) {
    if (normal_ordered())
      str_vec.push_back("{");
    for (const auto &op : operators_) {
      str_vec.push_back(op.str());
    }
    if (normal_ordered())
      str_vec.push_back("}");
  }

  return (join(str_vec, " "));
}

std::string SymbolicTerm::latex() const {
  std::vector<std::string> str_vec;
  for (const Tensor &tensor : tensors_) {
    str_vec.push_back(tensor.latex());
  }
  if (nops()) {
    if (normal_ordered())
      str_vec.push_back("\\{");
    // operators with different symbols cannot be combined
    const auto symbol = operators_[0].op_symbol();
    const bool has_one_symbol =
        std::ranges::all_of(operators_, [symbol](const SQOperator &op) {
          return op.op_symbol() == symbol;
        });
    if (is_creation_then_annihilation() and has_one_symbol) {
      std::vector<std::string> str_vec_cre;
      std::vector<std::string> str_vec_ann;
      for (const auto &op : operators_) {
        if (op.is_creation()) {
          str_vec_cre.push_back(op.index().latex());
        } else {
          str_vec_ann.push_back(op.index().latex());
        }
      }
      // reverse the order of the annihilation operators
      std::ranges::reverse(str_vec_ann);
      str_vec.push_back(fmt::format("\\hat{{{}}}^{{{}}}_{{{}}}", symbol,
                                    join(str_vec_cre, " "),
                                    join(str_vec_ann, " ")));
    } else {
      for (const auto &op : operators_) {
        str_vec.push_back(op.latex());
      }
    }
    if (normal_ordered())
      str_vec.push_back("\\}");
  }
  return (join(str_vec, " "));
}

std::ostream &operator<<(std::ostream &os, const SymbolicTerm &term) {
  os << term.str();
  return os;
}

SymbolicTerm::connectivity_t
SymbolicTerm::tensor_connectivity(const Tensor &t, bool upper) const {
  connectivity_t result;
  auto indices = upper ? t.upper() : t.lower();
  std::ranges::sort(indices);
  for (const auto &tensor : tensors_) {
    if (not(t == tensor)) {

      std::vector<Index> indices2 = upper ? tensor.lower() : tensor.upper();
      std::ranges::sort(indices2);

      std::vector<Index> common_lower_indices;
      std::ranges::set_intersection(indices, indices2,
                                    std::back_inserter(common_lower_indices));

      result.emplace_back(tensor.label(),
                          num_indices_per_space(common_lower_indices));
    }
  }
  std::ranges::sort(result);
  return result;
}
