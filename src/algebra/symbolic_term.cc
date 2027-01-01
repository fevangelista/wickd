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
  result.normal_ordered_ = normal_ordered_;
  result.operators_ = operators_.adjoint();
  for (const auto &tensor : tensors_) {
    result.add(tensor.adjoint());
  }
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
  sort_tensors_by_connectivity();
  relabel_indices();

  int sign = 1;
  for (auto &tensor : tensors_) {
    sign *= tensor.canonicalize();
  }
  // do not sort the operators if this changes the value of the product
  if (normal_ordered_ or can_reorder_operators()) {
    sign *= canonicalize_sqops(operators_);
  }
  return sign;
}

void SymbolicTerm::sort_tensors_by_connectivity() {
  // The properties used to sort the tensors, from the most to the least
  // important. The last one depends on the names of the indices, so it is used
  // only if all the others are equal
  struct Score {
    std::string label;
    int rank;
    std::vector<int> num_lower;
    std::vector<int> num_upper;
    connectivity_t lower_connectivity;
    connectivity_t upper_connectivity;
    Tensor tensor;
    auto operator<=>(const Score &) const = default;
  };

  std::vector<Score> scores;
  for (const auto &tensor : tensors_) {
    scores.push_back({.label = tensor.label(),
                      .rank = tensor.rank(),
                      .num_lower = num_indices_per_space(tensor.lower()),
                      .num_upper = num_indices_per_space(tensor.upper()),
                      .lower_connectivity = tensor_connectivity(tensor, false),
                      .upper_connectivity = tensor_connectivity(tensor, true),
                      .tensor = tensor});
  }
  std::ranges::sort(scores);

  tensors_.clear();
  for (auto &score : scores) {
    tensors_.push_back(std::move(score.tensor));
  }
}

SymbolicTerm::connectivity_t
SymbolicTerm::tensor_connectivity(const Tensor &t, bool upper) const {
  connectivity_t result;
  auto indices = upper ? t.upper() : t.lower();
  std::ranges::sort(indices);
  for (const auto &tensor : tensors_) {
    if (t == tensor) {
      continue;
    }
    auto other_indices = upper ? tensor.lower() : tensor.upper();
    std::ranges::sort(other_indices);

    std::vector<Index> common_indices;
    std::ranges::set_intersection(indices, other_indices,
                                  std::back_inserter(common_indices));
    result.emplace_back(tensor.label(), num_indices_per_space(common_indices));
  }
  std::ranges::sort(result);
  return result;
}

void SymbolicTerm::relabel_indices() {
  // The number of indices assigned in each space. The indices shared with an
  // operator are numbered from zero, and the others start after them
  std::vector<int> sqop_index_count(orbital_subspaces->num_spaces(), 0);
  std::vector<int> tens_index_count(orbital_subspaces->num_spaces(), 0);

  // a. Find the indices of the operators. An index that is not on any tensor is
  // not relabeled, so the new indices must be different from it
  std::vector<Index> operator_indices;
  std::vector<Index> fixed_indices;
  for (const auto &sqop : operators_) {
    orbital_subspaces->check_space(sqop.space());
    tens_index_count[sqop.space()] += 1;
    operator_indices.push_back(sqop.index());
    if (std::ranges::none_of(tensors_, [&sqop](const Tensor &tensor) {
          return contains(tensor.lower(), sqop.index()) or
                 contains(tensor.upper(), sqop.index());
        })) {
      fixed_indices.push_back(sqop.index());
    }
  }

  // b. Assign indices to tensors and operators
  index_map_t index_map;
  auto relabel = [&](const Index &index) {
    if (index_map.contains(index)) {
      return;
    }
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
  reindex(index_map);
}

bool SymbolicTerm::can_reorder_operators() const {
  // This is not possible if an annihilation operator precedes a creation
  // operator that acts on the same space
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
    const auto product =
        join(operators_ | std::views::transform(&SQOperator::str), " ");
    str_vec.push_back(normal_ordered_ ? fmt::format("{{ {} }}", product)
                                      : product);
  }
  return join(str_vec, " ");
}

std::string SymbolicTerm::latex() const {
  std::vector<std::string> str_vec;
  for (const Tensor &tensor : tensors_) {
    str_vec.push_back(tensor.latex());
  }
  if (nops()) {
    std::string product;
    // operators with different symbols cannot be combined
    const auto symbol = operators_[0].op_symbol();
    if (is_creation_then_annihilation() and
        std::ranges::all_of(operators_, [symbol](const SQOperator &op) {
          return op.op_symbol() == symbol;
        })) {
      std::vector<std::string> creation;
      std::vector<std::string> annihilation;
      for (const auto &op : operators_) {
        (op.is_creation() ? creation : annihilation)
            .push_back(op.index().latex());
      }
      // reverse the order of the annihilation operators
      product =
          fmt::format("\\hat{{{}}}^{{{}}}_{{{}}}", symbol, join(creation, " "),
                      join(annihilation | std::views::reverse, " "));
    } else {
      product =
          join(operators_ | std::views::transform(&SQOperator::latex), " ");
    }
    str_vec.push_back(normal_ordered_ ? fmt::format("\\{{ {} \\}}", product)
                                      : product);
  }
  return join(str_vec, " ");
}

std::ostream &operator<<(std::ostream &os, const SymbolicTerm &term) {
  return os << term.str();
}
