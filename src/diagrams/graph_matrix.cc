#include <algorithm>
#include <stdexcept>

#include <fmt/core.h>

#include "graph_matrix.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"

GraphMatrix::GraphMatrix(const std::vector<int> &cre,
                         const std::vector<int> &ann) {
  const std::size_t num_spaces = orbital_subspaces->num_spaces();
  if (cre.size() != num_spaces or ann.size() != num_spaces) {
    throw std::runtime_error(fmt::format(
        "GraphMatrix: the number of creation and annihilation operators must "
        "be given for each of the {} orbital spaces",
        num_spaces));
  }
  for (auto s = 0uz; s < num_spaces; ++s) {
    elements_[s] = {cre[s], ann[s]};
  }
}

int GraphMatrix::num_ops() const {
  int result = 0;
  for (const auto &[ncre, nann] : elements_) {
    result += ncre + nann;
  }
  return result;
}

bool GraphMatrix::contains(const GraphMatrix &other) const {
  return std::ranges::equal(
      elements_, other.elements_, [](const auto &a, const auto &b) {
        return a.first >= b.first and a.second >= b.second;
      });
}

GraphMatrix &GraphMatrix::operator+=(const GraphMatrix &rhs) {
  for (auto s = 0uz; s < elements_.size(); ++s) {
    elements_[s].first += rhs.elements_[s].first;
    elements_[s].second += rhs.elements_[s].second;
  }
  return *this;
}

GraphMatrix &GraphMatrix::operator-=(const GraphMatrix &rhs) {
  for (auto s = 0uz; s < elements_.size(); ++s) {
    elements_[s].first -= rhs.elements_[s].first;
    elements_[s].second -= rhs.elements_[s].second;
  }
  return *this;
}

GraphMatrix GraphMatrix::adjoint() const {
  GraphMatrix result;
  std::ranges::transform(
      elements_, result.elements_.begin(),
      [](const auto &p) { return std::pair(p.second, p.first); });
  return result;
}

std::string GraphMatrix::str() const {
  std::vector<std::string> words;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    words.insert(words.end(), cre(s), {orbital_subspaces->label(s), '+'});
  }
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    words.insert(words.end(), ann(s), {orbital_subspaces->label(s)});
  }
  return join(words, " ");
}

std::ostream &operator<<(std::ostream &os, const GraphMatrix &v) {
  return os << v.str();
}

int sum_num_ops(const std::vector<GraphMatrix> &graph_matrices) {
  int result = 0;
  for (const auto &graph_matrix : graph_matrices) {
    result += graph_matrix.num_ops();
  }
  return result;
}

std::string to_string(const std::vector<GraphMatrix> &elements_vec) {
  // print one line for each space
  std::vector<std::string> lines;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    std::string line;
    for (const auto &graph_matrix : elements_vec) {
      line += fmt::format("{} {}   ", graph_matrix.cre(s), graph_matrix.ann(s));
    }
    lines.push_back(line);
  }
  return join(lines, "\n");
}
