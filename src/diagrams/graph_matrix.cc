#include <algorithm>
#include <numeric>
#include <stdexcept>

#include "graph_matrix.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"

GraphMatrix::GraphMatrix(const std::vector<int> &cre,
                         const std::vector<int> &ann) {
  const std::size_t num_spaces = orbital_subspaces->num_spaces();
  if (cre.size() != num_spaces or ann.size() != num_spaces) {
    throw std::runtime_error("GraphMatrix: the number of creation and "
                             "annihilation operators must be given for each of "
                             "the " +
                             std::to_string(num_spaces) + " orbital spaces");
  }
  for (std::size_t i = 0; i < num_spaces; i++) {
    elements_[i] = std::make_pair(cre[i], ann[i]);
  }
}

int GraphMatrix::num_ops() const {
  int r = 0;
  for (const auto &pair : elements_) {
    r += pair.first + pair.second;
  }
  return r;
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
  std::vector<std::string> cv;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    cv.insert(cv.end(), cre(s), {orbital_subspaces->label(s), '+'});
  }
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    cv.insert(cv.end(), ann(s), {orbital_subspaces->label(s)});
  }
  return join(cv, " ");
}

std::ostream &operator<<(std::ostream &os, const GraphMatrix &v) {
  os << v.str();
  return os;
}

int sum_num_ops(const std::vector<GraphMatrix> &graph_matrices) {
  return std::accumulate(graph_matrices.begin(), graph_matrices.end(), 0,
                         [&](int a, const auto &b) { return a + b.num_ops(); });
}

std::string to_string(const std::vector<GraphMatrix> &elements_vec) {
  // print the creation operator above
  std::vector<std::string> lines;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    std::string line;
    for (const auto &graph_matrix : elements_vec) {
      line += std::to_string(graph_matrix.cre(s)) + " " +
              std::to_string(graph_matrix.ann(s)) + "   ";
    }
    lines.push_back(line);
  }
  return join(lines, "\n");
}

std::string signature(const GraphMatrix &graph_matrix) {
  std::string str;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    str += std::to_string(graph_matrix.cre(s));
  }
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    str += std::to_string(graph_matrix.ann(s));
  }
  return str;
}

std::string signature(const std::vector<GraphMatrix> &elements_vec) {
  std::string s;
  for (const auto &graph_matrix : elements_vec) {
    s += signature(graph_matrix);
  }
  return s;
}
