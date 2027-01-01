#include "operator.h"
#include "helpers/combinatorics.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"

scalar_t Operator::factor() const {
  scalar_t result = 1;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    result /= scalar_t(factorial(cre(s)));
    result /= scalar_t(factorial(ann(s)));
  }
  return result;
}

int Operator::cre(int space) const {
  orbital_subspaces->check_space(space);
  return graph_matrix_.cre(space);
}

int Operator::ann(int space) const {
  orbital_subspaces->check_space(space);
  return graph_matrix_.ann(space);
}

int Operator::num_fermionic_ops() const {
  int result = 0;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    if (orbital_subspaces->is_fermionic(s)) {
      result += graph_matrix_.num_ops(s);
    }
  }
  return result;
}

std::string Operator::str() const {
  const int num_spaces = orbital_subspaces->num_spaces();
  auto space_label = [](int s) {
    return std::string(1, orbital_subspaces->label(s));
  };

  std::vector<std::string> words;
  if (const scalar_t f = factor(); f != 1) {
    words.push_back(f.str());
  }
  words.push_back(label_);
  words.push_back("{");
  for (int s = 0; s < num_spaces; ++s) {
    words.insert(words.end(), cre(s), space_label(s) + "+");
  }
  // the spaces of the annihilation operators are in the opposite order
  for (int s = num_spaces - 1; s >= 0; --s) {
    words.insert(words.end(), ann(s), space_label(s));
  }
  words.push_back("}");
  return join(words, " ");
}

std::ostream &operator<<(std::ostream &os, const Operator &op) {
  return os << op.str();
}

bool do_operators_commute(const Operator &a, const Operator &b) {
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    if (a.ann(s) * b.cre(s) + a.cre(s) * b.ann(s) > 0) {
      return false;
    }
  }
  return true;
}

Operator make_diag_operator(const std::string &label,
                            const std::vector<char> &cre_labels,
                            const std::vector<char> &ann_labels) {
  // count the number of creation and annihilation operators in each space
  auto count = [](const std::vector<char> &labels) {
    std::vector<int> result(orbital_subspaces->num_spaces());
    for (const char l : labels) {
      result[orbital_subspaces->label_to_space(l)] += 1;
    }
    return result;
  };
  return Operator(label, count(cre_labels), count(ann_labels));
}
