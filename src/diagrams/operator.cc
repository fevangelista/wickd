#include "helpers/combinatorics.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"

#include "operator.h"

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
  int r = 0;
  for (int s = 0; s < orbital_subspaces->num_spaces(); ++s) {
    if (orbital_subspaces->is_fermionic(s)) {
      r += graph_matrix_.num_ops(s);
    }
  }
  return r;
}

std::string Operator::str() const {
  std::vector<std::string> s;
  if (const scalar_t f = factor(); f != 1) {
    s.push_back(f.str(false));
  }
  s.push_back(label_);
  s.push_back("{");
  for (int i = 0; i < orbital_subspaces->num_spaces(); ++i) {
    s.insert(s.end(), cre(i), {orbital_subspaces->label(i), '+'});
  }
  for (int i = orbital_subspaces->num_spaces() - 1; i >= 0; --i) {
    s.insert(s.end(), ann(i), {orbital_subspaces->label(i)});
  }
  s.push_back("}");

  return join(s, " ");
}

std::ostream &operator<<(std::ostream &os, const Operator &op) {
  os << op.str();
  return os;
}

bool do_operators_commute(const Operator &a, const Operator &b) {
  int noncommuting = 0;
  for (int s = 0; s < orbital_subspaces->num_spaces(); s++) {
    noncommuting += a.ann(s) * b.cre(s) + a.cre(s) * b.ann(s);
  }
  return noncommuting == 0;
}

bool operator_noncommuting_less(const Operator &a, const Operator &b) {
  // if the operators commute return normal less
  if (do_operators_commute(a, b)) {
    return (a < b);
  }
  return false;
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
