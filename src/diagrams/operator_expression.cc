#include "operator_expression.h"
#include "helpers/helpers.h"
#include "helpers/orbital_space.h"

OperatorExpression::OperatorExpression(
    const std::vector<OperatorProduct> &vec_vec_dop, scalar_t factor) {
  for (const auto &vec_dop : vec_vec_dop) {
    add(vec_dop, factor);
  }
}

void OperatorExpression::add2(const OperatorExpression &expr, scalar_t factor) {
  if (&expr == this) {
    // the terms cannot be modified while looping over them
    *this *= scalar_t(1) + factor;
    return;
  }
  for (const auto &[product, c] : expr.terms()) {
    add(product, factor * c);
  }
}

void OperatorExpression::canonicalize() {
  OperatorExpression result;
  for (const auto &[product, c] : terms_) {
    OperatorProduct canonical_product(product);
    const scalar_t sign = canonical_product.canonicalize();
    result.add(canonical_product, sign * c);
  }
  *this = std::move(result);
}

OperatorExpression OperatorExpression::adjoint() const {
  OperatorExpression result;
  for (const auto &[product, c] : terms_) {
    result.add(product.adjoint(), c);
  }
  return result;
}

std::string OperatorExpression::str() const {
  std::vector<std::string> str_vec;
  for (const auto &[product, c] : sorted_terms()) {
    std::string s = c.str(true);
    for (const auto &op : product) {
      s += " " + op.str();
    }
    str_vec.push_back(s);
  }
  return join(str_vec, "\n");
}

std::ostream &operator<<(std::ostream &os, const OperatorExpression &opsum) {
  return os << opsum.str();
}

OperatorExpression
make_diag_operator_expression(const std::string &label,
                              const std::vector<std::string> &components,
                              bool unique) {
  OperatorExpression result;
  for (const std::string &component : components) {
    std::vector<int> cre(orbital_subspaces->num_spaces());
    std::vector<int> ann(orbital_subspaces->num_spaces());
    for (const auto &[space_label, is_creation] : parse_operators(component)) {
      const int space = orbital_subspaces->label_to_space(space_label);
      (is_creation ? cre : ann)[space] += 1;
    }
    const OperatorProduct product{Operator(label, cre, ann)};
    // if we want unique terms, we check if the term is already in the result
    if (not(unique and result.contains(product))) {
      result.add(product);
    }
  }
  return result;
}

OperatorExpression commutator(const OperatorExpression &A,
                              const OperatorExpression &B) {
  return A * B - B * A;
}

OperatorExpression bch_series(const OperatorExpression &A,
                              const OperatorExpression &B, int n) {
  OperatorExpression result(A);
  OperatorExpression nested_commutator(A);
  for (int k = 1; k <= n; k++) {
    nested_commutator = commutator(nested_commutator, B);
    nested_commutator *= scalar_t(1, k);
    result += nested_commutator;
  }
  return result;
}
