#include <algorithm>

#include "term.h"

using namespace std;

Term::Term() {}

Term::Term(scalar_t c, bool normal_ordered,
           const std::vector<SQOperator> &operators,
           const std::vector<Tensor> &tensors)
    : coefficient_(c), SymbolicTerm(normal_ordered, operators, tensors) {}

Term::Term(const SymbolicTerm &term) : SymbolicTerm(term) {}

Term::Term(scalar_t c, const SymbolicTerm &term)
    : coefficient_(c), SymbolicTerm(term) {
  ;
}

/// Return the coefficient
scalar_t Term::coefficient() const { return coefficient_; }

void Term::set(scalar_t c) { coefficient_ = c; }

SymbolicTerm Term::symterm() const {
  return SymbolicTerm(normal_ordered(), ops(), tensors());
}

std::string Term::str() const {
  std::string term_str = SymbolicTerm::str();
  std::string coeff_str = coefficient_.str();
  if ((term_str == "") and (coeff_str == "")) {
    return "1";
  } else if ((term_str == "") and (coeff_str != "")) {
    return coeff_str;
  } else if ((term_str != "") and (coeff_str == "")) {
    return term_str;
  }
  return coeff_str + " " + term_str;
}

std::string Term::latex() const {
  return term_latex(coefficient_, *this, true);
}

std::string term_latex(const scalar_t &factor, const SymbolicTerm &term,
                       bool first) {
  std::string factor_str = factor.latex(first);
  const std::string term_str = term.latex();
  // the factors 1 and -1 are written as a sign, so add the number if there is
  // nothing to multiply
  if (term_str.empty() and (factor_str == "+" or factor_str == "-")) {
    factor_str += "1";
  }
  return factor_str + " " + term_str;
}

std::ostream &operator<<(std::ostream &os, const Term &term) {
  os << term.str();
  return os;
}

std::vector<Term> wick_product(const Term &A, const Term &B) {
  std::vector<Term> result;
  scalar_t ab = A.coefficient() * B.coefficient();
  return result;
}

// /// @brief Create a term from a coefficient and a symbolic term
// Term operator*(scalar_t c, const SymbolicTerm &term) { return Term(c, term);
// }