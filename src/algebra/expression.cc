#include <algorithm>
#include <iostream>
#include <regex>

#include "helpers/helpers.h"
#include "helpers/orbital_space.h"
#include "helpers/stl_utils.hpp"

#include "equation.h"
#include "expression.h"
#include "sqoperator.h"
#include "tensor.h"
#include "term.h"

Expression::Expression() : Algebra<Expression, SymbolicTerm, scalar_t>() {}

Expression &Expression::canonicalize() {
  vecspace_t canonical_terms;
  for (const auto &[k, v] : terms_) {
    SymbolicTerm term{k};
    scalar_t factor = term.canonicalize();
    factor *= v;
    add_to_map(canonical_terms, term, factor);
  }
  terms_ = std::move(canonical_terms); // move to avoid copying
  return *this;
}

Expression Expression::adjoint() const {
  Expression expr;
  for (const auto &[e, c] : terms_) {
    expr.add(e.adjoint(), c);
  }
  return expr;
}

Expression &Expression::reindex(index_map_t &idx_map) {
  vecspace_t reindexed_terms;
  for (const auto &[k, v] : terms_) {
    SymbolicTerm term{k};
    term.reindex(idx_map);
    add_to_map(reindexed_terms, term, v);
  }
  terms_ = std::move(reindexed_terms);
  return *this;
}

bool Expression::operator==(const Expression &other) {
  return terms_ == other.terms_;
}

std::string Expression::str() const {
  std::vector<std::pair<SymbolicTerm, scalar_t>> sorted_terms(terms_.begin(),
                                                              terms_.end());
  std::sort(sorted_terms.begin(), sorted_terms.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  std::vector<std::string> str_vec;
  int n = 0;
  for (const auto &[symterm, c] : sorted_terms) {
    std::string symterm_str = symterm.str();
    std::string factor_str;

    if (symterm_str.size() > 0) {
      // print an expression that contains a symbolict term
      if (n == 0) { // don't show the first element sign unless it's negative
        factor_str += c.str(false);
      } else {
        factor_str += c.str(true);
      }
      // rational(1,1).str() returns "", so we need to handle the case of
      // a pure scalar term with no operator
      if ((factor_str.size() > 0) and (factor_str != "-") and
          (factor_str != "+")) {
        factor_str += " ";
      }
    } else {
      // print a pure scalar term
      if (n == 0) { // don't show the first element sign unless it's negative
        factor_str += c.str(false);
      } else {
        factor_str += c.str(true);
      }
      // rational(1,1).str() returns "", so we need to handle theis case
      if (factor_str.size() == 0) {
        factor_str = (n == 0) ? "1" : "+1";
      }
      // rational(-1,1).str() returns "-", so we need to handle this case
      if (factor_str == "-") {
        factor_str = "-1";
      }
    }
    // if (n == 0) { // don't show the first element sign unless it's negative
    //   factor_str += c.str(false);
    // } else {
    //   factor_str += c.str(true);
    // }
    // // rational(1,1).str() returns "", so we need to handle the case of
    // // a pure scalar term with no operator
    // if ((factor_str.size() > 1) and (factor_str != "-")) {
    //   factor_str += " ";
    // }
    // if (factor_str.size() + symterm_str.size() == 0) {
    //   factor_str = (n == 0) ? "1" : "+1";
    // }
    str_vec.push_back(factor_str + symterm_str);
    n++;
  }
  return join(str_vec, "\n");
}

std::string Expression::latex(const std::string &sep) const {
  std::vector<std::pair<SymbolicTerm, scalar_t>> sorted_terms(terms_.begin(),
                                                              terms_.end());
  std::sort(sorted_terms.begin(), sorted_terms.end(),
            [](const auto &a, const auto &b) { return a.first < b.first; });
  std::vector<std::string> str_vec;
  bool first = true;
  for (const auto &[term, factor] : sorted_terms) {
    str_vec.push_back(factor.latex(first) + ' ' + term.latex());
    first = false;
  }
  return join(str_vec, sep);
}

std::map<std::string, std::vector<Equation>>
Expression::to_manybody_equation(const std::string &label) const {
  std::map<std::string, std::vector<Equation>> result;
  for (const auto &term_factor : terms_) {
    std::vector<Index> lower;
    std::vector<Index> upper;
    const SymbolicTerm &term = term_factor.first;
    scalar_t factor = term_factor.second;
    for (const auto &op : term.ops()) {
      if (op.type() == SQOperatorType::Creation) {
        lower.push_back(op.index());
      } else {
        // upper indices are read in reverse order
        upper.insert(upper.begin(), op.index());
      }
    }
    SymbolicTerm lhs;
    Tensor lhs_tensor(label, lower, upper, SymmetryType::Antisymmetric);
    auto signature = lhs_tensor.signature();
    // convert the signature to a string (to bypass limitations of pybind11)
    std::string signature_str_upper;
    std::string signature_str_lower;
    int pos = 0;
    for (const auto &[u, l] : signature) {
      signature_str_upper += std::string(u, orbital_subspaces->label(pos));
      signature_str_lower += std::string(l, orbital_subspaces->label(pos));
      pos += 1;
    }
    reverse(signature_str_lower.begin(), signature_str_lower.end());
    auto signature_str = signature_str_upper + "|" + signature_str_lower;
    lhs.add(lhs_tensor);

    SymbolicTerm rhs;
    for (const auto &tensor : term.tensors()) {
      rhs.add(tensor);
    }
    result[signature_str].push_back(Equation(lhs, rhs, factor));
  }
  return result;
}

void Expression::add_from_string(std::string_view s) {
  auto expr = make_expression(s, SymmetryType::Antisymmetric);
  *this += expr;
}

std::ostream &operator<<(std::ostream &os, const Expression &sum) {
  os << sum.str();
  return os;
}

Expression make_operator_expr(const std::string &label,
                              const std::vector<std::string> &components,
                              bool normal_ordered, SymmetryType symmetry,
                              scalar_t coefficient) {
  Expression result;
  for (const std::string &s : components) {
    const auto operators = parse_operators(s);

    std::vector<int> cre_count(orbital_subspaces->num_spaces(), 0);
    std::vector<int> ann_count(orbital_subspaces->num_spaces(), 0);
    for (const auto &[space_label, is_creation] : operators) {
      int space = orbital_subspaces->label_to_space(space_label);
      ann_count[space] += 1;
    }

    std::vector<Index> cre;
    std::vector<Index> ann;

    // parse "v+ o"
    for (const auto &[space_label, is_creation] : operators) {
      int space = orbital_subspaces->label_to_space(space_label);
      if (is_creation) {
        auto idx = Index(space, cre_count[space]);
        cre.push_back(idx);
        cre_count[space] += 1;
      } else {
        ann_count[space] -= 1;
        auto idx = Index(space, ann_count[space]);
        ann.push_back(idx);
      }
    }
    SymbolicTerm term;
    term.set_normal_ordered(normal_ordered);
    for (const auto &c : cre) {
      term.add(SQOperator(SQOperatorType::Creation, c));
    }
    for (const auto &a : ann) {
      term.add(SQOperator(SQOperatorType::Annihilation, a));
    }
    std::reverse(std::begin(ann), std::end(ann));
    Tensor tensor(label, cre, ann, symmetry);
    term.add(tensor);
    result.add(term, coefficient);
  }
  return result;
}

Expression make_expression(std::string_view s, SymmetryType symmetry) {
  // The text is read from left to right, one token at a time. Each token can be
  // preceded by white space. These are the tokens of a term like
  //     - 1/2 T^{o0,o1}_{v0,v1} { a+(v0) a+(v1) a-(o1) a-(o0) }
  static const std::regex space_re(R"(\s*)");
  static const std::regex sign_re(R"(\s*([+-]))");
  static const std::regex number_re(R"(\s*(\d+(?:\/\d+)?))");
  static const std::regex tensor_re(
      R"(\s*\*?\s*([a-zA-Z_]\w*\^\{[\w\s,]*\}_\{[\w\s,]*\}(?:\[[ASN*,]+\])?))");
  static const std::regex operator_re(R"(\s*\*?\s*[ab]([+-])\((\w+)\))");
  static const std::regex open_brace_re(R"(\s*\*?\s*\{)");
  static const std::regex close_brace_re(R"(\s*\})");

  const char *pos = s.data();
  const char *const end = s.data() + s.size();
  std::cmatch match;

  // If the next token matches the regular expression, go past it
  auto read = [&](const std::regex &re) {
    if (not std::regex_search(pos, end, match, re,
                              std::regex_constants::match_continuous)) {
      return false;
    }
    pos = match[0].second;
    return true;
  };

  // All the text must be part of a token. Ignoring the rest would silently
  // change the expression
  auto throw_unexpected = [&]() {
    throw std::runtime_error("\nCould not convert the string \"" +
                             std::string(s) +
                             "\" to an expression. Unexpected text: \"" +
                             std::string(pos, end) + "\"");
  };

  Expression sum;
  if (s.empty()) {
    return sum;
  }
  bool is_first_term = true;
  read(space_re);
  while (pos != end) {
    // 1. Read the factor. A sign separates a term from the previous one
    scalar_t factor(1);
    if (read(sign_re)) {
      factor = scalar_t(match[1] == "-" ? -1 : 1);
    } else if (not is_first_term) {
      throw_unexpected();
    }
    const bool has_number = read(number_re);
    if (has_number) {
      factor *= make_rational_from_str(match[1]);
    }

    // 2. Read the tensors and the operators. In a normal ordered term, all the
    // operators are inside one pair of braces
    SymbolicTerm term;
    bool inside_braces = false;
    while (true) {
      if (not inside_braces and read(tensor_re)) {
        term.add(make_tensor_from_str(match[1], symmetry));
      } else if ((inside_braces or not term.normal_ordered()) and
                 read(operator_re)) {
        const auto type = match[1] == "+" ? SQOperatorType::Creation
                                          : SQOperatorType::Annihilation;
        term.add(SQOperator(type, make_index_from_str(match[2])));
      } else if (term.nops() == 0 and not inside_braces and
                 read(open_brace_re)) {
        inside_braces = true;
        term.set_normal_ordered(true);
      } else if (term.nops() > 0 and inside_braces and read(close_brace_re)) {
        inside_braces = false;
      } else {
        break;
      }
    }
    const bool is_empty = term.tensors().empty() and term.nops() == 0;
    if (inside_braces or (is_empty and not has_number)) {
      throw_unexpected();
    }

    sum.add(term, factor);
    is_first_term = false;
    read(space_re);
  }
  return sum;
}
