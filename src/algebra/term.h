#pragma once

#include "symbolic_term.h"

/// A class to represent a term in a SQ expression. A term includes:
/// 1) a product of tensors
/// 2) a product of operators normal ordered with respect to the vacuum
class Term : public SymbolicTerm {
public:
  Term() = default;

  Term(const SymbolicTerm &term) : SymbolicTerm(term) {}

  Term(scalar_t c, const SymbolicTerm &term)
      : SymbolicTerm(term), coefficient_(c) {}

  using SymbolicTerm::set;

  /// Set the coefficient
  void set(scalar_t c) { coefficient_ = c; }

  /// Return the coefficient
  const scalar_t &coefficient() const { return coefficient_; }

  /// Return this term without the coefficient
  SymbolicTerm symterm() const { return *this; }

  /// Return a string representation
  std::string str() const;

  /// Return a LaTeX representation
  std::string latex() const;

private:
  scalar_t coefficient_ = 1;
};

// Helper functions

/// Return a LaTeX representation of a term multiplied by a factor. Set first to
/// false for a term that follows other terms, so that the sign is always shown
std::string term_latex(const scalar_t &factor, const SymbolicTerm &term,
                       bool first);

/// Print to an output stream
std::ostream &operator<<(std::ostream &os, const Term &term);
