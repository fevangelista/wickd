#pragma once

#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "algebra/expression.h"
#include "contraction.h"
#include "operator_expression.h"

enum class PrintLevel { None, Basic, Summary, Detailed, All };

/// A class to contract a product of operators
class WickTheorem {

public:
  /// Contract a product of operators
  Expression contract(scalar_t factor, const OperatorProduct &ops, int minrank,
                      int maxrank);

  /// Contract a product of sums of operators
  Expression contract(scalar_t factor, const OperatorExpression &expr,
                      int minrank, int maxrank);

  /// Set the amount of printing
  void set_print(PrintLevel print) { print_ = print; }

  /// Turn on/off graph canonicalization
  void do_canonicalize_graph(bool val) { do_canonicalize_graph_ = val; }

  /// Set the maximum cumulant level
  void set_max_cumulant(int val) { maxcumulant_ = val; }

  /// Turn on/off contractions that span multiple general spaces
  void enable_mixed_general_contractions(bool val) {
    mixed_general_contractions_ = val;
  }

  /// Set the single-threaded mode
  void set_single_threaded(bool val) { single_threaded_ = val; }

  /// Return the time (in seconds) spent in each part of the algorithm
  const std::map<std::string, double> &timers() const { return timers_; }

private:
  /// A vector of elementary contractions
  std::vector<ElementaryContraction> elementary_contractions_;

  /// The allowed contractions stored as a vector of indices of elementary
  /// contractions
  std::vector<std::vector<int>> contractions_;

  std::map<std::string, double> timers_;

  /// The largest allowed cumulant
  int maxcumulant_ = 100;

  /// Turn on/off contractions that span multiple general spaces
  bool mixed_general_contractions_ = false;

  /// Turn on/off graph canonicalization
  bool do_canonicalize_graph_ = true;

  /// The default print level
  PrintLevel print_ = PrintLevel::None;

  bool single_threaded_ = false;

  /// Return true if the messages of a given level are printed
  bool prints(PrintLevel level) const { return print_ >= level; }

  //
  // Functions for step 1. of the Wick's theorem algorithm
  // implemented in wick_theorem_elementary_contractions.cc
  //

  /// Generates all elementary contractions
  void generate_elementary_contractions(const OperatorProduct &ops);

  /// Store an elementary contraction
  void add_elementary_contraction(const ElementaryContraction &contraction);

  /// Generates the contractions of a creation and an annihilation operator
  /// that act on the same space
  /// @param left_type the type of the operator on the left
  void elementary_contractions_pair(const OperatorProduct &ops, int s,
                                    SQOperatorType left_type);

  /// Generates elementary contractions of general spaces
  void elementary_contractions_general(const OperatorProduct &ops, int s);

  /// Generates elementary contractions that span multiple general spaces
  void elementary_contractions_general_mixed(const OperatorProduct &ops,
                                             const std::vector<int> &spaces);

  //
  // Functions for step 2. of the Wick's theorem algorithm
  // implemented in wick_theorem_composite_contractions.cc
  //

  /// Generates all composite contractions for a given contraction
  /// pattern stored in ops
  void generate_composite_contractions(const OperatorProduct &ops, int minrank,
                                       int maxrank);

  /// Backtracking algorithm used to generate all contractions product of
  /// elementary contractions
  /// @param solution the elementary contractions of the current solution
  /// @param free_ops the operators that are not contracted
  void generate_contractions_backtrack(std::vector<int> &solution,
                                       std::vector<GraphMatrix> &free_ops,
                                       int minrank, int maxrank);

  /// Store a contraction found by the backtracking algorithm
  void add_contraction(const std::vector<int> &solution,
                       const std::vector<GraphMatrix> &free_ops, int free_rank);

  //
  // Functions for step 3. of the Wick's theorem algorithm
  // implemented in wick_theorem_process_contractions.cc
  //

  /// Process the contractions generated in step 2. using at most one thread
  /// per core
  Expression process_contractions(scalar_t factor, const OperatorProduct &ops);

  /// Process one contraction and add the time spent to timers. This function
  /// is called concurrently, so it does not modify this object
  /// @param n the position of the contraction in contractions_
  std::pair<SymbolicTerm, scalar_t>
  process_contraction(scalar_t factor, const OperatorProduct &ops,
                      std::size_t n,
                      std::map<std::string, double> &timers) const;

  /// Apply the contraction to this set of operators and produce a term
  std::pair<SymbolicTerm, scalar_t>
  evaluate_contraction(const OperatorProduct &ops,
                       const CompositeContraction &contractions,
                       scalar_t factor) const;

  /// Create a canonical contraction graph. Implemented in
  /// wick_theorem_canonicalize_graph.cc
  /// @return the sorted operators and contractions, and the sign of the
  /// permutation of the operators
  std::tuple<OperatorProduct, CompositeContraction, int>
  canonicalize_contraction_graph(
      const OperatorProduct &ops,
      const CompositeContraction &contractions) const;
};
