#pragma once

#include <array>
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
  /// Constructor
  WickTheorem() = default;

  /// Contract a product of operators
  Expression contract(scalar_t factor, const OperatorProduct &ops,
                      const int minrank, const int maxrank);

  /// Contract a product of sums of operators
  Expression contract(scalar_t factor, const OperatorExpression &expr,
                      const int minrank, const int maxrank);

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

  /// Return true if the print level is at least the one given
  bool prints(PrintLevel level) const { return print_ >= level; }

  //
  // Functions for step 1. of the Wick's theorem algorithm
  // implemented in wich_theorem_elementary_contractions.cc
  //

  /// Generates all elementary contractions
  void generate_elementary_contractions(const OperatorProduct &ops);

  /// Store an elementary contraction
  void add_elementary_contraction(const ElementaryContraction &contraction);

  /// Generates elementary contractions of occupied spaces if creation_left is
  /// true, or of unoccupied spaces if it is false
  void elementary_contractions_pairwise(const OperatorProduct &ops, int s,
                                        bool creation_left);

  /// Generates elementary contractions of general spaces
  void elementary_contractions_general(const OperatorProduct &ops, int s);

  /// Generates elementary contractions that span multiple general spaces
  void elementary_contractions_general_mixed(const OperatorProduct &ops,
                                             const std::vector<int> &spaces);

  //
  // Functions for step 2. of the Wick's theorem algorithm
  // implemented in wich_theorem_composite_contractions.cc
  //

  /// Generates all composite contractions for a given contraction
  /// pattern stored in ops
  void generate_composite_contractions(const OperatorProduct &ops,
                                       const int minrank, const int maxrank);

  /// Backtracking algorithm used to generate all contractions product of
  /// elementary contractions
  void generate_contractions_backtrack(
      std::vector<int> &solution,
      std::vector<GraphMatrix> &free_graph_matrix_vec, const int minrank,
      const int maxrank);

  /// Process a contraction (store it) found by the backtracking algorithm
  void
  process_contraction(const std::vector<int> &solution,
                      const std::vector<GraphMatrix> &free_graph_matrix_vec,
                      const int free_rank);

  //
  // Functions for step 3. of the Wick's theorem algorithm
  // implemented in wich_theorem_process_contractions.cc
  //

  /// Process the contractions generated in step 2. using at most one thread
  /// per core
  Expression process_contractions(scalar_t factor, const OperatorProduct &ops);

  /// Process one contraction and add the time spent to timers. This function
  /// is called concurrently, so it must not modify any data member
  std::pair<SymbolicTerm, scalar_t>
  process_single_contraction(const OperatorProduct &ops, std::size_t n,
                             scalar_t factor,
                             std::map<std::string, double> &timers) const;

  /// Apply the contraction to this set of operators and produce a term
  std::pair<SymbolicTerm, scalar_t>
  evaluate_contraction(const OperatorProduct &ops,
                       const CompositeContraction &contractions,
                       scalar_t factor) const;

  /// The position of the legs of one operator in the vector of second quantized
  /// operators. For each space, stores the first one and the one past the last
  struct OpLegs {
    std::array<std::pair<int, int>, max_orbital_spaces> cre;
    std::array<std::pair<int, int>, max_orbital_spaces> ann;
  };

  /// Return the tensors and operators correspoding to a product of operators
  std::tuple<std::vector<Tensor>, std::vector<SQOperator>, std::vector<OpLegs>>
  contraction_tensors_sqops(const OperatorProduct &ops) const;

  std::vector<int>
  elements_vec_to_pos(const ElementaryContraction &elements_vec,
                      std::vector<GraphMatrix> &ops_offset,
                      const std::vector<OpLegs> &op_legs, bool creation) const;

  /// Return the combinatorial factor corresponding to a contraction pattern
  scalar_t combinatorial_factor(const OperatorProduct &ops,
                                const CompositeContraction &contractions) const;

  // Create a canonical contraction graph
  std::tuple<OperatorProduct, CompositeContraction, int>
  canonicalize_contraction_graph(
      const OperatorProduct &ops,
      const CompositeContraction &contractions) const;
};
