#include <iostream>

#include "helpers/timer.hpp"

#include "wick_theorem.h"

Expression WickTheorem::contract(scalar_t factor, const OperatorProduct &ops,
                                 const int minrank, const int maxrank) {
  contractions_.clear();
  elementary_contractions_.clear();

  if (prints(PrintLevel::Summary)) {
    std::cout << "\nContracting the operators: ";
    for (const auto &op : ops) {
      std::cout << " " << op;
    }
    std::cout << std::endl;
  }

  // Step 1. Generate elementary contractions
  timer t1;
  generate_elementary_contractions(ops);
  timers_["step 1"] += t1.get();

  // Step 2. Generate allowed composite contractions
  timer t2;
  generate_composite_contractions(ops, minrank, maxrank);
  timers_["step 2"] += t2.get();

  // Step 3. Process contractions
  timer t3;
  Expression result = process_contractions(factor, ops);
  timers_["step 3"] += t3.get();
  return result;
}

Expression WickTheorem::contract(scalar_t factor,
                                 const OperatorExpression &expr,
                                 const int minrank, const int maxrank) {
  Expression result;
  for (const auto &[ops, f] : expr.terms()) {
    result += contract(factor * f, ops, minrank, maxrank);
  }
  return result;
}
