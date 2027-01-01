#pragma once

#include <vector>

#include "algebra/sqoperator.h"
#include "algebra/tensor.h"
#include "contraction.h"
#include "operator_product.h"

// Functions used by WickTheorem to print the details of a contraction

/// Print the graph of a contraction
/// @param ops_perm the order in which the operators are printed
/// @param contr_perm the order in which the contractions are printed
void print_contraction_graph(const OperatorProduct &ops,
                             const CompositeContraction &contractions,
                             const std::vector<int> &ops_perm,
                             const std::vector<int> &contr_perm);

/// Print the operators and the tensors of a contraction
/// @param bit_map_vec the operators that belong to each elementary contraction
/// @param sign_order the position of each operator after sorting
void print_contraction(const std::vector<Tensor> &tensors,
                       const std::vector<std::vector<bool>> &bit_map_vec,
                       const std::vector<SQOperator> &sqops,
                       const std::vector<int> &sign_order);

/// Print the position of one second quantized operator
/// @param v the operator in the product
/// @param s the orbital space
/// @param i the number of this leg among those with the same v, s, and type
void print_leg(int v, int s, bool creation, int i, std::size_t position);
