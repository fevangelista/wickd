#pragma once

#include <vector>

#include "algebra/sqoperator.h"
#include "algebra/tensor.h"
#include "contraction.h"
#include "operator_product.h"

// Functions used to print the details of a contraction

void print_contraction_graph(const OperatorProduct &ops,
                             const CompositeContraction &contractions,
                             const std::vector<int> &ops_perm,
                             const std::vector<int> &contr_perm);

void print_key(int v, int s, bool creation, int i, int n);

void print_contraction(const std::vector<Tensor> &tensors,
                       const std::vector<std::vector<bool>> &bit_map_vec,
                       const std::vector<SQOperator> &sqops,
                       const std::vector<int> &sign_order);
