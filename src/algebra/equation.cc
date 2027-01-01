#include <stdexcept>

#include <fmt/core.h> // for fmt::format

#include "equation.h"
#include "expression.h"
#include "helpers/helpers.h"
#include "term.h"

Expression Equation::rhs_expression() const {
  Expression expr;
  expr.add(rhs(), rhs_factor());
  return expr;
}

std::string Equation::str() const {
  return fmt::format("{} += {} {}", lhs_.str(), factor_.str(), rhs_.str());
}

std::string Equation::latex() const {
  std::string rhs_str = term_latex(factor_, rhs_, true);
  // the right-hand side follows "+=", so omit the sign of a positive factor
  if (rhs_str[0] == '+') {
    rhs_str.erase(0, rhs_str[1] == ' ' ? 2 : 1);
  }
  return lhs_.latex() + " += " + rhs_str;
}

namespace {

/// Assigns a letter to each index of an einsum contraction
class EinsumIndices {
public:
  std::string get_unique_tensor_indices(const Tensor &t) {
    std::string indices;
    for (const auto &l : t.upper()) {
      indices += get_unique_index(l);
    }
    for (const auto &l : t.lower()) {
      indices += get_unique_index(l);
    }
    return indices;
  }

private:
  char get_unique_index(const Index &index) {
    // is this index (something like "i" or "o2") in the map? If not, figure out
    // what it corresponds to.
    if (const auto it = index_map_.find(index); it != index_map_.end()) {
      return it->second;
    }
    if (unused_indices_.empty()) {
      throw std::runtime_error("Equation::compile() - einsum supports at most "
                               "52 different indices");
    }
    const std::string s = index.latex();
    // if this character is unused, use it
    // if it is used, grab the first available index
    const bool is_unused = s.size() == 1 and unused_indices_.contains(s);
    const char unique_index = is_unused ? s[0] : unused_indices_[0];
    // erase this character from the available characters to avoid reusing
    std::erase(unused_indices_, unique_index);
    index_map_[index] = unique_index;
    return unique_index;
  }

  ankerl::unordered_dense::map<Index, char> index_map_;
  std::string unused_indices_ =
      "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
};

std::string space_labels(const Tensor &t) {
  std::string labels;
  for (const auto &l : t.upper()) {
    labels += orbital_subspaces->label(l.space());
  }
  for (const auto &l : t.lower()) {
    labels += orbital_subspaces->label(l.space());
  }
  return labels;
}

} // namespace

std::string Equation::compile(const std::string &format) const {
  if (format != "einsum") {
    throw std::runtime_error("Equation::compile() - the argument '" + format +
                             "' is not valid. The only choice is 'einsum'");
  }
  if (lhs().tensors().size() != 1 or lhs().nops() + rhs().nops() > 0) {
    throw std::runtime_error(
        "Equation::compile() - conversion to einsum requires one tensor on "
        "the left-hand side and no second quantized operators");
  }

  const auto &lhs_tensor = lhs().tensors()[0];

  EinsumIndices einsum_indices;
  std::vector<std::string> indices_vec;
  for (const auto &t : rhs().tensors()) {
    indices_vec.push_back(einsum_indices.get_unique_tensor_indices(t));
  }

  std::vector<std::string> args_vec;
  args_vec.push_back("\"" + join(indices_vec) + "->" +
                     einsum_indices.get_unique_tensor_indices(lhs_tensor) +
                     "\"");
  for (const auto &t : rhs().tensors()) {
    args_vec.push_back(t.label() + "[\"" + space_labels(t) + "\"]");
  }
  args_vec.push_back("optimize=\"optimal\"");

  return fmt::format("{}{} += {} * np.einsum({})", lhs_tensor.label(),
                     space_labels(lhs_tensor), rhs_factor().to_decimal(9),
                     join(args_vec));
}

std::ostream &operator<<(std::ostream &os, const Equation &eterm) {
  os << eterm.str();
  return os;
}
