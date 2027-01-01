#include <stdexcept>

#include <fmt/core.h>

#include "equation.h"
#include "expression.h"
#include "helpers/helpers.h"
#include "term.h"

Expression Equation::rhs_expression() const {
  Expression expr;
  expr.add(rhs_, factor_);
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
class EinsumLetters {
public:
  /// Return the letters of the upper and lower indices of a tensor
  std::string operator()(const Tensor &tensor) {
    std::string result;
    for (const auto &index : tensor.upper()) {
      result += letter(index);
    }
    for (const auto &index : tensor.lower()) {
      result += letter(index);
    }
    return result;
  }

private:
  /// Return the letter of an index. Use the label of the index if it is a
  /// letter that is still available, or else the first available letter
  char letter(const Index &index) {
    if (const auto it = letters_.find(index); it != letters_.end()) {
      return it->second;
    }
    if (available_.empty()) {
      throw std::runtime_error("Equation::compile() - einsum supports at most "
                               "52 different indices");
    }
    const std::string label = index.latex();
    const bool use_label = label.size() == 1 and available_.contains(label);
    const char letter = use_label ? label[0] : available_[0];
    std::erase(available_, letter);
    letters_[index] = letter;
    return letter;
  }

  std::string available_ =
      "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
  ankerl::unordered_dense::map<Index, char> letters_;
};

/// Return the labels of the spaces of the upper and lower indices of a tensor
std::string space_labels(const Tensor &tensor) {
  std::string result;
  for (const auto &index : tensor.upper()) {
    result += orbital_subspaces->label(index.space());
  }
  for (const auto &index : tensor.lower()) {
    result += orbital_subspaces->label(index.space());
  }
  return result;
}

} // namespace

std::string Equation::compile(const std::string &format) const {
  if (format != "einsum") {
    throw std::runtime_error(
        fmt::format("Equation::compile() - the argument '{}' is not valid. The "
                    "only choice is 'einsum'",
                    format));
  }
  if (lhs_.tensors().size() != 1 or lhs_.nops() + rhs_.nops() > 0) {
    throw std::runtime_error(
        "Equation::compile() - conversion to einsum requires one tensor on the "
        "left-hand side and no second quantized operators");
  }

  // the letters of the right-hand side are assigned first
  EinsumLetters letters;
  std::vector<std::string> rhs_letters;
  for (const auto &tensor : rhs_.tensors()) {
    rhs_letters.push_back(letters(tensor));
  }
  const auto &lhs_tensor = lhs_.tensors()[0];

  std::vector<std::string> arguments{
      fmt::format("\"{}->{}\"", join(rhs_letters), letters(lhs_tensor))};
  for (const auto &tensor : rhs_.tensors()) {
    arguments.push_back(
        fmt::format("{}[\"{}\"]", tensor.label(), space_labels(tensor)));
  }
  arguments.push_back("optimize=\"optimal\"");
  return fmt::format("{}{} += {} * np.einsum({})", lhs_tensor.label(),
                     space_labels(lhs_tensor), factor_.to_decimal(9),
                     join(arguments));
}

std::ostream &operator<<(std::ostream &os, const Equation &eterm) {
  return os << eterm.str();
}
