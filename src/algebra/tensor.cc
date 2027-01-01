#include <algorithm>
#include <array>
#include <ranges>
#include <regex>
#include <stdexcept>
#include <string_view>

#include <fmt/core.h>

#include "helpers/helpers.h"
#include "tensor.h"

std::vector<std::pair<int, int>> Tensor::signature() const {
  std::vector<std::pair<int, int>> result;
  for (const auto [num_upper, num_lower] : std::views::zip(
           num_indices_per_space(upper_), num_indices_per_space(lower_))) {
    result.emplace_back(num_upper, num_lower);
  }
  return result;
}

int Tensor::symmetry_factor() const {
  return ::symmetry_factor(upper_) * ::symmetry_factor(lower_);
}

std::vector<Index> Tensor::indices() const {
  std::vector<Index> result(upper_);
  result.insert(result.end(), lower_.begin(), lower_.end());
  std::ranges::sort(result);
  const auto repeated = std::ranges::unique(result);
  result.erase(repeated.begin(), repeated.end());
  return result;
}

void Tensor::reindex(const index_map_t &idx_map) {
  for (Index &idx : upper_) {
    ::reindex(idx, idx_map);
  }
  for (Index &idx : lower_) {
    ::reindex(idx, idx_map);
  }
}

int Tensor::canonicalize() {
  if (symmetry_ == SymmetryType::Nonsymmetric) {
    return 1;
  }
  const int sign = canonicalize_indices(upper_) * canonicalize_indices(lower_);
  return symmetry_ == SymmetryType::Antisymmetric ? sign : 1;
}

Tensor Tensor::adjoint() const {
  return Tensor(label_, lower_, upper_, symmetry_, not is_complex_conjugate_);
}

std::string Tensor::str() const {
  // Emit modifiers only when non-default (default: Antisymmetric, not
  // conjugate)
  std::string modifier;
  if (symmetry_ != SymmetryType::Antisymmetric or is_complex_conjugate_) {
    // one letter for each value of SymmetryType
    constexpr std::string_view symmetry_letters = "SAN";
    modifier =
        fmt::format("[{}{}]", symmetry_letters[std::to_underlying(symmetry_)],
                    is_complex_conjugate_ ? ",*" : "");
  }
  const auto upper = join(upper_ | std::views::transform(&Index::str));
  const auto lower = join(lower_ | std::views::transform(&Index::str));
  return fmt::format("{}^{{{}}}_{{{}}}{}", label_, upper, lower, modifier);
}

std::string Tensor::latex() const {
  constexpr std::array<std::string_view, 24> greek{
      "alpha", "beta",    "gamma",   "delta", "epsilon", "zeta",
      "eta",   "theta",   "iota",    "kappa", "lambda",  "mu",
      "nu",    "xi",      "omicron", "pi",    "rho",     "sigma",
      "tau",   "upsilon", "phi",     "chi",   "psi",     "omega"};

  // read the label. Here we try to separate the name (e.g., lambda) from the
  // subscript (eg. 1). For greek letters we omit the subscript. Labels with a
  // different form (e.g., T2a) are not modified.
  static const std::regex label_re("([a-zA-Z]+)[_]?(\\d+)?");
  std::string symbol = label_;
  if (std::smatch match; std::regex_match(label_, match, label_re)) {
    symbol = match[1].str();
    if (contains(greek, symbol)) {
      symbol.insert(0, "\\");
    } else if (match[2].matched) {
      symbol += fmt::format("_{{{}}}", match[2].str());
    }
  }
  const auto upper = join(upper_ | std::views::transform(&Index::latex), " ");
  const auto lower = join(lower_ | std::views::transform(&Index::latex), " ");
  return fmt::format("{{{}}}^{{{}}}_{{{}}}", symbol, upper, lower);
}

std::ostream &operator<<(std::ostream &os, const Tensor &tensor) {
  return os << tensor.str();
}

Tensor make_tensor(const std::string &label,
                   const std::vector<std::string> &lower,
                   const std::vector<std::string> &upper,
                   SymmetryType symmetry) {
  auto make_indices = [](const std::vector<std::string> &strings) {
    std::vector<Index> indices;
    for (const auto &s : strings) {
      indices.push_back(make_index_from_str(s));
    }
    return indices;
  };
  return Tensor(label, make_indices(lower), make_indices(upper), symmetry);
}

Tensor make_tensor_from_str(const std::string &s, SymmetryType symmetry) {
  static const std::regex tensor_re(
      R"((\w+)\^\{([\w\s,]*)\}_\{([\w\s,]*)\}(?:\[([ASN*,]+)\])?)");
  std::smatch match;
  if (not std::regex_match(s, match, tensor_re)) {
    throw std::runtime_error("\nCould not convert the string " + s +
                             " to a Tensor object");
  }
  const auto upper = make_indices_from_str(match[2]);
  const auto lower = make_indices_from_str(match[3]);
  // If modifiers are present, override the symmetry and/or the conjugate flag
  const std::string modifiers = match[4];
  if (modifiers.contains('S')) {
    symmetry = SymmetryType::Symmetric;
  } else if (modifiers.contains('N')) {
    symmetry = SymmetryType::Nonsymmetric;
  } else if (modifiers.contains('A')) {
    symmetry = SymmetryType::Antisymmetric;
  }
  return Tensor(match[1], lower, upper, symmetry, modifiers.contains('*'));
}
