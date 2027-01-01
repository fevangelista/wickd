#include <regex>
#include <stdexcept>

#include <fmt/core.h>

#include "helpers/helpers.h"
#include "index.h"

std::string Index::str() const {
  return fmt::format("{}{}", orbital_subspaces->label(space()), pos());
}

std::string Index::latex() const {
  return orbital_subspaces->index_label(space(), pos());
}

std::ostream &operator<<(std::ostream &os, const Index &idx) {
  return os << idx.str();
}

Index make_index_from_str(const std::string &s) {
  static const std::regex index_re("([a-zA-Z])[_]?(\\d+)");
  std::smatch match;
  if (not std::regex_match(s, match, index_re)) {
    throw std::runtime_error("\nCould not convert the string " + s +
                             " to an Index object");
  }
  const char label = *match[1].first;
  return Index(orbital_subspaces->label_to_space(label), std::stoi(match[2]));
}

std::vector<Index> make_indices_from_str(const std::string &s) {
  std::vector<Index> result;
  for (const auto &index : split_indices(s)) {
    result.push_back(make_index_from_str(index));
  }
  return result;
}

void reindex(Index &index, const index_map_t &index_map) {
  if (const auto it = index_map.find(index); it != index_map.end()) {
    index = it->second;
  }
}

std::vector<int> num_indices_per_space(const std::vector<Index> &indices) {
  std::vector<int> counter(orbital_subspaces->num_spaces());
  for (const auto &index : indices) {
    orbital_subspaces->check_space(index.space());
    counter[index.space()] += 1;
  }
  return counter;
}

int symmetry_factor(const std::vector<Index> &indices) {
  int result = 1;
  for (int n : num_indices_per_space(indices)) {
    result *= factorial(n);
  }
  return result;
}
