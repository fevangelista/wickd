#include <regex>
#include <stdexcept>

#include "helpers/helpers.h"
#include "index.h"

std::string Index::str() const {
  return orbital_subspaces->label(space()) + std::to_string(pos());
}

std::string Index::latex() const {
  return orbital_subspaces->index_label(space(), pos());
}

std::ostream &operator<<(std::ostream &os, const Index &idx) {
  os << idx.str();
  return os;
}

Index make_index_from_str(const std::string &s) {
  static const std::regex index_re("([a-zA-Z])[_]?(\\d+)");
  std::smatch sm;
  if (not std::regex_match(s, sm, index_re)) {
    throw std::runtime_error("\nCould not convert the string " + s +
                             " to an Index object");
  }
  std::string label = sm[1];
  return Index(orbital_subspaces->label_to_space(label[0]), std::stoi(sm[2]));
}

std::vector<Index> make_indices_from_str(const std::string &s) {
  std::vector<Index> res;
  for (const auto &subs : split_indices(s)) {
    res.push_back(make_index_from_str(subs));
  }
  return res;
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

scalar_t symmetry_factor(const std::vector<Index> &indices) {
  scalar_t result = 1;
  for (int n : num_indices_per_space(indices)) {
    result *= factorial(n);
  }
  return result;
}
