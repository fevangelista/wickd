#include <algorithm>
#include <array>
#include <ranges>
#include <stdexcept>
#include <utility>

#include "helpers.h"
#include "orbital_space.h"
#include "wickd-def.h"

const std::shared_ptr<OrbitalSpaceInfo> orbital_subspaces =
    std::make_shared<OrbitalSpaceInfo>();

namespace {

using namespace std::string_view_literals;

constexpr std::array field_type_names{
    std::pair{FieldType::Fermion, "fermion"sv},
    std::pair{FieldType::Boson, "boson"sv}};

constexpr std::array space_type_names{
    std::pair{SpaceType::Occupied, "occupied"sv},
    std::pair{SpaceType::Unoccupied, "unoccupied"sv},
    std::pair{SpaceType::General, "general"sv}};

std::string to_name(const auto &names, auto value) {
  const auto it =
      std::ranges::find(names, value, [](const auto &p) { return p.first; });
  return std::string(it->second);
}

/// Return the enumerator with a given name. The name of the function that calls
/// this one is used in the error message
auto from_name(const auto &names, const std::string &name,
               const std::string &function) {
  const auto it =
      std::ranges::find(names, name, [](const auto &p) { return p.second; });
  if (it == names.end()) {
    throw std::runtime_error(
        "\n" + function + "() - called with an invalid string (" + name + ")" +
        "\nValid options are: [" + join(names | std::views::values) + "]");
  }
  return it->first;
}

} // namespace

SpaceType string_to_space_type(const std::string &str) {
  return from_name(space_type_names, str, "string_to_space_type");
}

FieldType string_to_field_type(const std::string &str) {
  return from_name(field_type_names, str, "string_to_field_type");
}

void OrbitalSpaceInfo::add_space(char label, FieldType field_type,
                                 SpaceType space_type,
                                 const std::vector<std::string> &indices,
                                 const std::vector<char> &elementary_spaces) {
  if (spaces_.size() >= max_orbital_spaces) {
    throw std::runtime_error(
        "add_space: Wick&d supports at most " +
        std::to_string(max_orbital_spaces) + " orbital spaces.");
  }

  if (contains(spaces_ | std::views::transform(&OrbitalSpace::label), label)) {
    throw std::runtime_error("add_space: Orbitals space label \"" +
                             std::string(1, label) +
                             "\" is already defined. Use another label.");
  }

  if (field_type == FieldType::Boson and space_type == SpaceType::Occupied) {
    throw std::runtime_error("add_space: A bosonic space cannot be occupied. "
                             "Use an unoccupied or a general space.");
  }

  // check all the arguments before modifying any member of this object
  for (auto it = indices.begin(); it != indices.end(); ++it) {
    const bool is_repeated =
        contains(std::ranges::subrange(indices.begin(), it), *it);
    if (is_repeated or
        std::ranges::any_of(spaces_, [&it](const OrbitalSpace &space) {
          return contains(space.indices, *it);
        })) {
      throw std::runtime_error(
          "add_space: Index \"" + *it +
          "\" is already assigned to another space. Use another index.");
    }
  }
  std::vector<int> elementary_spaces_int;
  for (char e : elementary_spaces) {
    elementary_spaces_int.push_back(label_to_space(e));
  }

  spaces_.push_back({.label = label,
                     .field_type = field_type,
                     .space_type = space_type,
                     .indices = indices,
                     .elementary_spaces = elementary_spaces_int});
}

std::string OrbitalSpaceInfo::str() const {
  std::vector<std::string> s;
  for (const auto &info : spaces_) {
    s.push_back("space label: " + std::string(1, info.label) +
                "\nfield type: " + to_name(field_type_names, info.field_type) +
                "\nspace type: " + to_name(space_type_names, info.space_type) +
                "\nindices: [" + join(info.indices, ",") + "]");
  }
  return join(s, "\n\n");
}

std::map<std::string, std::vector<std::string>>
OrbitalSpaceInfo::to_dict() const {
  std::map<std::string, std::vector<std::string>> d;
  for (const auto &space : spaces_) {
    d[std::string(1, space.label)] = space.indices;
  }
  return d;
}

std::string OrbitalSpaceInfo::index_label(int pos, int idx) const {
  const auto &labels = indices(pos);
  if (idx >= 0 and std::cmp_less(idx, labels.size())) {
    return labels[idx];
  }
  return std::string(1, label(pos)) + "_{" + std::to_string(idx) + "}";
}

int OrbitalSpaceInfo::label_to_space(char label) const {
  const auto it = std::ranges::find(spaces_, label, &OrbitalSpace::label);
  if (it == spaces_.end()) {
    throw std::runtime_error("\n  Could not find label :'" +
                             std::string(1, label) +
                             "' in OrbitalSpaceInfo.\n  Use the add_space() "
                             "function to define orbital spaces.");
  }
  return static_cast<int>(std::distance(spaces_.begin(), it));
}

void OrbitalSpaceInfo::throw_undefined_space(int pos) {
  throw std::out_of_range(
      "The orbital space number " + std::to_string(pos) +
      " is not defined. Objects created before a call to reset_space() can "
      "be used only after the same spaces are added again.");
}
