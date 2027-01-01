#include <algorithm>
#include <array>
#include <ranges>
#include <stdexcept>
#include <utility>

#include <fmt/core.h>

#include "helpers.h"
#include "orbital_space.h"
#include "wickd-def.h"

const std::shared_ptr<OrbitalSpaceInfo> orbital_subspaces =
    std::make_shared<OrbitalSpaceInfo>();

namespace {

using namespace std::string_view_literals;

// The names of the enumerators
constexpr std::array field_type_names{
    std::pair{FieldType::Fermion, "fermion"sv},
    std::pair{FieldType::Boson, "boson"sv}};

constexpr std::array space_type_names{
    std::pair{SpaceType::Occupied, "occupied"sv},
    std::pair{SpaceType::Unoccupied, "unoccupied"sv},
    std::pair{SpaceType::General, "general"sv}};

/// Return the name of an enumerator
std::string_view to_name(const auto &names, auto value) {
  return std::ranges::find(names, value, [](const auto &p) { return p.first; })
      ->second;
}

/// Return the enumerator with a given name. The name of the function that calls
/// this one is used in the error message
auto from_name(const auto &names, std::string_view name,
               std::string_view function) {
  const auto it =
      std::ranges::find(names, name, [](const auto &p) { return p.second; });
  if (it == names.end()) {
    throw std::runtime_error(
        fmt::format("\n{}() - called with an invalid string ({})"
                    "\nValid options are: [{}]",
                    function, name, join(names | std::views::values)));
  }
  return it->first;
}

} // namespace

SpaceType string_to_space_type(std::string_view str) {
  return from_name(space_type_names, str, "string_to_space_type");
}

FieldType string_to_field_type(std::string_view str) {
  return from_name(field_type_names, str, "string_to_field_type");
}

void OrbitalSpaceInfo::add_space(char label, FieldType field_type,
                                 SpaceType space_type,
                                 const std::vector<std::string> &indices,
                                 const std::vector<char> &elementary_spaces) {
  // check all the arguments before modifying this object
  if (spaces_.size() >= max_orbital_spaces) {
    throw std::runtime_error(
        fmt::format("add_space: Wick&d supports at most {} orbital spaces.",
                    max_orbital_spaces));
  }
  if (contains(spaces_ | std::views::transform(&OrbitalSpace::label), label)) {
    throw std::runtime_error(
        fmt::format("add_space: Orbitals space label \"{}\" is already "
                    "defined. Use another label.",
                    label));
  }
  if (field_type == FieldType::Boson and space_type == SpaceType::Occupied) {
    throw std::runtime_error("add_space: A bosonic space cannot be occupied. "
                             "Use an unoccupied or a general space.");
  }
  for (auto it = indices.begin(); it != indices.end(); ++it) {
    const bool is_repeated =
        contains(std::ranges::subrange(indices.begin(), it), *it);
    if (is_repeated or
        std::ranges::any_of(spaces_, [&it](const OrbitalSpace &space) {
          return contains(space.indices, *it);
        })) {
      throw std::runtime_error(
          fmt::format("add_space: Index \"{}\" is already assigned to another "
                      "space. Use another index.",
                      *it));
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
  return join(spaces_ | std::views::transform([](const OrbitalSpace &space) {
                return fmt::format(
                    "space label: {}\nfield type: {}\nspace type: {}"
                    "\nindices: [{}]",
                    space.label, to_name(field_type_names, space.field_type),
                    to_name(space_type_names, space.space_type),
                    join(space.indices));
              }),
              "\n\n");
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
  return fmt::format("{}_{{{}}}", label(pos), idx);
}

int OrbitalSpaceInfo::label_to_space(char label) const {
  const auto it = std::ranges::find(spaces_, label, &OrbitalSpace::label);
  if (it == spaces_.end()) {
    throw std::runtime_error(
        fmt::format("\n  Could not find label :'{}' in OrbitalSpaceInfo.\n  "
                    "Use the add_space() function to define orbital spaces.",
                    label));
  }
  return static_cast<int>(std::distance(spaces_.begin(), it));
}

void OrbitalSpaceInfo::throw_undefined_space(int pos) {
  throw std::out_of_range(fmt::format(
      "The orbital space number {} is not defined. Objects created before a "
      "call to reset_space() can be used only after the same spaces are added "
      "again.",
      pos));
}
