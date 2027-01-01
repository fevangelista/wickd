#pragma once

#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

/// Type of orbital space
enum class SpaceType {
  // Single creation/annihilation contractions that yields a Kronecker delta
  Occupied,
  // Single annihilation/creation contractions that yields a Kronecker delta
  Unoccupied,
  // Multi-leg contractions
  General,
};

/// The type of field
enum class FieldType { Fermion, Boson };

/// An orbital space
struct OrbitalSpace {
  char label;
  FieldType field_type;
  SpaceType space_type;
  std::vector<std::string> indices;
  std::vector<int> elementary_spaces;
};

class OrbitalSpaceInfo {
public:
  /// Remove all the spaces
  void reset() { spaces_.clear(); }

  /// Add an elementary space. At most max_orbital_spaces may be registered.
  /// If this function throws an exception, the spaces are not modified.
  void add_space(char label, FieldType field_type, SpaceType space_type,
                 const std::vector<std::string> &indices,
                 const std::vector<char> &elementary_spaces = {});

  /// Return the number of elementary spaces
  int num_spaces() const { return static_cast<int>(spaces_.size()); }

  /// Throw an exception if pos is not the index of an orbital space. This is
  /// the case for objects created before the spaces were reset
  void check_space(int pos) const {
    if (pos < 0 or pos >= num_spaces()) {
      throw_undefined_space(pos);
    }
  }

  /// The label of an orbital space
  char label(int pos) const { return space(pos).label; }

  /// The label of an index that belongs to a given orbital space
  std::string index_label(int pos, int idx) const;

  /// @return the space type, which carries information about
  /// the structure of the density matrices
  SpaceType space_type(int pos) const { return space(pos).space_type; }

  /// @return the field type
  FieldType field_type(int pos) const { return space(pos).field_type; }

  /// @return true if the operators of this space are fermions
  bool is_fermionic(int pos) const {
    return field_type(pos) == FieldType::Fermion;
  }

  /// @return the symbol of an operator corresponding to this space
  std::string_view op_symbol(int pos) const {
    return is_fermionic(pos) ? "a" : "b";
  }

  /// The indices of an orbital space
  const std::vector<std::string> &indices(int pos) const {
    return space(pos).indices;
  }

  /// Maps a label into an orbital space
  int label_to_space(char label) const;

  /// return a string representation
  std::string str() const;

  /// Return a dictionary representation
  std::map<std::string, std::vector<std::string>> to_dict() const;

private:
  [[noreturn]] static void throw_undefined_space(int pos);

  /// Return an orbital space after checking that it exists
  const OrbitalSpace &space(int pos) const {
    check_space(pos);
    return spaces_[pos];
  }

  /// Vector of spaces
  std::vector<OrbitalSpace> spaces_;
};

/// The orbital spaces used by all the objects
extern const std::shared_ptr<OrbitalSpaceInfo> orbital_subspaces;

/// Used to convert a string (e.g., "unoccupied") to a SpaceType
SpaceType string_to_space_type(std::string_view str);

/// Used to convert a string (e.g., "fermion") to a FieldType
FieldType string_to_field_type(std::string_view str);
