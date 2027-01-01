#include <cctype>
#include <sstream>
#include <stdexcept>

#include "helpers.h"

// trim from both ends
static std::string_view trim(std::string_view s) {
  constexpr std::string_view spaces = " \t\n\v\f\r";
  const auto first = s.find_first_not_of(spaces);
  if (first == std::string_view::npos) {
    return {};
  }
  return s.substr(first, s.find_last_not_of(spaces) - first + 1);
}

std::vector<std::string> split_indices(const std::string &idx) {
  std::istringstream f(idx);
  std::string s;
  std::vector<std::string> v;

  while (std::getline(f, s, ',')) {
    v.emplace_back(trim(s));
  }

  return v;
}

std::vector<std::pair<char, bool>> parse_operators(const std::string &s) {
  auto is_creation_symbol = [](char c) { return c == '+' or c == '^'; };

  std::vector<std::pair<char, bool>> result;
  for (auto i = 0uz; i < s.size(); ++i) {
    if (std::isspace(static_cast<unsigned char>(s[i])) or s[i] == ',') {
      continue;
    }
    if (is_creation_symbol(s[i])) {
      throw std::runtime_error("\nCould not convert the string \"" + s +
                               "\" to a product of operators. The symbol " +
                               s[i] + " must follow the label of a space");
    }
    const char label = s[i];
    const bool is_creation = i + 1 < s.size() and is_creation_symbol(s[i + 1]);
    result.push_back({label, is_creation});
    i += is_creation;
  }
  return result;
}
