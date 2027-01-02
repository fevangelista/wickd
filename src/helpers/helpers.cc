#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>

#include "helpers.h"

std::string join(const std::vector<std::string> &strvec,
                 const std::string &sep) {
  if (strvec.size() == 0)
    return std::string();

  std::ostringstream ss;

  std::copy(strvec.begin(), strvec.end() - 1,
            std::ostream_iterator<std::string>(ss, sep.c_str()));
  ss << strvec.back();

  return ss.str();
}

// trim from start
inline std::string &ltrim(std::string &s) {
  s.erase(s.begin(), std::find_if(s.begin(), s.end(), [](unsigned char c) {
            return not std::isspace(c);
          }));
  return s;
}

// trim from end
inline std::string &rtrim(std::string &s) {
  s.erase(std::find_if(s.rbegin(), s.rend(),
                       [](unsigned char c) { return not std::isspace(c); })
              .base(),
          s.end());
  return s;
}

// trim from both ends
inline std::string &trim(std::string &s) { return ltrim(rtrim(s)); }

std::vector<std::string> split_indices(const std::string &idx) {
  std::istringstream f(idx);
  std::string s;
  std::vector<std::string> v;

  while (std::getline(f, s, ',')) {
    std::string trimmed = trim(s);
    v.push_back(trimmed);
  }

  return v;
}

std::vector<std::pair<char, bool>> parse_operators(const std::string &s) {
  auto is_creation_symbol = [](char c) { return c == '+' or c == '^'; };

  std::vector<std::pair<char, bool>> result;
  for (size_t i = 0; i < s.size(); ++i) {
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
