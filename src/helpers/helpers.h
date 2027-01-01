#pragma once

#include <algorithm>
#include <iostream>
#include <numeric>
#include <ranges>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

/// Join a range of strings
template <std::ranges::input_range Range>
std::string join(Range &&strings, std::string_view sep = ",") {
  std::string result;
  bool is_first = true;
  for (const auto &s : strings) {
    if (not is_first) {
      result += sep;
    }
    result += s;
    is_first = false;
  }
  return result;
}

/// Split a string at the commas and remove the spaces around each element
std::vector<std::string> split_indices(const std::string &s);

/// Parse a product of operators written as, e.g., "v+ v+ o o". Returns the
/// label of the space of each operator, and true if it is a creation operator
std::vector<std::pair<char, bool>> parse_operators(std::string_view s);

/// Return true if a container contains a value. This is std::ranges::contains,
/// which is not available in the standard library of Xcode 16.0
template <std::ranges::input_range Range, class T>
bool contains(const Range &range, const T &value) {
  return std::ranges::find(range, value) != std::ranges::end(range);
}

/// Print the elements of a range as [1,2,3]
template <std::ranges::input_range Range>
void print_elements(const Range &range, std::string_view prefix = "") {
  std::cout << prefix << "[";
  std::string_view sep;
  for (const auto &element : range) {
    std::cout << sep << element;
    sep = ",";
  }
  std::cout << "]";
}

template <class T> std::vector<T> iota_vector(size_t size, T value = T(0)) {
  std::vector<T> v(size);
  std::iota(v.begin(), v.end(), value);
  return v;
}

// A class to count indices
class index_counter {
private:
  std::vector<int> counter_;

public:
  index_counter(int n) : counter_(n, 0) {}
  // A next available value of index i
  int next_index(int i) {
    int index = counter_[i];
    counter_[i] += 1;
    return index;
  }
  // The value of index i
  int index(int i) { return counter_[i]; }
};
