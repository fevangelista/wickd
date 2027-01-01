#pragma once

#include <chrono>

/// A class to time functions. The timer starts when it is created
class timer {
public:
  /// Return the elapsed time in seconds
  double get() const {
    return std::chrono::duration<double>(clock::now() - start_).count();
  }

private:
  using clock = std::chrono::steady_clock;

  /// The time when this object was created
  clock::time_point start_ = clock::now();
};
