#pragma once

#include <concepts>
#include <ostream>
#include <string>

/// USE_BOOST_1024_INT is set to true by CMake if boost is found
/// otherwise, we use long long int.
/// Note that long long int is not sufficient for all cases.
/// For example, the CC equations with up to 8-body excitation operators cannot
/// be handled with long long int.
#if USE_BOOST_1024_INT
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/rational.hpp>
using rational_t = boost::multiprecision::int1024_t;
#else
using rational_t = long long int;
#endif

/// A class for rational numbers. The operations throw an exception if the
/// denominator is zero or, without Boost, if the result does not fit in a long
/// long int
class rational {

public:
  /// initialize with zero
  rational() = default;
  /// initialize with rational (numerator/denominator)
  rational(rational_t numerator, rational_t denominator);
  /// initialize with integer (numerator)
  rational(rational_t numerator);
  /// initialize with an integer of any type. With Boost, a long long int would
  /// be converted to an int without this constructor
  rational(std::integral auto numerator) : numerator_(numerator) {}
  /// return the numerator
  const rational_t &numerator() const { return numerator_; }
  /// return the denominator
  const rational_t &denominator() const { return denominator_; }
  /// return this converted to a double
  double to_double() const;
  /// return this as a decimal number with the given number of decimals, or with
  /// all the digits of a double if these decimals are not enough
  std::string to_decimal(int decimals) const;
  /// return a (nice) string representation, and optionally show the sign
  std::string str(bool sign = false) const;
  /// return a string representation
  std::string repr() const;
  /// return a LaTeX representation
  std::string latex(bool first) const;

  /// addition assignment
  rational &operator+=(const rational &rhs);
  /// subtraction assignment
  rational &operator-=(const rational &rhs);
  /// multiplication assignment
  rational &operator*=(const rational &rhs);
  /// division assignment
  rational &operator/=(const rational &rhs);

  /// equal to (two equal numbers have the same canonical form)
  friend bool operator==(const rational &lhs, const rational &rhs) = default;

private:
  /// the numerator
  rational_t numerator_ = 0;
  /// the denominator
  rational_t denominator_ = 1;
  /// bring to canonical form (reduced and with a positive denominator)
  void reduce();
};

/// unary minus
rational operator-(rational rhs);
/// addition
rational operator+(rational lhs, const rational &rhs);
/// subtraction
rational operator-(rational lhs, const rational &rhs);
/// multiplication
rational operator*(rational lhs, const rational &rhs);
/// division
rational operator/(rational lhs, const rational &rhs);
/// make a rational from a string
rational make_rational_from_str(const std::string &s);
/// output a rational to a stream
std::ostream &operator<<(std::ostream &os, const rational &rhs);
/// return true if boost rational is used
bool use_boost_1024_int();
