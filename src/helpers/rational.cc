#include <cstdlib>
#include <iomanip>
#include <limits>
#include <numeric>
#include <regex>
#include <sstream>
#include <stdexcept>

#if USE_BOOST_1024_INT
#include "boost/lexical_cast.hpp"
#endif

#include "rational.h"

namespace {

#if USE_BOOST_1024_INT

std::string to_string(const rational_t &n) {
  return boost::lexical_cast<std::string>(n);
}

rational_t gcd(const rational_t &a, const rational_t &b) {
  return boost::gcd(a, b);
}

rational_t add(const rational_t &a, const rational_t &b) { return a + b; }

rational_t multiply(const rational_t &a, const rational_t &b) { return a * b; }

/// Convert a string that contains only digits
rational_t digits_to_integer(const std::string &s) {
  // a number that starts with zero would be read as octal
  const auto first = s.find_first_not_of('0');
  return first == std::string::npos ? rational_t(0)
                                    : rational_t(s.substr(first));
}

#else

[[noreturn]] void throw_overflow() {
  throw std::overflow_error(
      "rational: a numerator or a denominator does not fit in a 64-bit "
      "integer. Compile Wick&d with Boost to use 1024-bit integers");
}

std::string to_string(rational_t n) { return std::to_string(n); }

rational_t gcd(rational_t a, rational_t b) { return std::gcd(a, b); }

rational_t add(rational_t a, rational_t b) {
  constexpr auto max = std::numeric_limits<rational_t>::max();
  // the smallest integer is excluded, because its opposite overflows
  if ((b > 0) ? (a > max - b) : (a < -max - b)) {
    throw_overflow();
  }
  return a + b;
}

rational_t multiply(rational_t a, rational_t b) {
  constexpr auto max = std::numeric_limits<rational_t>::max();
  if (b != 0 and std::abs(a) > max / std::abs(b)) {
    throw_overflow();
  }
  return a * b;
}

/// Convert a string that contains only digits
rational_t digits_to_integer(const std::string &s) {
  try {
    return std::stoll(s);
  } catch (const std::out_of_range &) {
    throw_overflow();
  }
}

#endif

} // namespace

rational::rational() : numerator_(0), denominator_(1) {}

rational::rational(rational_t numerator) : rational(numerator, 1) {}

rational::rational(rational_t numerator, rational_t denominator)
    : numerator_(numerator), denominator_(denominator) {
  reduce();
}

rational_t rational::numerator() const { return numerator_; }

rational_t rational::denominator() const { return denominator_; }

double rational::to_double() const {
  return static_cast<double>(numerator()) / static_cast<double>(denominator());
}

std::string rational::to_decimal(int decimals) const {
  rational_t power_of_ten = 1;
  for (int i = 0; i < decimals; ++i) {
    power_of_ten *= 10;
  }
  const bool is_exact = power_of_ten % denominator_ == 0;
  if (is_exact) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(decimals) << to_double();
    return ss.str();
  }
  // use the smallest number of digits that gives back the same double
  std::string s;
  double value = 0;
  for (int digits = 15; digits <= 17 and value != to_double(); ++digits) {
    std::stringstream ss;
    ss << std::setprecision(digits) << to_double();
    s = ss.str();
    ss >> value;
  }
  return s;
}

rational operator+(rational rhs) { return rhs; }

rational operator-(rational rhs) {
  return rational(-rhs.numerator(), rhs.denominator());
}

rational &rational::operator+=(const rational &rhs) {
  // use the least common denominator, so that the integers stay small
  const rational_t common = gcd(denominator_, rhs.denominator_);
  const rational_t scale = rhs.denominator_ / common;
  const rational_t rhs_scale = denominator_ / common;
  numerator_ =
      add(multiply(numerator_, scale), multiply(rhs.numerator_, rhs_scale));
  denominator_ = multiply(denominator_, scale);
  reduce();
  return *this;
}

rational &rational::operator-=(const rational &rhs) { return *this += -rhs; }

rational &rational::operator*=(const rational &rhs) {
  // cancel the common factors first, so that the integers stay small
  const rational_t a = gcd(numerator_, rhs.denominator_);
  const rational_t b = gcd(rhs.numerator_, denominator_);
  numerator_ = multiply(numerator_ / a, rhs.numerator_ / b);
  denominator_ = multiply(denominator_ / b, rhs.denominator_ / a);
  return *this;
}

rational &rational::operator/=(const rational &rhs) {
  return *this *= rational(rhs.denominator_, rhs.numerator_);
}

std::string rational::str(bool sign) const {
  std::string s;
  if (numerator_ == 0) {
    s = "0";
  } else {
    if (sign and (numerator_ > 0)) {
      s = '+';
    }
    if (denominator_ == 1) {
      if (numerator_ == -1) {
        s += "-";
      } else {
        if (numerator_ != 1) {
          s += to_string(numerator_);
        }
      }
    } else {
      s += to_string(numerator_) + "/" + to_string(denominator_);
    }
  }
  return s;
}

std::string rational::repr() const {
  return "rational(" + to_string(numerator_) + "," + to_string(denominator_) +
         ")";
}

std::string rational::latex(bool first) const {
  std::string s;
  if (numerator_ == 0) {
    s = "0";
  } else {
    if (denominator_ == 1) {
      if (numerator_ == 1) {
        s += "+";
      } else if (numerator_ == -1) {
        s += "-";
      } else {
        s += (first or numerator_ < 0) ? "" : "+";
        s += to_string(numerator_);
      }
    } else {
      rational_t magnitude = numerator_;
      if (numerator_ > 0) {
        s += "+";
      } else {
        s += "-";
        magnitude = -magnitude;
      }
      s += "\\frac{" + to_string(magnitude) + "}{" + to_string(denominator_) +
           "}";
    }
  }
  return s;
}

rational operator+(rational lhs, const rational &rhs) {
  lhs += rhs;
  return lhs;
}

rational operator-(rational lhs, const rational &rhs) {
  lhs -= rhs;
  return lhs;
}

rational operator*(rational lhs, const rational &rhs) {
  lhs *= rhs;
  return lhs;
}

rational operator/(rational lhs, const rational &rhs) {
  lhs /= rhs;
  return lhs;
}

bool operator==(const rational &lhs, const rational &rhs) {
  if ((lhs.numerator() == 0) and (rhs.numerator() == 0))
    return true;
  return ((lhs.numerator() == rhs.numerator()) and
          (lhs.denominator() == rhs.denominator()));
}

bool operator!=(const rational &lhs, const rational &rhs) {
  return (not(lhs == rhs));
}

std::ostream &operator<<(std::ostream &os, const rational &rhs) {
  os << rhs.str(false);
  return os;
}

void rational::reduce() {
  if (denominator_ == 0) {
    throw std::runtime_error("rational: division by zero");
  }
#if !USE_BOOST_1024_INT
  // the smallest integer is not valid, because its opposite overflows
  constexpr auto min = std::numeric_limits<rational_t>::min();
  if (numerator_ == min or denominator_ == min) {
    throw_overflow();
  }
#endif
  if (denominator_ < 0) {
    numerator_ = -numerator_;
    denominator_ = -denominator_;
  }
  // divide numerator and denominator by the gcd
  const rational_t common = gcd(numerator_, denominator_);
  if (common > 1) {
    numerator_ /= common;
    denominator_ /= common;
  }
}

rational make_rational_from_str(const std::string &s) {
  std::smatch sm;
  static const std::regex factor_re(R"(\s*([+-])?\s*(\d*)?(\/)?(\d*)?\s*)");
  auto m = std::regex_match(s, sm, factor_re);
  if (not m) {
    throw std::runtime_error("\nCould not convert the string " + s +
                             " to a rational object");
  }
  std::string sign = sm[1];
  std::string numerator_str = sm[2];
  std::string division = sm[3];
  std::string denominator_str = sm[4];
  rational_t numerator = 1, denominator = 1;
  if (sign == "-") {
    numerator *= -1;
  }
  // if we have a division sign
  if (division.size() != 0) {
    // make sure there is a numerator
    if ((numerator_str.size() == 0) or (denominator_str.size() == 0))
      throw std::runtime_error("\nCould not convert the string " + s +
                               " to a rational object");
  }
  if (numerator_str.size() > 0) {
    numerator *= digits_to_integer(numerator_str);
  }
  if ((division == "/") and (denominator_str.size() > 0)) {
    denominator *= digits_to_integer(denominator_str);
  }
  return rational(numerator, denominator);
}

/// return true if boost rational is used
#if USE_BOOST_1024_INT
bool use_boost_1024_int() { return true; }
#else
bool use_boost_1024_int() { return false; }
#endif