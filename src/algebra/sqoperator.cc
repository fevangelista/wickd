#include <stdexcept>

#include <fmt/core.h>

#include "sqoperator.h"

bool SQOperator::normal_ordered_less(SQOperator const &other) const {
  // Here we compare the operators in the following order:
  // 1. quasi-particle creation operators go to the left of quasi-particle
  // annihilation operators
  if (is_quasiparticle_creation() != other.is_quasiparticle_creation()) {
    return is_quasiparticle_creation();
  }
  // 2. if both operators are quasi-particle creation or annihilation operators,
  // then we compare the space and the index. The space is compared in the
  // reverse order for quasi-particle annihilation operators.
  return is_quasiparticle_creation() ? index() < other.index()
                                     : other.index() < index();
}

std::string SQOperator::str() const {
  return fmt::format("{}{}({})", op_symbol(), is_creation() ? '+' : '-',
                     index().str());
}

std::string SQOperator::latex() const {
  return fmt::format("\\hat{{{}}}{}{{{}}}", op_symbol(),
                     is_creation() ? '^' : '_', index().latex());
}

SQOperator SQOperator::adjoint() const {
  using enum SQOperatorType;
  return SQOperator(is_creation() ? Annihilation : Creation, index());
}

scalar_t SQOperator::commutator_factor(const SQOperator &other) const {
  // swapping two operators gives a minus sign only if they are both fermions
  const bool are_fermions = field_type() == FieldType::Fermion and
                            other.field_type() == FieldType::Fermion;
  return scalar_t(are_fermions ? -1 : 1);
}

std::string SQOperator::compile(const std::string &) const {
  throw std::runtime_error(
      "SQOperator::compile() - Operation does not make sense");
}

SQOperator make_sqoperator(const std::string &index, SQOperatorType type) {
  return SQOperator(type, make_index_from_str(index));
}

std::ostream &operator<<(std::ostream &os, const SQOperator &op) {
  return os << op.str();
}
