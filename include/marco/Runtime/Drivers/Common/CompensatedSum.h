#ifndef MARCO_RUNTIME_DRIVERS_COMMON_COMPENSATEDSUM_H
#define MARCO_RUNTIME_DRIVERS_COMMON_COMPENSATEDSUM_H

#include <type_traits>

namespace marco::runtime {
/// Sum of a sequence of values, computed with the Kahan compensated summation.
/// The rounding error of each addition is kept apart and subtracted from the
/// next value, so that the error of the result doesn't grow with the number of
/// additions, but stays within a few ulps. With the integer types, whose
/// additions are exact, the compensation is always zero.
template <typename T>
class CompensatedSum {
  static_assert(std::is_arithmetic_v<T>,
                "The compensated sum requires an arithmetic type");

public:
  CompensatedSum(T value = T{}) : sum(value), compensation(T{}) {}

  /// Set the value of the sum, discarding the accumulated error.
  CompensatedSum &operator=(T value) {
    sum = value;
    compensation = T{};
    return *this;
  }

  operator T() const { return sum; }

  CompensatedSum operator+(T value) const {
    CompensatedSum result = *this;
    result += value;
    return result;
  }

  CompensatedSum &operator+=(T value) {
    T compensatedValue = value - compensation;
    T result = sum + compensatedValue;

    // The part of the compensated value lost by the rounding of the result.
    compensation = (result - sum) - compensatedValue;
    sum = result;
    return *this;
  }

private:
  T sum;
  T compensation;
};
} // namespace marco::runtime

#endif // MARCO_RUNTIME_DRIVERS_COMMON_COMPENSATEDSUM_H
