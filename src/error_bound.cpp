#include "pnm/error_bound.hpp"

namespace pnm {

std::string ErrorBound::to_string() const {
    if (units.is_zero() && !strict) {
        return "epsilon = 0";
    }
    return std::string("epsilon ") + (strict ? "< " : "<= ") + units.to_decimal();
}

ErrorBound add(ErrorBound lhs, const ErrorBound& rhs) {
    lhs.units += rhs.units;
    lhs.strict = lhs.strict || rhs.strict;
    return lhs;
}

ErrorBound scale(const ErrorBound& value, const BigUInt& factor) {
    if (value.units.is_zero() || factor.is_zero()) {
        return ErrorBound::exact_zero();
    }
    return {BigUInt::multiply_schoolbook(value.units, factor), value.strict};
}

}  // namespace pnm
