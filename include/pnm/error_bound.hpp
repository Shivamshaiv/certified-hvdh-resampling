#pragma once

#include "pnm/big_uint.hpp"

#include <string>

namespace pnm {

// An exact symbolic upper bound measured in units of 2^{-p}.  If strict is true,
// the represented assertion is epsilon < units; otherwise epsilon <= units.
// All current paper bounds are integral, so no floating-point arithmetic appears
// in the error ledger.
struct ErrorBound {
    BigUInt units;
    bool strict = false;

    [[nodiscard]] static ErrorBound exact_zero() { return {BigUInt{}, false}; }
    [[nodiscard]] static ErrorBound less_than(std::uint64_t value) {
        return {BigUInt(value), true};
    }
    [[nodiscard]] std::string to_string() const;
};

[[nodiscard]] ErrorBound add(ErrorBound lhs, const ErrorBound& rhs);
[[nodiscard]] ErrorBound scale(const ErrorBound& value, const BigUInt& factor);

}  // namespace pnm
