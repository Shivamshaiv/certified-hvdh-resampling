#pragma once

#include "pnm/multiplier.hpp"

#include <cstddef>
#include <string>
#include <utility>

namespace pnm {

struct DivisionTrace {
    std::size_t numerator_bits = 0U;
    std::size_t denominator_bits = 0U;
    std::size_t reciprocal_iterations = 0U;
    std::size_t final_corrections = 0U;
    std::size_t maximum_temporary_bits = 0U;
    bool quotient_remainder_identity = false;
    bool remainder_bound_holds = false;
    bool correction_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

struct SquareRootTrace {
    std::size_t input_bits = 0U;
    std::size_t newton_iterations = 0U;
    std::size_t final_corrections = 0U;
    std::size_t maximum_temporary_bits = 0U;
    bool floor_certificate_holds = false;
    bool iteration_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Exact quotient and remainder.  A fixed-size upper approximation to the
// denominator seeds a reciprocal Newton iteration; only the constant-size seed
// uses the transparent reference divider.  Every variable-size product crosses
// MultiplicationBackend.
[[nodiscard]] std::pair<BigUInt, BigUInt> div_mod_newton(
    const BigUInt& numerator,
    const BigUInt& denominator,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    DivisionTrace* trace = nullptr);

[[nodiscard]] BigUInt sqrt_floor_newton(
    const BigUInt& value,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    SquareRootTrace* trace = nullptr);

[[nodiscard]] BigUInt sqrt_ceil_newton(
    const BigUInt& value,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    SquareRootTrace* trace = nullptr);

}  // namespace pnm
