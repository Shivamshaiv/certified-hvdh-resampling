#pragma once

#include "pnm/complex_tensor.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

struct RootTableTrace {
    std::size_t order = 0U;
    std::size_t precision = 0U;
    std::size_t work_precision = 0U;
    std::size_t half_angle_steps = 0U;
    std::size_t guard_attempts = 0U;
    BigUInt primitive_interval_width_units;
    BigUInt maximum_power_error_work_units;
    bool guard_bound_holds = false;
    bool all_outputs_in_unit_disk = false;
    ErrorBound output_error = ErrorBound::less_than(2U);

    [[nodiscard]] std::string summary() const;
};

// Returns approximations to exp(2*pi*i*j/order), 0 <= j < order.  The order
// must be a power of two at least four.  No host floating-point or
// transcendental routine is used: the primitive root is enclosed by nested
// half-angle square-root intervals, and all powers are formed at guard
// precision through FixedComplex::multiply_round.
[[nodiscard]] std::vector<FixedComplex> power_of_two_root_table(
    std::size_t order,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    RootTableTrace* trace = nullptr);

}  // namespace pnm
