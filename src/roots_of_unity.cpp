#include "pnm/roots_of_unity.hpp"

#include "pnm/fast_arithmetic.hpp"

#include <bit>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* message) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(message);
    }
    return lhs + rhs;
}

[[nodiscard]] BigUInt ceil_half(BigUInt value) {
    const bool odd = value.bit(0U);
    value >>= 1U;
    if (odd) {
        value.add_small(1U);
    }
    return value;
}

struct PrimitiveInterval {
    BigUInt cosine_lower;
    BigUInt cosine_upper;
    BigUInt sine_lower;
    BigUInt sine_upper;
    std::size_t steps = 0U;
};

[[nodiscard]] PrimitiveInterval primitive_interval(
    std::size_t order,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    const BigUInt scale = BigUInt::power_of_two(precision);
    PrimitiveInterval interval{
        .cosine_lower = BigUInt{},
        .cosine_upper = BigUInt{},
        .sine_lower = scale,
        .sine_upper = scale,
        .steps = 0U,
    };

    std::size_t current_order = 4U;
    while (current_order < order) {
        // Q^2 (1+x/Q)/2 = Q(Q+x)/2.
        BigUInt cos_lower_radicand = scale + interval.cosine_lower;
        cos_lower_radicand <<= precision;
        cos_lower_radicand >>= 1U;
        BigUInt cos_upper_radicand = scale + interval.cosine_upper;
        cos_upper_radicand <<= precision;
        cos_upper_radicand = ceil_half(std::move(cos_upper_radicand));

        // sin(theta/2) is decreasing in cos(theta), so the endpoints reverse.
        BigUInt sin_lower_radicand = scale - interval.cosine_upper;
        sin_lower_radicand <<= precision;
        sin_lower_radicand >>= 1U;
        BigUInt sin_upper_radicand = scale - interval.cosine_lower;
        sin_upper_radicand <<= precision;
        sin_upper_radicand = ceil_half(std::move(sin_upper_radicand));

        interval.cosine_lower = sqrt_floor_newton(
            cos_lower_radicand, backend, counters);
        interval.cosine_upper = sqrt_ceil_newton(
            cos_upper_radicand, backend, counters);
        interval.sine_lower = sqrt_floor_newton(
            sin_lower_radicand, backend, counters);
        interval.sine_upper = sqrt_ceil_newton(
            sin_upper_radicand, backend, counters);
        current_order *= 2U;
        ++interval.steps;
    }
    return interval;
}

[[nodiscard]] SignedBigInt reduce_precision(SignedBigInt value,
                                            std::size_t shift) {
    value.truncate_right(shift);
    return value;
}

[[nodiscard]] BigUInt size_as_big(std::size_t value) {
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<std::uint64_t>::max())) {
            throw std::overflow_error("size_t does not fit the bigint constructor");
        }
    }
    return BigUInt(static_cast<std::uint64_t>(value));
}

}  // namespace

std::string RootTableTrace::summary() const {
    std::ostringstream out;
    out << "order=" << order << ", p=" << precision
        << ", work_p=" << work_precision
        << ", half_angle_steps=" << half_angle_steps
        << ", guard_attempts=" << guard_attempts
        << ", primitive_width=" << primitive_interval_width_units.to_decimal()
        << ", max_power_error=" << maximum_power_error_work_units.to_decimal()
        << ", guard=" << (guard_bound_holds ? "PASS" : "FAIL")
        << ", unit_disk=" << (all_outputs_in_unit_disk ? "PASS" : "FAIL")
        << ", output_error=" << output_error.to_string();
    return out.str();
}

std::vector<FixedComplex> power_of_two_root_table(
    std::size_t order,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    RootTableTrace* trace) {
    if (order < 4U || !std::has_single_bit(order)) {
        throw std::invalid_argument("root-table order must be a power of two >= 4");
    }
    if (precision < 8U) {
        throw std::invalid_argument("root-table precision must be at least eight bits");
    }

    const std::size_t order_log = static_cast<std::size_t>(std::countr_zero(order));
    std::size_t guard = checked_add(order_log, 12U, "root guard precision overflow");

    for (std::size_t attempt = 1U; attempt <= 8U; ++attempt) {
        const std::size_t work_precision = checked_add(
            precision, guard, "root work precision overflow");
        const PrimitiveInterval interval = primitive_interval(
            order, work_precision, backend, counters);
        BigUInt cosine_width = interval.cosine_upper - interval.cosine_lower;
        BigUInt sine_width = interval.sine_upper - interval.sine_lower;
        BigUInt primitive_error = cosine_width + sine_width;

        const BigUInt scale = BigUInt::power_of_two(work_precision);
        FixedComplex primitive(
            work_precision,
            SignedBigInt(1, interval.cosine_lower),
            SignedBigInt(1, interval.sine_lower));
        if (!primitive.is_in_closed_unit_disk(backend, counters)) {
            throw std::logic_error("inner half-angle root escaped the unit disk");
        }

        std::vector<FixedComplex> high_precision;
        high_precision.reserve(order);
        high_precision.emplace_back(
            work_precision, SignedBigInt(1, scale), SignedBigInt{});
        for (std::size_t exponent = 1U; exponent < order; ++exponent) {
            high_precision.push_back(high_precision.back().multiply_round(
                primitive, backend, counters));
            if (!high_precision.back().is_in_closed_unit_disk(backend, counters)) {
                throw std::logic_error("root power escaped the unit disk");
            }
        }

        // e_j <= j(e_primitive+2), by Corollary 2.10 and induction.
        BigUInt per_power = primitive_error;
        per_power.add_small(2U);
        BigUInt maximum_power_error = backend.multiply(
            per_power, size_as_big(order - 1U), counters);
        const BigUInt half_guard_unit = BigUInt::power_of_two(guard - 1U);
        if (maximum_power_error >= half_guard_unit) {
            guard = checked_add(guard, 8U, "root guard precision overflow");
            continue;
        }

        std::vector<FixedComplex> output;
        output.reserve(order);
        bool all_in_disk = true;
        for (const auto& value : high_precision) {
            output.emplace_back(
                precision,
                reduce_precision(value.real_scaled(), guard),
                reduce_precision(value.imag_scaled(), guard));
            all_in_disk = all_in_disk &&
                          output.back().is_in_closed_unit_disk(backend, counters);
        }
        if (!all_in_disk) {
            throw std::logic_error("precision-reduced root escaped the unit disk");
        }

        RootTableTrace local{
            .order = order,
            .precision = precision,
            .work_precision = work_precision,
            .half_angle_steps = interval.steps,
            .guard_attempts = attempt,
            .primitive_interval_width_units = std::move(primitive_error),
            .maximum_power_error_work_units = std::move(maximum_power_error),
            .guard_bound_holds = true,
            .all_outputs_in_unit_disk = true,
            .output_error = ErrorBound::less_than(2U),
        };
        if (trace != nullptr) {
            *trace = std::move(local);
        }
        return output;
    }
    throw std::logic_error("failed to certify root table at bounded guard precision");
}

}  // namespace pnm
