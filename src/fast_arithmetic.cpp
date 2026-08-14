#include "pnm/fast_arithmetic.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace pnm {
namespace {

void note_bits(std::size_t& maximum, const BigUInt& value) {
    maximum = std::max(maximum, value.bit_length());
}

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* message) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(message);
    }
    return lhs + rhs;
}

[[nodiscard]] std::size_t ceil_log2(std::size_t value) {
    return value <= 1U ? 0U : std::bit_width(value - 1U);
}

[[nodiscard]] BigUInt reciprocal_seed(const BigUInt& denominator,
                                      std::size_t denominator_bits,
                                      std::size_t scale_bits) {
    constexpr std::size_t kHighBits = 60U;
    const std::size_t shift = denominator_bits > kHighBits
                                  ? denominator_bits - kHighBits
                                  : 0U;
    BigUInt high = denominator.shifted_right(shift);
    if (shift != 0U && !denominator.extract_bits(0U, shift).is_zero()) {
        high.add_small(1U);  // ceil(D/2^shift), so the seed is an under-estimate.
    }
    const std::size_t seed_numerator_bits = scale_bits - shift;
    return BigUInt::div_mod(BigUInt::power_of_two(seed_numerator_bits), high).first;
}

}  // namespace

std::string DivisionTrace::summary() const {
    std::ostringstream out;
    out << "n_bits=" << numerator_bits << ", d_bits=" << denominator_bits
        << ", reciprocal_iterations=" << reciprocal_iterations
        << ", corrections=" << final_corrections
        << ", max_bits=" << maximum_temporary_bits
        << ", identity=" << (quotient_remainder_identity ? "PASS" : "FAIL")
        << ", remainder=" << (remainder_bound_holds ? "PASS" : "FAIL")
        << ", correction_bound=" << (correction_bound_holds ? "PASS" : "FAIL");
    return out.str();
}

std::string SquareRootTrace::summary() const {
    std::ostringstream out;
    out << "bits=" << input_bits << ", iterations=" << newton_iterations
        << ", corrections=" << final_corrections
        << ", max_bits=" << maximum_temporary_bits
        << ", floor=" << (floor_certificate_holds ? "PASS" : "FAIL")
        << ", iteration_bound=" << (iteration_bound_holds ? "PASS" : "FAIL");
    return out.str();
}

std::pair<BigUInt, BigUInt> div_mod_newton(
    const BigUInt& numerator,
    const BigUInt& denominator,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    DivisionTrace* trace) {
    if (denominator.is_zero()) {
        throw std::domain_error("division by zero");
    }

    DivisionTrace local;
    local.numerator_bits = numerator.bit_length();
    local.denominator_bits = denominator.bit_length();
    note_bits(local.maximum_temporary_bits, numerator);
    note_bits(local.maximum_temporary_bits, denominator);

    if (numerator < denominator) {
        local.quotient_remainder_identity = true;
        local.remainder_bound_holds = true;
        local.correction_bound_holds = true;
        if (trace != nullptr) {
            *trace = local;
        }
        return {BigUInt{}, numerator};
    }

    const std::size_t seed_scale = checked_add(
        local.denominator_bits, 30U, "reciprocal seed scale overflow");
    const std::size_t final_scale = std::max(
        seed_scale,
        checked_add(local.numerator_bits, 4U, "reciprocal final scale overflow"));
    std::size_t scale_bits = seed_scale;
    BigUInt reciprocal = reciprocal_seed(
        denominator, local.denominator_bits, seed_scale);
    note_bits(local.maximum_temporary_bits, reciprocal);

    while (scale_bits < final_scale) {
        const std::size_t correct_fraction_bits = scale_bits - local.denominator_bits;
        const std::size_t next_fraction_bits = std::min(
            final_scale - local.denominator_bits,
            checked_add(correct_fraction_bits,
                        std::max<std::size_t>(correct_fraction_bits, 1U),
                        "reciprocal precision overflow"));
        const std::size_t next_scale = checked_add(
            local.denominator_bits,
            next_fraction_bits,
            "reciprocal scale overflow");
        reciprocal <<= next_scale - scale_bits;

        const BigUInt denominator_times_reciprocal = backend.multiply(
            denominator, reciprocal, counters);
        BigUInt twice_scale = BigUInt::power_of_two(next_scale + 1U);
        if (denominator_times_reciprocal > twice_scale) {
            throw std::logic_error("reciprocal Newton iterate escaped its lower bound");
        }
        twice_scale -= denominator_times_reciprocal;
        BigUInt product = backend.multiply(reciprocal, twice_scale, counters);
        reciprocal = product.shifted_right(next_scale);
        scale_bits = next_scale;
        ++local.reciprocal_iterations;
        note_bits(local.maximum_temporary_bits, denominator_times_reciprocal);
        note_bits(local.maximum_temporary_bits, product);
        note_bits(local.maximum_temporary_bits, reciprocal);
    }

    BigUInt quotient_product = backend.multiply(numerator, reciprocal, counters);
    BigUInt quotient = quotient_product.shifted_right(final_scale);
    BigUInt reconstructed = backend.multiply(quotient, denominator, counters);
    while (reconstructed > numerator) {
        if (quotient.is_zero()) {
            throw std::logic_error("reciprocal quotient underflow correction failed");
        }
        quotient -= BigUInt(1U);
        reconstructed -= denominator;
        ++local.final_corrections;
    }
    BigUInt remainder = numerator - reconstructed;
    while (remainder >= denominator) {
        quotient.add_small(1U);
        remainder -= denominator;
        ++local.final_corrections;
    }

    const BigUInt verify_product = backend.multiply(quotient, denominator, counters);
    local.quotient_remainder_identity = verify_product + remainder == numerator;
    local.remainder_bound_holds = remainder < denominator;
    // The four guard bits plus a 60-bit lower seed make this very conservative.
    local.correction_bound_holds = local.final_corrections <= 4U;
    if (!local.quotient_remainder_identity || !local.remainder_bound_holds ||
        !local.correction_bound_holds) {
        throw std::logic_error("reciprocal-Newton division certificate failed: " +
                               local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return {std::move(quotient), std::move(remainder)};
}

BigUInt sqrt_floor_newton(
    const BigUInt& value,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    SquareRootTrace* trace) {
    SquareRootTrace local;
    local.input_bits = value.bit_length();
    note_bits(local.maximum_temporary_bits, value);
    if (value.is_zero()) {
        local.floor_certificate_holds = true;
        local.iteration_bound_holds = true;
        if (trace != nullptr) {
            *trace = local;
        }
        return BigUInt{};
    }

    BigUInt current = BigUInt::power_of_two((local.input_bits + 1U) / 2U);
    const std::size_t iteration_bound = checked_add(
        2U, ceil_log2(checked_add(local.input_bits, 1U, "sqrt bit bound overflow")),
        "sqrt iteration bound overflow");
    for (;;) {
        DivisionTrace division_trace;
        BigUInt quotient = div_mod_newton(
            value, current, backend, counters, &division_trace).first;
        BigUInt next = current + quotient;
        next >>= 1U;
        ++local.newton_iterations;
        note_bits(local.maximum_temporary_bits, quotient);
        note_bits(local.maximum_temporary_bits, next);
        if (next >= current) {
            break;
        }
        current = std::move(next);
        if (local.newton_iterations > iteration_bound + 2U) {
            throw std::logic_error("integer square-root Newton iteration did not contract");
        }
    }

    BigUInt square = backend.multiply(current, current, counters);
    while (square > value) {
        current -= BigUInt(1U);
        square = backend.multiply(current, current, counters);
        ++local.final_corrections;
    }
    BigUInt successor = current;
    successor.add_small(1U);
    BigUInt successor_square = backend.multiply(successor, successor, counters);
    while (successor_square <= value) {
        current = std::move(successor);
        square = successor_square;
        successor = current;
        successor.add_small(1U);
        successor_square = backend.multiply(successor, successor, counters);
        ++local.final_corrections;
    }

    local.floor_certificate_holds = square <= value && value < successor_square;
    local.iteration_bound_holds = local.newton_iterations <= iteration_bound + 2U;
    if (!local.floor_certificate_holds || !local.iteration_bound_holds ||
        local.final_corrections > 2U) {
        throw std::logic_error("integer Newton square-root certificate failed: " +
                               local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return current;
}

BigUInt sqrt_ceil_newton(
    const BigUInt& value,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    SquareRootTrace* trace) {
    SquareRootTrace local;
    BigUInt floor = sqrt_floor_newton(value, backend, counters, &local);
    const BigUInt square = backend.multiply(floor, floor, counters);
    if (square != value) {
        floor.add_small(1U);
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return floor;
}

}  // namespace pnm
