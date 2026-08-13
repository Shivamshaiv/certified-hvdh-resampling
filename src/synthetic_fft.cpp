#include "pnm/synthetic_fft.hpp"

#include <bit>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_double(std::size_t value) {
    if (value > std::numeric_limits<std::size_t>::max() / 2U) {
        throw std::overflow_error("2r overflows size_t");
    }
    return 2U * value;
}

void verify_input_shape(const std::vector<SyntheticRingElement>& input) {
    if (input.empty() || !std::has_single_bit(input.size())) {
        throw std::invalid_argument("synthetic FFT length must be a positive power of two");
    }
    const std::size_t precision = input.front().precision();
    const std::size_t r = input.front().dimension();
    if (r < 2U || !std::has_single_bit(r)) {
        throw std::invalid_argument("synthetic FFT ring dimension must be a power of two >= 2");
    }
    const std::size_t two_r = checked_double(r);
    if (input.size() > two_r || two_r % input.size() != 0U) {
        throw std::invalid_argument("synthetic FFT length must divide 2r");
    }
    for (const auto& value : input) {
        if (value.precision() != precision || value.dimension() != r) {
            throw std::invalid_argument("synthetic FFT input shapes do not match");
        }
    }
}

[[nodiscard]] SyntheticRingElement half_ring(const SyntheticRingElement& lhs,
                                              const SyntheticRingElement& rhs,
                                              bool subtract,
                                              CostCounters* counters) {
    std::vector<FixedComplex> coefficients;
    coefficients.reserve(lhs.dimension());
    for (std::size_t index = 0U; index < lhs.dimension(); ++index) {
        coefficients.push_back(lhs.coefficient(index).half_add_round(
            rhs.coefficient(index), subtract, counters));
    }
    return SyntheticRingElement(lhs.precision(), std::move(coefficients));
}

[[nodiscard]] FixedComplex signed_copy(const FixedComplex& value, bool negate) {
    SignedBigInt real = value.real_scaled();
    SignedBigInt imag = value.imag_scaled();
    if (negate) {
        real.negate();
        imag.negate();
    }
    return FixedComplex(value.precision(), std::move(real), std::move(imag));
}

[[nodiscard]] SyntheticRingElement multiply_by_y_power(const SyntheticRingElement& value,
                                                        std::size_t exponent) {
    const std::size_t r = value.dimension();
    const std::size_t two_r = checked_double(r);
    exponent %= two_r;

    std::vector<FixedComplex> output;
    output.reserve(r);
    for (std::size_t index = 0U; index < r; ++index) {
        output.emplace_back(value.precision(), SignedBigInt{}, SignedBigInt{});
    }

    for (std::size_t source = 0U; source < r; ++source) {
        std::size_t target = source + exponent;
        if (target >= two_r) {
            target -= two_r;
        }
        const bool negate = target >= r;
        if (negate) {
            target -= r;
        }
        output[target] = signed_copy(value.coefficient(source), negate);
    }
    return SyntheticRingElement(value.precision(), std::move(output));
}

[[nodiscard]] std::vector<SyntheticRingElement> transform_recursive(
    const std::vector<SyntheticRingElement>& input,
    bool inverse,
    CostCounters* counters,
    SyntheticFftTrace* trace) {
    const std::size_t t = input.size();
    if (t == 1U) {
        return input;
    }

    const std::size_t half = t / 2U;
    const std::size_t r = input.front().dimension();
    const std::size_t two_r = checked_double(r);
    const std::size_t root_step = two_r / t;

    std::vector<SyntheticRingElement> even_inputs;
    std::vector<SyntheticRingElement> odd_inputs;
    even_inputs.reserve(half);
    odd_inputs.reserve(half);

    for (std::size_t k = 0U; k < half; ++k) {
        even_inputs.push_back(half_ring(input[k], input[k + half], false, counters));
        SyntheticRingElement difference =
            half_ring(input[k], input[k + half], true, counters);

        const std::size_t positive_exponent = root_step * k;  // strictly below r
        const std::size_t exponent =
            (inverse || positive_exponent == 0U) ? positive_exponent
                                                 : two_r - positive_exponent;
        odd_inputs.push_back(multiply_by_y_power(difference, exponent));
    }

    if (trace != nullptr) {
        trace->butterflies += half;
        trace->ring_half_operations += t;
        trace->coordinate_half_rounds += t * r;
        trace->twiddle_rotations += half;
        trace->twiddle_coefficient_moves += half * r;
    }

    auto even_outputs = transform_recursive(even_inputs, inverse, counters, trace);
    auto odd_outputs = transform_recursive(odd_inputs, inverse, counters, trace);

    std::vector<SyntheticRingElement> output;
    output.reserve(t);
    for (std::size_t index = 0U; index < half; ++index) {
        output.push_back(std::move(even_outputs[index]));
        output.push_back(std::move(odd_outputs[index]));
    }
    if (trace != nullptr) {
        trace->interleave_ring_moves += t;
    }
    return output;
}

}  // namespace

std::string SyntheticFftTrace::summary() const {
    std::ostringstream out;
    out << "t=" << transform_length << ", r=" << ring_dimension << ", p=" << precision
        << ", stages=" << stages << ", butterflies=" << butterflies
        << ", ring_half_operations=" << ring_half_operations
        << ", coordinate_half_rounds=" << coordinate_half_rounds
        << ", twiddle_rotations=" << twiddle_rotations
        << ", twiddle_coefficient_moves=" << twiddle_coefficient_moves
        << ", interleave_ring_moves=" << interleave_ring_moves
        << ", error=" << error_bound.to_string();
    return out.str();
}

std::vector<SyntheticRingElement> synthetic_fft_normalized(
    const std::vector<SyntheticRingElement>& input,
    bool inverse,
    CostCounters* counters,
    SyntheticFftTrace* trace) {
    verify_input_shape(input);
    const std::size_t stages = static_cast<std::size_t>(std::countr_zero(input.size()));

    SyntheticFftTrace local_trace{
        .transform_length = input.size(),
        .ring_dimension = input.front().dimension(),
        .precision = input.front().precision(),
        .stages = stages,
        .butterflies = 0U,
        .ring_half_operations = 0U,
        .coordinate_half_rounds = 0U,
        .twiddle_rotations = 0U,
        .twiddle_coefficient_moves = 0U,
        .interleave_ring_moves = 0U,
        .error_bound = {BigUInt(static_cast<std::uint64_t>(stages)), false},
    };
    auto output = transform_recursive(input, inverse, counters, &local_trace);
    if (trace != nullptr) {
        *trace = std::move(local_trace);
    }
    return output;
}

}  // namespace pnm
