#include "pnm/integer_reduction.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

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

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] std::size_t ceil_divide(std::size_t numerator,
                                      std::size_t denominator) {
    if (denominator == 0U) {
        throw std::invalid_argument("division by zero in Section 5 profile");
    }
    return numerator / denominator + (numerator % denominator == 0U ? 0U : 1U);
}

[[nodiscard]] std::size_t encode_coordinates(
    const std::vector<std::size_t>& coordinates,
    const std::vector<std::size_t>& shape) {
    if (coordinates.size() != shape.size()) {
        throw std::invalid_argument("Section 5 coordinate rank mismatch");
    }
    std::size_t flat = 0U;
    for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
        if (coordinates[axis] >= shape[axis]) {
            throw std::invalid_argument("Section 5 coordinate out of range");
        }
        flat = checked_add(
            checked_multiply(flat, shape[axis], "Section 5 tensor index overflow"),
            coordinates[axis],
            "Section 5 tensor index overflow");
    }
    return flat;
}

[[nodiscard]] bool pairwise_coprime(const std::vector<std::size_t>& shape) {
    for (std::size_t i = 0U; i < shape.size(); ++i) {
        for (std::size_t j = i + 1U; j < shape.size(); ++j) {
            if (std::gcd(shape[i], shape[j]) != 1U) {
                return false;
            }
        }
    }
    return true;
}

struct CoefficientRecord {
    std::size_t label = 0U;
    BigUInt coefficient;
};

[[nodiscard]] std::vector<CoefficientRecord> merge_sort_records(
    std::vector<CoefficientRecord> input,
    std::size_t& comparisons,
    std::size_t& moves) {
    if (input.size() <= 1U) {
        moves = checked_add(moves, input.size(), "Section 5 layout move overflow");
        return input;
    }
    const std::size_t middle = input.size() / 2U;
    std::vector<CoefficientRecord> left(
        std::make_move_iterator(input.begin()),
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)));
    std::vector<CoefficientRecord> right(
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)),
        std::make_move_iterator(input.end()));
    left = merge_sort_records(std::move(left), comparisons, moves);
    right = merge_sort_records(std::move(right), comparisons, moves);
    std::vector<CoefficientRecord> output;
    output.reserve(input.size());
    std::size_t i = 0U;
    std::size_t j = 0U;
    while (i < left.size() && j < right.size()) {
        ++comparisons;
        if (left[i].label <= right[j].label) {
            output.push_back(std::move(left[i++]));
        } else {
            output.push_back(std::move(right[j++]));
        }
        ++moves;
    }
    while (i < left.size()) {
        output.push_back(std::move(left[i++]));
        ++moves;
    }
    while (j < right.size()) {
        output.push_back(std::move(right[j++]));
        ++moves;
    }
    return output;
}

[[nodiscard]] std::vector<std::size_t> agarwal_cooley_labels(
    const std::vector<std::size_t>& shape) {
    const std::size_t total = tensor_size_checked(shape);
    std::vector<std::size_t> labels(total);
    std::vector<bool> seen(total, false);
    for (std::size_t exponent = 0U; exponent < total; ++exponent) {
        std::vector<std::size_t> coordinates;
        coordinates.reserve(shape.size());
        for (const std::size_t modulus : shape) {
            coordinates.push_back(exponent % modulus);
        }
        const std::size_t label = encode_coordinates(coordinates, shape);
        if (seen[label]) {
            throw std::logic_error("Agarwal--Cooley labels are not injective");
        }
        seen[label] = true;
        labels[exponent] = label;
    }
    return labels;
}

[[nodiscard]] ComplexTensor arrange_integer_polynomial(
    const BigUInt& value,
    std::size_t chunks,
    const IntegerMultiplicationProfile& profile,
    const std::vector<std::size_t>& labels,
    std::size_t& comparisons,
    std::size_t& moves) {
    const std::size_t source_points = labels.size();
    std::vector<CoefficientRecord> records;
    records.reserve(source_points);
    for (std::size_t exponent = 0U; exponent < source_points; ++exponent) {
        BigUInt coefficient;
        if (exponent < chunks) {
            coefficient = value.extract_bits(
                checked_multiply(exponent,
                                 profile.chunk_bits,
                                 "chunk offset overflow"),
                profile.chunk_bits);
        }
        records.push_back(CoefficientRecord{labels[exponent], std::move(coefficient)});
    }
    records = merge_sort_records(std::move(records), comparisons, moves);

    std::vector<FixedComplex> tensor_values;
    tensor_values.reserve(source_points);
    const std::size_t scale_shift = profile.precision - profile.chunk_bits;
    for (std::size_t index = 0U; index < records.size(); ++index) {
        if (records[index].label != index) {
            throw std::logic_error("Agarwal--Cooley forward sort is not a bijection");
        }
        BigUInt scaled = std::move(records[index].coefficient);
        scaled <<= scale_shift;
        tensor_values.emplace_back(
            profile.precision,
            SignedBigInt(1, std::move(scaled)),
            SignedBigInt{});
        ++moves;
    }
    return ComplexTensor(profile.source_shape, std::move(tensor_values));
}

[[nodiscard]] SignedBigInt multiply_coordinate_by_source_size(
    const SignedBigInt& coordinate,
    const BigUInt& source_size,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    if (coordinate.is_zero()) {
        return SignedBigInt{};
    }
    return SignedBigInt(
        coordinate.sign(),
        backend.multiply(coordinate.magnitude(), source_size, counters));
}

[[nodiscard]] SignedBigInt round_signed_power_of_two(
    SignedBigInt value,
    std::size_t shift) {
    if (value.is_zero() || shift == 0U) {
        return value;
    }
    BigUInt magnitude = value.magnitude();
    magnitude += BigUInt::power_of_two(shift - 1U);
    magnitude >>= shift;
    return SignedBigInt(value.sign(), std::move(magnitude));
}

[[nodiscard]] std::vector<BigUInt> recover_polynomial_coefficients(
    const ComplexTensor& approximation,
    const IntegerMultiplicationProfile& profile,
    const std::vector<std::size_t>& labels,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t& comparisons,
    std::size_t& moves,
    bool& imag_zero,
    bool& nonnegative,
    std::size_t& maximum_bits) {
    const BigUInt source_size(static_cast<std::uint64_t>(approximation.size()));
    const std::size_t recovery_shift = profile.precision - checked_multiply(
        2U, profile.chunk_bits, "recovery shift overflow");
    std::vector<std::size_t> inverse_label(labels.size());
    for (std::size_t exponent = 0U; exponent < labels.size(); ++exponent) {
        inverse_label[labels[exponent]] = exponent;
    }

    std::vector<CoefficientRecord> records;
    records.reserve(approximation.size());
    imag_zero = true;
    nonnegative = true;
    maximum_bits = 0U;
    for (std::size_t tensor_index = 0U;
         tensor_index < approximation.size();
         ++tensor_index) {
        SignedBigInt real = multiply_coordinate_by_source_size(
            approximation.value(tensor_index).real_scaled(),
            source_size,
            backend,
            counters);
        SignedBigInt imag = multiply_coordinate_by_source_size(
            approximation.value(tensor_index).imag_scaled(),
            source_size,
            backend,
            counters);
        real = round_signed_power_of_two(std::move(real), recovery_shift);
        imag = round_signed_power_of_two(std::move(imag), recovery_shift);
        imag_zero = imag_zero && imag.is_zero();
        nonnegative = nonnegative && real.sign() >= 0;
        BigUInt coefficient = real.sign() < 0 ? BigUInt{} : real.magnitude();
        maximum_bits = std::max(maximum_bits, coefficient.bit_length());
        records.push_back(CoefficientRecord{
            inverse_label[tensor_index], std::move(coefficient)});
    }
    records = merge_sort_records(std::move(records), comparisons, moves);
    std::vector<BigUInt> coefficients;
    coefficients.reserve(records.size());
    for (std::size_t index = 0U; index < records.size(); ++index) {
        if (records[index].label != index) {
            throw std::logic_error("Agarwal--Cooley inverse sort is not a bijection");
        }
        coefficients.push_back(std::move(records[index].coefficient));
        ++moves;
    }
    return coefficients;
}

[[nodiscard]] bool validate_profile(
    const IntegerMultiplicationProfile& profile,
    const ResidualGaussianTensorOptions* residual_options) {
    // `theorem_profile` is not caller-authenticated metadata.  No materialized
    // theorem-sized execution profile exists in this program yet, so accepting
    // `true` here would let a caller forge the most important claim bit simply
    // by copying a reduced profile.  The symbolic Section-5 theorem certificate
    // remains a separate API until a source-refined profile constructor exists.
    if (profile.chunk_bits >
        std::numeric_limits<std::size_t>::max() / 3U) {
        return false;
    }
    const std::size_t twice_chunk_bits = 2U * profile.chunk_bits;
    if (profile.theorem_profile || profile.source_shape.size() < 2U ||
        profile.source_shape.size() != profile.target_shape.size() ||
        profile.chunk_bits == 0U || profile.precision <= twice_chunk_bits ||
        profile.precision <= 100U ||
        profile.alpha < 2U || !pairwise_coprime(profile.source_shape)) {
        return false;
    }
    if (residual_options != nullptr &&
        (residual_options->band_widths.size() != profile.source_shape.size() ||
         residual_options->maximum_neumann_terms == 0U)) {
        return false;
    }
    if (profile.alpha > std::numeric_limits<std::size_t>::max() / profile.alpha) {
        return false;
    }
    const std::size_t alpha_square = profile.alpha * profile.alpha;
    if (alpha_square >= profile.precision) {
        return false;
    }
    for (std::size_t axis = 0U; axis < profile.source_shape.size(); ++axis) {
        const std::size_t source = profile.source_shape[axis];
        const std::size_t target = profile.target_shape[axis];
        if (source < 2U || source >= target || (source & 1U) == 0U ||
            target < 4U || !std::has_single_bit(target) ||
            static_cast<std::size_t>(std::bit_width(target)) >
                profile.precision ||
            target > profile.target_shape.back() ||
            profile.target_shape.back() % target != 0U ||
            std::gcd(source, target) != 1U) {
            return false;
        }
        if (residual_options == nullptr) {
            BigUInt alpha_fourth(static_cast<std::uint64_t>(alpha_square));
            alpha_fourth = BigUInt::multiply_schoolbook(
                alpha_fourth, alpha_fourth);
            BigUInt lhs = BigUInt::multiply_schoolbook(
                alpha_fourth,
                BigUInt(static_cast<std::uint64_t>(target - source)));
            BigUInt rhs = BigUInt::multiply_schoolbook(
                BigUInt(static_cast<std::uint64_t>(profile.precision)),
                BigUInt(static_cast<std::uint64_t>(source)));
            if (lhs <= rhs) {
                return false;
            }
        } else {
            const std::size_t width = residual_options->band_widths[axis];
            const BigUInt decay_lhs = BigUInt::multiply_schoolbook(
                BigUInt(static_cast<std::uint64_t>(alpha_square)),
                BigUInt(static_cast<std::uint64_t>(target - source)));
            if (width > (source - 1U) / 2U ||
                decay_lhs < BigUInt(static_cast<std::uint64_t>(source))) {
                return false;
            }
        }
    }
    const std::size_t gamma = checked_multiply(
        checked_multiply(2U, profile.source_shape.size(), "gamma overflow"),
        alpha_square,
        "gamma overflow");
    return gamma <= profile.precision;
}

}  // namespace

std::string IntegerReductionTrace::summary() const {
    std::ostringstream out;
    out << "profile=" << profile.name << ", n=" << input_bits
        << ", chunks=" << chunks << ", S=" << source_points
        << ", T=" << target_points << ", r=" << ring_dimension
        << ", no_wrap=" << (no_cyclic_wrap ? "PASS" : "FAIL")
        << ", quarter_error="
        << (quarter_error_certificate_holds ? "PASS" : "FAIL")
        << ", coefficient_bits=" << maximum_recovered_coefficient_bits
        << ", reconstruction="
        << (reconstruction_certificate_holds ? "PASS" : "FAIL");
    return out.str();
}

IntegerMultiplicationProfile executable_section_5_profile() {
    return IntegerMultiplicationProfile{
        .source_shape = {5U, 7U},
        .target_shape = {8U, 8U},
        .alpha = 7U,
        .precision = 256U,
        .chunk_bits = 8U,
        .theorem_profile = false,
        .name = "executable-section-5-small",
    };
}

IntegerMultiplicationProfile executable_section_5_residual_profile() {
    return IntegerMultiplicationProfile{
        .source_shape = {5U, 7U},
        .target_shape = {8U, 16U},
        .alpha = 2U,
        .precision = 256U,
        .chunk_bits = 8U,
        .theorem_profile = false,
        .name = "executable-section-5-residual-relaxed",
    };
}

ResidualGaussianTensorOptions executable_section_5_residual_options() {
    return ResidualGaussianTensorOptions{
        .band_widths = {2U, 3U},
        .inverse_radius_budget_units = BigUInt(8192U),
        .maximum_neumann_terms = 16U,
    };
}

BigUInt multiply_via_section_5(
    const BigUInt& lhs,
    const BigUInt& rhs,
    const IntegerMultiplicationProfile& profile,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    IntegerReductionTrace* trace,
    const ResidualGaussianTensorOptions* residual_options) {
    const bool profile_holds = validate_profile(profile, residual_options);
    if (!profile_holds) {
        throw std::invalid_argument("invalid Proposition 5.4 profile");
    }
    const std::size_t input_bits = std::max(lhs.bit_length(), rhs.bit_length());
    const std::size_t effective_bits = std::max<std::size_t>(1U, input_bits);
    const std::size_t chunks = ceil_divide(effective_bits, profile.chunk_bits);
    const std::size_t source_points = tensor_size_checked(profile.source_shape);
    const std::size_t target_points = tensor_size_checked(profile.target_shape);
    const std::size_t twice_chunks = checked_multiply(
        2U, chunks, "polynomial degree overflow");
    // chunks >= 1, so the literal 2N-2 formula is safe.
    const std::size_t polynomial_degree = twice_chunks - 2U;
    const bool no_wrap = polynomial_degree < source_points;
    if (!no_wrap) {
        throw std::invalid_argument(
            "profile tensor is too small for the input polynomial product");
    }

    const auto labels = agarwal_cooley_labels(profile.source_shape);
    std::size_t forward_comparisons = 0U;
    std::size_t forward_moves = 0U;
    ComplexTensor left_tensor = arrange_integer_polynomial(
        lhs,
        chunks,
        profile,
        labels,
        forward_comparisons,
        forward_moves);
    ComplexTensor right_tensor = arrange_integer_polynomial(
        rhs,
        chunks,
        profile,
        labels,
        forward_comparisons,
        forward_moves);

    CostCounters convolution_counters;
    CoprimeConvolutionTrace convolution_trace;
    ComplexTensor approximation = coprime_tensor_convolution_normalized(
        left_tensor,
        right_tensor,
        profile.target_shape,
        profile.alpha,
        backend,
        &convolution_counters,
        &convolution_trace,
        residual_options);

    BigUInt recovery_scale(static_cast<std::uint64_t>(source_points));
    recovery_scale <<= checked_multiply(
        2U, profile.chunk_bits, "recovery scale shift overflow");
    BigUInt quarter_lhs = backend.multiply(
        convolution_trace.output_error.units,
        recovery_scale,
        nullptr);
    quarter_lhs.multiply_small(4U);
    const BigUInt quarter_rhs = BigUInt::power_of_two(profile.precision);
    const bool quarter_holds = quarter_lhs < quarter_rhs;
    if (!quarter_holds) {
        throw std::logic_error("Proposition 5.4 quarter-error certificate failed");
    }

    CostCounters recovery_counters;
    std::size_t inverse_comparisons = 0U;
    std::size_t inverse_moves = 0U;
    bool imag_zero = false;
    bool nonnegative = false;
    std::size_t maximum_bits = 0U;
    std::vector<BigUInt> coefficients = recover_polynomial_coefficients(
        approximation,
        profile,
        labels,
        backend,
        &recovery_counters,
        inverse_comparisons,
        inverse_moves,
        imag_zero,
        nonnegative,
        maximum_bits);
    if (!imag_zero || !nonnegative) {
        throw std::logic_error("Proposition 5.4 coefficient recovery failed");
    }
    for (std::size_t index = polynomial_degree + 1U;
         index < coefficients.size();
         ++index) {
        if (!coefficients[index].is_zero()) {
            throw std::logic_error("cyclic wrap-around coefficient is nonzero");
        }
    }

    BigUInt product;
    for (std::size_t index = 0U; index <= polynomial_degree; ++index) {
        BigUInt contribution = coefficients[index];
        contribution <<= checked_multiply(
            index, profile.chunk_bits, "overlap-add shift overflow");
        product += contribution;
    }
    const std::size_t coefficient_bit_bound = checked_multiply(
        3U, profile.chunk_bits, "3b coefficient bound overflow");
    const bool coefficient_bound = maximum_bits <= coefficient_bit_bound;
    if (!coefficient_bound) {
        throw std::logic_error("Proposition 5.4 3b coefficient bound failed");
    }

    if (counters != nullptr) {
        *counters += convolution_counters;
        *counters += recovery_counters;
    }
    if (trace != nullptr) {
        *trace = IntegerReductionTrace{
            .profile = profile,
            .input_bits = input_bits,
            .chunks = chunks,
            .source_points = source_points,
            .target_points = target_points,
            .ring_dimension = profile.target_shape.back(),
            .polynomial_degree_bound = polynomial_degree,
            .no_cyclic_wrap = no_wrap,
            .pairwise_coprime_source = pairwise_coprime(profile.source_shape),
            .profile_hypotheses_hold = profile_holds,
            .forward_layout_comparisons = forward_comparisons,
            .forward_layout_moves = forward_moves,
            .inverse_layout_comparisons = inverse_comparisons,
            .inverse_layout_moves = inverse_moves,
            .overlap_add_coefficients = polynomial_degree + 1U,
            .convolution = std::move(convolution_trace),
            .convolution_counters = convolution_counters,
            .recovery_counters = recovery_counters,
            .recovery_error_units = BigUInt{},
            .recovery_scale = recovery_scale,
            .quarter_error_certificate_holds = quarter_holds,
            .all_imaginary_coordinates_round_to_zero = imag_zero,
            .all_coefficients_nonnegative = nonnegative,
            .maximum_recovered_coefficient_bits = maximum_bits,
            .three_b_coefficient_bound_holds = coefficient_bound,
            .reconstruction_certificate_holds =
                quarter_holds && no_wrap && imag_zero && nonnegative && coefficient_bound,
        };
        trace->recovery_error_units = trace->convolution.output_error.units;
    }
    return product;
}

}  // namespace pnm
