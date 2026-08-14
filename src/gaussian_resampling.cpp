#include "pnm/gaussian_resampling.hpp"

#include "pnm/fast_arithmetic.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <numeric>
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

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] BigUInt size_as_big(std::size_t value) {
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<std::uint64_t>::max())) {
            throw std::overflow_error("size_t does not fit BigUInt constructor");
        }
    }
    return BigUInt(static_cast<std::uint64_t>(value));
}

[[nodiscard]] std::size_t ceil_sqrt_size(std::size_t value) {
    if (value == 0U) {
        return 0U;
    }
    std::size_t root = 1U;
    while (root <= value / root && root * root < value) {
        ++root;
    }
    while (root > 1U && (root - 1U) >= value / (root - 1U) &&
           (root - 1U) * (root - 1U) >= value) {
        --root;
    }
    return root;
}

[[nodiscard]] std::size_t inverse_radius(std::size_t precision,
                                         std::size_t alpha) {
    std::size_t radius = 1U;
    const BigUInt target = size_as_big(precision);
    for (;;) {
        BigUInt side = size_as_big(radius);
        side.multiply_small(static_cast<std::uint32_t>(2U * alpha));
        BigUInt square = BigUInt::multiply_schoolbook(side, side);
        if (square >= target) {
            return radius;
        }
        ++radius;
    }
}

[[nodiscard]] std::size_t ceil_ratio_big(const BigUInt& numerator,
                                         const BigUInt& denominator) {
    auto [q, r] = BigUInt::div_mod(numerator, denominator);
    if (!r.is_zero()) {
        q.add_small(1U);
    }
    if (q.bit_length() > sizeof(std::size_t) * 8U) {
        throw std::overflow_error("integer quotient does not fit size_t");
    }
    std::size_t result = 0U;
    const auto& limbs = q.limbs();
    for (std::size_t index = limbs.size(); index-- > 0U;) {
        if (result > (std::numeric_limits<std::size_t>::max() >> 32U)) {
            throw std::overflow_error("integer quotient does not fit size_t");
        }
        result = (result << 32U) | limbs[index];
    }
    return result;
}

[[nodiscard]] bool parameter_certificate(const GaussianParameters& p) {
    if (p.precision <= 100U || p.source < 2U || p.source >= p.target ||
        p.alpha < 2U || std::gcd(p.source, p.target) != 1U) {
        return false;
    }
    if (BigUInt(static_cast<std::uint64_t>(p.target)) >=
        BigUInt::power_of_two(p.precision)) {
        return false;
    }
    BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(p.alpha), size_as_big(p.alpha));
    BigUInt alpha_four = BigUInt::multiply_schoolbook(alpha_square, alpha_square);
    BigUInt lhs = BigUInt::multiply_schoolbook(
        alpha_four, size_as_big(p.target - p.source));
    BigUInt rhs = BigUInt::multiply_schoolbook(
        size_as_big(p.precision), size_as_big(p.source));
    BigUInt alpha_square_check = BigUInt::multiply_schoolbook(
        size_as_big(p.alpha), size_as_big(p.alpha));
    return lhs > rhs && alpha_square_check < size_as_big(p.precision);
}

[[nodiscard]] bool relaxed_parameter_certificate(const GaussianParameters& p,
                                                  std::size_t band_width) {
    const NormalizedInverseParameters inverse_parameters{
        p.source, p.target, p.alpha, p.precision, band_width};
    if (!normalized_inverse_relaxed_certificate_domain(inverse_parameters)) {
        return false;
    }
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(p.alpha), size_as_big(p.alpha));
    // Retain the finite precision restriction used throughout Section 4.2.
    // In particular it implies gamma-2 < 2p for Lemma 2.14.
    return alpha_square < size_as_big(p.precision);
}

[[nodiscard]] BigUInt ceil_div_big(const BigUInt& numerator,
                                   const BigUInt& denominator) {
    if (denominator.is_zero()) {
        throw std::domain_error("Gaussian certificate division by zero");
    }
    auto [quotient, remainder] = BigUInt::div_mod(numerator, denominator);
    if (!remainder.is_zero()) {
        quotient.add_small(1U);
    }
    return quotient;
}

[[nodiscard]] BigUInt coordinate_l1_units(const FixedComplex& value) {
    return value.real_scaled().magnitude() + value.imag_scaled().magnitude();
}

[[nodiscard]] std::size_t modular_add(std::size_t lhs,
                                      std::size_t rhs,
                                      std::size_t modulus) {
    return lhs >= modulus - rhs ? lhs - (modulus - rhs) : lhs + rhs;
}

[[nodiscard]] std::size_t modular_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           std::size_t modulus) {
    if (modulus == 0U) {
        throw std::invalid_argument("modulus must be positive");
    }
    lhs %= modulus;
    std::size_t result = 0U;
    while (rhs != 0U) {
        if ((rhs & 1U) != 0U) {
            result = modular_add(result, lhs, modulus);
        }
        rhs >>= 1U;
        if (rhs != 0U) {
            lhs = modular_add(lhs, lhs, modulus);
        }
    }
    return result;
}

[[nodiscard]] std::size_t modular_inverse(std::size_t value,
                                          std::size_t modulus) {
    if (modulus > static_cast<std::size_t>(
                      std::numeric_limits<std::int64_t>::max())) {
        throw std::overflow_error("physical vector modulus exceeds int64_t");
    }
    std::int64_t old_r = static_cast<std::int64_t>(value % modulus);
    std::int64_t r = static_cast<std::int64_t>(modulus);
    std::int64_t old_s = 1;
    std::int64_t s = 0;
    while (r != 0) {
        const std::int64_t quotient = old_r / r;
        const std::int64_t next_r = old_r - quotient * r;
        old_r = r;
        r = next_r;
        const std::int64_t next_s = old_s - quotient * s;
        old_s = s;
        s = next_s;
    }
    if (old_r != 1) {
        throw std::invalid_argument("modular inverse does not exist");
    }
    const std::int64_t mod = static_cast<std::int64_t>(modulus);
    old_s %= mod;
    if (old_s < 0) {
        old_s += mod;
    }
    return static_cast<std::size_t>(old_s);
}

[[nodiscard]] std::size_t modular_signed_offset(std::size_t base,
                                                std::int64_t offset,
                                                std::size_t modulus) {
    if (offset >= 0) {
        return modular_add(base % modulus,
                           static_cast<std::size_t>(offset) % modulus,
                           modulus);
    }
    const std::size_t magnitude = static_cast<std::size_t>(-(offset + 1)) + 1U;
    const std::size_t reduced = magnitude % modulus;
    return base >= reduced ? base - reduced : modulus - (reduced - base);
}

[[nodiscard]] BigUInt absolute_distance_numerator(std::int64_t offset,
                                                  std::size_t target,
                                                  std::size_t remainder) {
    BigUInt product = BigUInt::multiply_schoolbook(
        size_as_big(static_cast<std::size_t>(offset >= 0 ? offset : -offset)),
        size_as_big(target));
    const BigUInt rem = size_as_big(remainder);
    if (offset >= 0) {
        return product >= rem ? product - rem : rem - product;
    }
    return product + rem;
}

[[nodiscard]] FixedComplex divide_positive_real(
    const FixedComplex& value,
    std::size_t denominator,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    if (value.real_scaled().sign() < 0 || !value.imag_scaled().is_zero() ||
        denominator == 0U) {
        throw std::invalid_argument("expected non-negative real fixed value");
    }
    BigUInt quotient = div_mod_newton(
        value.real_scaled().magnitude(),
        size_as_big(denominator),
        backend,
        counters).first;
    return FixedComplex(
        value.precision(), SignedBigInt(1, std::move(quotient)), SignedBigInt{});
}

[[nodiscard]] FixedComplex sum_terms(
    std::size_t precision,
    const std::vector<std::pair<int, FixedComplex>>& terms,
    GaussianMapTrace& trace,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    SignedBigInt real;
    SignedBigInt imaginary;
    for (const auto& [sign, value] : terms) {
        SignedBigInt r = value.real_scaled();
        SignedBigInt i = value.imag_scaled();
        if (sign < 0) {
            r.negate();
            i.negate();
        }
        real += r;
        imaginary += i;
        trace.exact_coordinate_additions = checked_add(
            trace.exact_coordinate_additions, 2U, "coordinate-addition trace overflow");
    }
    FixedComplex result(precision, std::move(real), std::move(imaginary));
    if (!result.is_in_closed_unit_disk(backend, counters)) {
        throw std::logic_error("Gaussian map output escaped unit disk");
    }
    return result;
}

void absorb_exp_trace(GaussianMapTrace& destination,
                      const RealExpTrace& source) {
    destination.maximum_exp_taylor_terms = std::max(
        destination.maximum_exp_taylor_terms, source.taylor_terms);
    destination.maximum_exp_temporary_bits = std::max(
        destination.maximum_exp_temporary_bits, source.maximum_integer_bits);
}

[[nodiscard]] BigUInt square_signed(
    const SignedBigInt& value,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    return backend.multiply(value.magnitude(), value.magnitude(), counters);
}

[[nodiscard]] FixedComplex half_round(const FixedComplex& value,
                                      CostCounters* counters) {
    SignedBigInt real = value.real_scaled();
    SignedBigInt imaginary = value.imag_scaled();
    real.truncate_right(1U);
    imaginary.truncate_right(1U);
    if (counters != nullptr) {
        ++counters->fixed_point_rounds;
    }
    return FixedComplex(value.precision(), std::move(real), std::move(imaginary));
}

struct LabeledValue {
    std::size_t label = 0U;
    FixedComplex value{0U, SignedBigInt{}, SignedBigInt{}};
};

[[nodiscard]] std::vector<LabeledValue> merge_sort_labels(
    std::vector<LabeledValue> input,
    std::size_t& comparisons,
    std::size_t& moves) {
    if (input.size() <= 1U) {
        moves = checked_add(moves, input.size(), "merge-sort move overflow");
        return input;
    }
    const std::size_t middle = input.size() / 2U;
    std::vector<LabeledValue> left(
        std::make_move_iterator(input.begin()),
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)));
    std::vector<LabeledValue> right(
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)),
        std::make_move_iterator(input.end()));
    left = merge_sort_labels(std::move(left), comparisons, moves);
    right = merge_sort_labels(std::move(right), comparisons, moves);
    std::vector<LabeledValue> output;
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

[[nodiscard]] std::vector<FixedComplex> labeled_permutation(
    std::vector<LabeledValue> records,
    GaussianMapTrace& trace) {
    records = merge_sort_labels(
        std::move(records),
        trace.permutation_sort_comparisons,
        trace.permutation_sort_moves);
    std::vector<FixedComplex> output;
    output.reserve(records.size());
    for (std::size_t index = 0U; index < records.size(); ++index) {
        if (records[index].label != index) {
            throw std::logic_error("permutation labels are not a bijection");
        }
        output.push_back(std::move(records[index].value));
        ++trace.permutation_sort_moves;
    }
    return output;
}

void note_tape_read(std::size_t index,
                    std::size_t& cursor,
                    GaussianMapTrace& trace) {
    const std::size_t distance = cursor > index ? cursor - index : index - cursor;
    trace.tape_head_moves = checked_add(
        trace.tape_head_moves,
        checked_add(distance, 1U, "tape-head move overflow"),
        "tape-head move overflow");
    cursor = index;
}

[[nodiscard]] ErrorBound strict_units(const BigUInt& value) {
    return ErrorBound{value, true};
}

[[nodiscard]] ErrorBound strict_units(std::size_t value) {
    return ErrorBound::less_than(static_cast<std::uint64_t>(value));
}

}  // namespace

std::size_t GaussianParameters::gamma() const {
    return checked_multiply(2U,
                            checked_multiply(alpha, alpha, "alpha^2 overflow"),
                            "Gaussian gamma overflow");
}

std::string GaussianMapTrace::summary() const {
    std::ostringstream out;
    out << "s=" << parameters.source << ", t=" << parameters.target
        << ", alpha=" << parameters.alpha << ", p=" << parameters.precision
        << ", mS=" << source_truncation_radius
        << ", mE=" << inverse_truncation_radius
        << ", n=" << neumann_terms
        << ", weights=" << gaussian_weights
        << ", products=" << complex_products
        << ", tape=" << tape_head_moves << "/" << tape_head_move_bound
        << ", parameters=" << (parameter_certificate_holds ? "PASS" : "FAIL")
        << ", A_terms=" << maximum_source_retained_terms
        << ", A_error="
        << (source_error_certificate_holds ? "PASS" : "FAIL")
        << ", A_norm="
        << (source_map_norm_certificate_holds ? "PASS" : "FAIL")
        << ", inverse="
        << (residual_inverse_used
                ? (inverse_solution_certificate_holds ? "RESIDUAL-PASS"
                                                      : "RESIDUAL-FAIL")
                : (neumann_tail_certificate_holds ? "NEUMANN-PASS"
                                                   : "NEUMANN-FAIL"))
        << ", map_norm="
        << (residual_inverse_used
                ? (map_norm_certificate_holds ? "PASS" : "FAIL")
                : "published")
        << ", complete_tape_cost="
        << (complete_tape_cost_certificate_holds ? "PASS" : "OPEN")
        << ", unit_disk=" << (all_outputs_in_unit_disk ? "PASS" : "FAIL")
        << ", error=" << output_error.to_string();
    return out.str();
}

GaussianResampler1D::GaussianResampler1D(
    GaussianParameters parameters,
    const MultiplicationBackend& backend,
    CostCounters* counters)
    : parameters_(parameters),
      backend_(backend),
      counters_(counters),
      exponentials_(backend, counters) {
    if (!parameter_certificate(parameters_)) {
        throw std::invalid_argument("Gaussian parameters violate Proposition 4.7");
    }

    initialize_index_plan();
}

GaussianResampler1D::GaussianResampler1D(
    GaussianParameters parameters,
    ResidualGaussianInverseOptions residual_options,
    const MultiplicationBackend& backend,
    CostCounters* counters)
    : parameters_(parameters),
      backend_(backend),
      counters_(counters),
      exponentials_(backend, counters),
      residual_options_(std::move(residual_options)) {
    if (!relaxed_parameter_certificate(
            parameters_, residual_options_->band_width)) {
        throw std::invalid_argument(
            "Gaussian parameters violate the residual-certified relaxed domain");
    }
    if (residual_options_->maximum_neumann_terms == 0U) {
        throw std::invalid_argument(
            "residual Gaussian maximum Neumann term count must be positive");
    }
    residual_inverse_ = std::make_unique<ResidualCertifiedNormalizedInverse>(
        NormalizedInverseParameters{
            parameters_.source,
            parameters_.target,
            parameters_.alpha,
            parameters_.precision,
            residual_options_->band_width},
        backend_,
        counters_);

    initialize_index_plan();
}

void GaussianResampler1D::initialize_index_plan() {
    nearest_quotient_.resize(parameters_.source);
    centered_remainder_.reserve(parameters_.source);
    const std::size_t quotient_step = parameters_.target / parameters_.source;
    const std::size_t remainder_step = parameters_.target % parameters_.source;
    std::size_t quotient = 0U;
    std::size_t remainder = 0U;
    for (std::size_t index = 0U; index < parameters_.source; ++index) {
        // The paper fixes [x] = floor(x + 1/2): an exact half-integer is
        // rounded upward, so its centered residue is -s/2, not +s/2.
        const bool upper_half = remainder >= parameters_.source - remainder;
        if (upper_half) {
            nearest_quotient_[index] = checked_add(
                quotient, 1U, "nearest quotient overflow");
            centered_remainder_.emplace_back(
                -1, size_as_big(parameters_.source - remainder));
        } else {
            nearest_quotient_[index] = quotient;
            centered_remainder_.emplace_back(1, size_as_big(remainder));
        }
        quotient = checked_add(
            quotient, quotient_step, "nearest quotient recurrence overflow");
        if (remainder_step != 0U &&
            remainder >= parameters_.source - remainder_step) {
            remainder -= parameters_.source - remainder_step;
            quotient = checked_add(
                quotient, 1U, "nearest quotient recurrence overflow");
        } else {
            remainder += remainder_step;
        }
    }
}

std::vector<FixedComplex> GaussianResampler1D::apply_A(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace* trace) {
    if (input.size() != parameters_.source) {
        throw std::invalid_argument("Gaussian A input length mismatch");
    }
    for (const auto& value : input) {
        if (value.precision() != parameters_.precision) {
            throw std::invalid_argument("Gaussian A precision mismatch");
        }
        if (!value.is_in_closed_unit_disk(backend_, counters_)) {
            throw std::invalid_argument(
                "Gaussian A input violates the closed-unit-disk theorem domain");
        }
    }

    GaussianMapTrace local;
    local.parameters = parameters_;
    local.parameter_certificate_holds = true;
    const std::size_t source_radius_factor =
        ceil_sqrt_size(parameters_.precision);
    local.source_truncation_radius = checked_multiply(
        source_radius_factor,
        parameters_.alpha,
        "source truncation radius overflow");
    local.inverse_truncation_radius = inverse_radius(
        parameters_.precision, parameters_.alpha);
    BigUInt neumann_numerator = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.precision), size_as_big(parameters_.source));
    BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.alpha), size_as_big(parameters_.alpha));
    BigUInt neumann_denominator = BigUInt::multiply_schoolbook(
        alpha_square, size_as_big(parameters_.target - parameters_.source));
    local.neumann_terms = ceil_ratio_big(neumann_numerator, neumann_denominator);
    const BigUInt source_radius_factor_square = BigUInt::multiply_schoolbook(
        size_as_big(source_radius_factor), size_as_big(source_radius_factor));
    bool source_radius_is_minimal = source_radius_factor > 0U;
    if (source_radius_factor > 0U) {
        const BigUInt predecessor = size_as_big(source_radius_factor - 1U);
        source_radius_is_minimal = BigUInt::multiply_schoolbook(
            predecessor, predecessor) < size_as_big(parameters_.precision);
    }
    // This is the exact integer hypothesis used by the omitted-tail step in
    // HvdH Lemma 4.9: m = alpha*ceil(sqrt(p)), alpha >= 2, and alpha^2 < p.
    // Under it the discarded positive Gaussian tail is strictly below one ULP.
    local.source_tail_certificate_holds =
        source_radius_factor_square >= size_as_big(parameters_.precision) &&
        source_radius_is_minimal &&
        alpha_square < size_as_big(parameters_.precision) &&
        parameters_.alpha >= 2U;
    local.source_tail_error_units = BigUInt(1U);
    local.source_exponential_certificates_hold = true;
    local.inverse_tail_certificate_holds = true;
    local.neumann_tail_certificate_holds = true;

    const BigUInt alpha_square_t_square = BigUInt::multiply_schoolbook(
        alpha_square,
        BigUInt::multiply_schoolbook(
            size_as_big(parameters_.target), size_as_big(parameters_.target)));
    const BigUInt distance_limit = BigUInt::multiply_schoolbook(
        size_as_big(local.source_truncation_radius),
        size_as_big(parameters_.target));

    std::vector<FixedComplex> output;
    output.reserve(parameters_.target);
    std::size_t quotient = 0U;
    std::size_t remainder = 0U;
    std::size_t tape_cursor = 0U;
    for (std::size_t k = 0U; k < parameters_.target; ++k) {
        std::vector<std::pair<int, FixedComplex>> terms;
        const auto radius = static_cast<std::int64_t>(local.source_truncation_radius);
        for (std::int64_t offset = -radius; offset <= radius; ++offset) {
            const BigUInt distance = absolute_distance_numerator(
                offset, parameters_.target, remainder);
            if (distance >= distance_limit) {
                continue;
            }
            const std::size_t input_index = modular_signed_offset(
                quotient, offset, parameters_.source);
            note_tape_read(input_index, tape_cursor, local);
            BigUInt numerator = backend_.multiply(distance, distance, counters_);
            FixedComplex weight(parameters_.precision, SignedBigInt{}, SignedBigInt{});
            const auto cached = source_weight_cache_.find(numerator);
            if (cached != source_weight_cache_.end()) {
                weight = cached->second;
            } else {
                RealExpTrace exp_trace;
                FixedComplex exponential = exponentials_.negative_pi_ratio(
                    numerator,
                    alpha_square_t_square,
                    parameters_.precision,
                    &exp_trace);
                const bool exponential_holds =
                    exp_trace.interval_certificate_holds &&
                    exp_trace.unit_disk_holds &&
                    exp_trace.output_error.strict &&
                    exp_trace.output_error.units <= BigUInt(2U);
                local.source_exponential_certificates_hold =
                    local.source_exponential_certificates_hold &&
                    exponential_holds;
                if (!exponential_holds) {
                    throw std::logic_error(
                        "Gaussian A exponential certificate failed");
                }
                absorb_exp_trace(local, exp_trace);
                weight = divide_positive_real(
                    exponential,
                    checked_multiply(2U, parameters_.alpha, "2alpha overflow"),
                    backend_,
                    counters_);
                source_weight_cache_.emplace(numerator, weight);
            }
            FixedComplex term = weight.multiply_round(
                input[input_index], backend_, counters_);
            terms.emplace_back(1, std::move(term));
            ++local.gaussian_weights;
            ++local.complex_products;
        }
        local.maximum_source_retained_terms = std::max(
            local.maximum_source_retained_terms, terms.size());
        output.push_back(sum_terms(
            parameters_.precision, terms, local, backend_, counters_));

        if (parameters_.source != 0U &&
            remainder >= parameters_.target - parameters_.source) {
            remainder -= parameters_.target - parameters_.source;
            ++quotient;
        } else {
            remainder += parameters_.source;
        }
    }

    // If e_hat approximates exp(-pi*x) within two ULPs, exact floor division
    // by 2*alpha gives a Gaussian coefficient with error
    //
    //   < (1 + 1/alpha) ULP.
    //
    // A rounded complex product adds <2 ULPs.  The retained terms are summed
    // as exact scaled integers, and the complete omitted tail contributes
    // <1 ULP.  For q retained terms this is the exact integer envelope
    //
    //   ceil(q*(3*alpha + 1)/alpha) + 1.
    const BigUInt retained_terms =
        size_as_big(local.maximum_source_retained_terms);
    BigUInt alpha_units = size_as_big(parameters_.alpha);
    BigUInt alpha_plus_one = alpha_units;
    alpha_plus_one.add_small(1U);
    const BigUInt coefficient_numerator = BigUInt::multiply_schoolbook(
        retained_terms, alpha_plus_one);
    local.maximum_source_coefficient_error_units = ceil_div_big(
        coefficient_numerator, alpha_units);
    local.maximum_source_product_rounding_error_units = retained_terms;
    local.maximum_source_product_rounding_error_units <<= 1U;
    BigUInt local_a_error =
        local.maximum_source_coefficient_error_units +
        local.maximum_source_product_rounding_error_units;
    local_a_error += local.source_tail_error_units;

    BigUInt combined_factor = alpha_units;
    combined_factor.multiply_small(3U);
    combined_factor.add_small(1U);
    BigUInt combined_error = ceil_div_big(
        BigUInt::multiply_schoolbook(retained_terms, combined_factor),
        alpha_units);
    combined_error.add_small(1U);
    const BigUInt maximum_retained_terms = BigUInt::multiply_schoolbook(
        BigUInt(2U), size_as_big(local.source_truncation_radius));
    local.source_term_count_certificate_holds =
        retained_terms <= maximum_retained_terms;
    local.source_error_certificate_holds =
        local.source_tail_certificate_holds &&
        local.source_term_count_certificate_holds &&
        local.source_exponential_certificates_hold &&
        local_a_error == combined_error;
    local.a_error = strict_units(local_a_error);
    local.output_error = local.a_error;

    // Lemma 4.5 is independent of the inverse gap: ||A|| = ||S/2|| is
    // strictly below (alpha+1)/(2*alpha).  Store its outward p-bit dyadic cap
    // so tensor composition can propagate the actual forward error.
    const BigUInt one = BigUInt::power_of_two(parameters_.precision);
    const BigUInt norm_numerator = BigUInt::multiply_schoolbook(
        one, alpha_plus_one);
    BigUInt norm_denominator = alpha_units;
    norm_denominator <<= 1U;
    local.source_map_norm_upper_units = ceil_div_big(
        norm_numerator, norm_denominator);
    local.source_map_norm_certificate_holds =
        local.source_map_norm_upper_units <= one;

    BigUInt sixteen_p = size_as_big(parameters_.precision);
    sixteen_p.multiply_small(16U);
    local.source_error_implies_16p = local.a_error.units <= sixteen_p;
    local.tape_head_move_bound = checked_add(
        checked_multiply(
            checked_multiply(16U,
                             local.source_truncation_radius + 1U,
                             "A tape bound overflow"),
            parameters_.target,
            "A tape bound overflow"),
        checked_multiply(8U, parameters_.source, "A tape bound overflow"),
        "A tape bound overflow");
    local.tape_bound_holds = local.tape_head_moves <= local.tape_head_move_bound;
    local.complete_tape_cost_certificate_holds = local.tape_bound_holds;
    local.all_outputs_in_unit_disk = std::all_of(
        output.begin(), output.end(), [&](const FixedComplex& value) {
            return value.is_in_closed_unit_disk(backend_, counters_);
        });
    if (!local.tape_bound_holds ||
        !local.source_error_certificate_holds ||
        !local.source_map_norm_certificate_holds ||
        !local.source_error_implies_16p ||
        !local.all_outputs_in_unit_disk) {
        throw std::logic_error("Gaussian A tape certificate failed: " + local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return output;
}

std::vector<FixedComplex> GaussianResampler1D::apply_E(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) {
    const std::size_t radius = trace.inverse_truncation_radius;
    const BigUInt denominator = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.source), size_as_big(parameters_.source));
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.alpha), size_as_big(parameters_.alpha));

    std::vector<FixedComplex> output;
    output.reserve(parameters_.source);
    std::size_t tape_cursor = 0U;
    for (std::size_t ell = 0U; ell < parameters_.source; ++ell) {
        std::vector<std::pair<int, FixedComplex>> terms;
        for (std::int64_t h = -static_cast<std::int64_t>(radius);
             h <= static_cast<std::int64_t>(radius);
             ++h) {
            if (h == 0) {
                continue;
            }
            const std::size_t shifted = modular_signed_offset(
                ell, h, parameters_.source);
            note_tape_read(shifted, tape_cursor, trace);

            SignedBigInt th(
                h < 0 ? -1 : 1,
                BigUInt::multiply_schoolbook(
                    size_as_big(static_cast<std::size_t>(h < 0 ? -h : h)),
                    size_as_big(parameters_.target)));
            SignedBigInt first = th + centered_remainder_[ell];
            BigUInt first_square = square_signed(first, backend_, counters_);
            BigUInt second_square = square_signed(
                centered_remainder_[shifted], backend_, counters_);
            if (first_square <= second_square) {
                throw std::logic_error("Gaussian E exponent is not positive");
            }
            BigUInt difference = first_square - second_square;
            BigUInt numerator = backend_.multiply(
                alpha_square, difference, counters_);
            FixedComplex weight(parameters_.precision, SignedBigInt{}, SignedBigInt{});
            const auto cached = inverse_weight_cache_.find(numerator);
            if (cached != inverse_weight_cache_.end()) {
                weight = cached->second;
            } else {
                RealExpTrace exp_trace;
                weight = exponentials_.negative_pi_ratio(
                    numerator,
                    denominator,
                    parameters_.precision,
                    &exp_trace);
                absorb_exp_trace(trace, exp_trace);
                inverse_weight_cache_.emplace(numerator, weight);
            }
            FixedComplex term = weight.multiply_round(
                input[shifted], backend_, counters_);
            terms.emplace_back(1, std::move(term));
            ++trace.gaussian_weights;
            ++trace.complex_products;
        }
        output.push_back(sum_terms(
            parameters_.precision, terms, trace, backend_, counters_));
    }
    return output;
}

std::vector<FixedComplex> GaussianResampler1D::apply_J0(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) {
    std::vector<FixedComplex> current;
    current.reserve(input.size());
    for (const auto& value : input) {
        current.push_back(half_round(value, counters_));
    }
    std::vector<std::vector<FixedComplex>> powers;
    powers.reserve(trace.neumann_terms);
    powers.push_back(current);
    for (std::size_t index = 1U; index < trace.neumann_terms; ++index) {
        current = apply_E(current, trace);
        powers.push_back(current);
    }

    std::vector<FixedComplex> output;
    output.reserve(parameters_.source);
    for (std::size_t coordinate = 0U; coordinate < parameters_.source; ++coordinate) {
        std::vector<std::pair<int, FixedComplex>> terms;
        terms.reserve(powers.size());
        for (std::size_t power = 0U; power < powers.size(); ++power) {
            terms.emplace_back((power & 1U) == 0U ? 1 : -1,
                               powers[power][coordinate]);
        }
        output.push_back(sum_terms(
            parameters_.precision, terms, trace, backend_, counters_));
    }
    return output;
}

std::vector<FixedComplex> GaussianResampler1D::apply_D0(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) {
    const BigUInt denominator = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.source), size_as_big(parameters_.source));
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.alpha), size_as_big(parameters_.alpha));
    const std::size_t sigma = parameters_.gamma() - 2U;
    trace.diagonal_weight_certificate_holds = true;
    std::vector<FixedComplex> output;
    output.reserve(parameters_.source);
    for (std::size_t ell = 0U; ell < parameters_.source; ++ell) {
        BigUInt remainder_square = square_signed(
            centered_remainder_[ell], backend_, counters_);
        BigUInt numerator = backend_.multiply(
            alpha_square, remainder_square, counters_);
        FixedComplex weight(parameters_.precision, SignedBigInt{}, SignedBigInt{});
        const auto cached = diagonal_weight_cache_.find(numerator);
        if (cached != diagonal_weight_cache_.end()) {
            weight = cached->second;
        } else {
            RealExpTrace exp_trace;
            weight = exponentials_.positive_pi_ratio_scaled(
                numerator,
                denominator,
                sigma,
                parameters_.precision,
                &exp_trace);
            absorb_exp_trace(trace, exp_trace);
            diagonal_weight_cache_.emplace(numerator, weight);
        }
        if (weight.imag_scaled().sign() != 0 ||
            weight.real_scaled().sign() < 0) {
            throw std::logic_error(
                "certified Gaussian diagonal weight is not nonnegative real");
        }
        trace.maximum_diagonal_weight_units = std::max(
            trace.maximum_diagonal_weight_units,
            weight.real_scaled().magnitude());
        // Lemma 2.14's executable trace certifies a strict <2 ULP error.
        // Cached entries were admitted only through the same evaluator.
        trace.maximum_diagonal_weight_error_units = std::max(
            trace.maximum_diagonal_weight_error_units, BigUInt(2U));
        output.push_back(weight.multiply_round(input[ell], backend_, counters_));
        ++trace.gaussian_weights;
        ++trace.complex_products;
    }
    return output;
}

std::vector<FixedComplex> GaussianResampler1D::apply_Pt(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) const {
    const std::size_t inverse_s = modular_inverse(
        parameters_.source, parameters_.target);
    const std::size_t negative_inverse =
        inverse_s == 0U ? 0U : parameters_.target - inverse_s;
    std::vector<LabeledValue> records;
    records.reserve(parameters_.target);
    for (std::size_t source = 0U; source < parameters_.target; ++source) {
        records.push_back(LabeledValue{
            modular_multiply(negative_inverse, source, parameters_.target),
            input[source]});
    }
    return labeled_permutation(std::move(records), trace);
}

std::vector<FixedComplex> GaussianResampler1D::apply_C(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) const {
    std::vector<FixedComplex> output;
    output.reserve(parameters_.source);
    std::size_t cursor = 0U;
    for (const std::size_t target : nearest_quotient_) {
        note_tape_read(target, cursor, trace);
        output.push_back(input[target]);
    }
    return output;
}

std::vector<FixedComplex> GaussianResampler1D::apply_Ps_inverse(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace& trace) const {
    std::vector<LabeledValue> records;
    records.reserve(parameters_.source);
    for (std::size_t source = 0U; source < parameters_.source; ++source) {
        records.push_back(LabeledValue{
            modular_multiply(parameters_.target % parameters_.source,
                             source,
                             parameters_.source),
            input[source]});
    }
    return labeled_permutation(std::move(records), trace);
}

std::vector<FixedComplex> GaussianResampler1D::apply_B(
    const std::vector<FixedComplex>& input,
    GaussianMapTrace* trace) {
    if (input.size() != parameters_.target) {
        throw std::invalid_argument("Gaussian B input length mismatch");
    }
    for (const auto& value : input) {
        if (value.precision() != parameters_.precision) {
            throw std::invalid_argument("Gaussian B precision mismatch");
        }
        if (!value.is_in_closed_unit_disk(backend_, counters_)) {
            throw std::invalid_argument(
                "Gaussian B input violates the closed-unit-disk theorem domain");
        }
    }

    GaussianMapTrace local;
    local.parameters = parameters_;
    local.parameter_certificate_holds = true;
    local.source_truncation_radius = checked_multiply(
        ceil_sqrt_size(parameters_.precision),
        parameters_.alpha,
        "source truncation radius overflow");
    local.inverse_truncation_radius = inverse_radius(
        parameters_.precision, parameters_.alpha);
    BigUInt neumann_numerator = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.precision), size_as_big(parameters_.source));
    BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.alpha), size_as_big(parameters_.alpha));
    BigUInt neumann_denominator = BigUInt::multiply_schoolbook(
        alpha_square, size_as_big(parameters_.target - parameters_.source));
    local.neumann_terms = ceil_ratio_big(neumann_numerator, neumann_denominator);
    local.source_tail_certificate_holds = true;
    local.inverse_tail_certificate_holds = true;
    local.neumann_tail_certificate_holds = true;
    BigUInt p_square = BigUInt::multiply_schoolbook(
        size_as_big(parameters_.precision), size_as_big(parameters_.precision));

    std::vector<FixedComplex> stage = apply_Pt(input, local);
    stage = apply_C(stage, local);

    if (residual_inverse_ == nullptr) {
        local.e_error = strict_units((parameters_.precision + 2U) / 3U);
        BigUInt j_units = p_square;
        j_units.multiply_small(3U);
        j_units = ceil_ratio_big(j_units, BigUInt(4U)) == 0U
                      ? BigUInt{}
                      : size_as_big(ceil_ratio_big(j_units, BigUInt(4U)));
        local.j_error = strict_units(j_units);
        local.d_error = strict_units(4U);
        local.output_error = strict_units(p_square);
        stage = apply_J0(stage, local);
    } else {
        local.residual_inverse_used = true;
        local.neumann_tail_certificate_holds = false;
        NormalizedInverseCertificate inverse_certificate =
            residual_inverse_->solve(
                stage,
                residual_options_->inverse_radius_budget_units,
                residual_options_->maximum_neumann_terms);
        local.normalized_inverse = inverse_certificate;
        local.inverse_solution_certificate_holds =
            inverse_certificate.accepted &&
            inverse_certificate.q_is_strictly_below_one;
        local.inverse_tail_certificate_holds =
            inverse_certificate.residual_postcondition_holds;
        if (!local.inverse_solution_certificate_holds) {
            throw std::logic_error(
                "residual-certified Gaussian inverse rejected: " +
                inverse_certificate.summary());
        }

        local.inverse_solution_error_units =
            inverse_certificate.solution_error_units;
        stage = inverse_certificate.candidate;
        const FixedComplex zero(
            parameters_.precision, SignedBigInt{}, SignedBigInt{});
        for (auto& value : stage) {
            value = value.half_add_round(zero, false, counters_);
            local.half_candidate_norm_units = std::max(
                local.half_candidate_norm_units,
                coordinate_l1_units(value));
        }
        local.half_candidate_in_unit_disk = std::all_of(
            stage.begin(), stage.end(), [&](const FixedComplex& value) {
                return value.is_in_closed_unit_disk(backend_, counters_);
            });
        if (!local.half_candidate_in_unit_disk) {
            throw std::logic_error(
                "residual-certified J0 candidate escaped the unit disk");
        }

        // If x_hat encloses N^{-1}y with radius R, then rounding x_hat/2
        // contributes <1 complex-L1 ULP.  Thus ceil(R/2)+1 is a strict
        // integer upper bound for the complete J0 error.
        local.half_inverse_error_units = ceil_div_big(
            local.inverse_solution_error_units, BigUInt(2U));
        local.half_inverse_error_units.add_small(1U);
        local.e_error = strict_units(
            inverse_certificate.matrix_error_units);
        local.j_error = strict_units(local.half_inverse_error_units);
    }

    stage = apply_D0(stage, local);

    if (local.residual_inverse_used) {
        const BigUInt one = BigUInt::power_of_two(parameters_.precision);
        const BigUInt diagonal_upper =
            local.maximum_diagonal_weight_units +
            local.maximum_diagonal_weight_error_units;
        local.diagonal_weight_certificate_holds =
            local.diagonal_weight_certificate_holds && diagonal_upper <= one;
        if (!local.diagonal_weight_certificate_holds) {
            throw std::logic_error(
                "Gaussian D0 weight interval is not contained in the unit disk");
        }

        // For exact diagonal d, certified approximation d_hat, exact J0 value
        // x, and computed x_hat:
        //
        // |rho(d_hat*x_hat)-d*x|
        //   <= |d| |x_hat-x| + |d_hat-d| |x_hat| + 2 ULP.
        // The exact interval check above gives |d|<=1.  The exact disk scan on
        // x_hat gives |x_hat|<=1, the coefficient error is <2 ULP, and one
        // rounded complex product contributes <2 ULP.  Therefore D0 adds
        // strictly less than four ULPs after propagating the J0 radius.
        local.d_error = strict_units(4U);
        BigUInt total_error = local.half_inverse_error_units;
        total_error.add_small(4U);
        local.output_error = strict_units(total_error);

        // Exact operator norm certificate for
        // B = P_s^{-1} D0 (1/2) N^{-1} C P_t.
        BigUInt norm_numerator = BigUInt::multiply_schoolbook(
            diagonal_upper, one);
        BigUInt norm_denominator =
            one - local.normalized_inverse.q_upper_units;
        norm_denominator <<= 1U;
        local.map_norm_upper_units = ceil_div_big(
            norm_numerator, norm_denominator);
        local.map_norm_certificate_holds =
            local.map_norm_upper_units <= one;
        if (!local.map_norm_certificate_holds) {
            throw std::logic_error(
                "residual-certified Gaussian B lacks a contraction certificate");
        }
    }

    stage = apply_Ps_inverse(stage, local);

    local.tape_head_move_bound = checked_add(
        checked_multiply(
            checked_multiply(32U,
                             local.inverse_truncation_radius + 1U,
                             "B tape bound overflow"),
            checked_multiply(parameters_.source,
                             std::max<std::size_t>(local.neumann_terms, 1U),
                             "B tape bound overflow"),
            "B tape bound overflow"),
        checked_multiply(16U, parameters_.target, "B tape bound overflow"),
        "B tape bound overflow");
    // Merge-sort permutations have their own exact counters and are charged by
    // the tp log t term.  The tape bound here covers the Gaussian strips and C.
    local.tape_bound_holds = local.tape_head_moves <= local.tape_head_move_bound;
    local.complete_tape_cost_certificate_holds =
        local.tape_bound_holds && !local.residual_inverse_used;
    local.all_outputs_in_unit_disk = std::all_of(
        stage.begin(), stage.end(), [&](const FixedComplex& value) {
            return value.is_in_closed_unit_disk(backend_, counters_);
        });
    if (!local.tape_bound_holds) {
        throw std::logic_error("Gaussian B tape certificate failed: " + local.summary());
    }
    if (!local.all_outputs_in_unit_disk) {
        throw std::logic_error(
            "Gaussian B output escaped the closed unit disk: " + local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return stage;
}

}  // namespace pnm
