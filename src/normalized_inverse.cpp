#include "pnm/normalized_inverse.hpp"

#include "pnm/fast_arithmetic.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* message) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(message);
    }
    return lhs + rhs;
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

[[nodiscard]] BigUInt ceil_div(const BigUInt& numerator,
                               const BigUInt& denominator,
                               const MultiplicationBackend& backend,
                               CostCounters* counters) {
    if (denominator.is_zero()) {
        throw std::domain_error("certified dyadic division by zero");
    }
    auto [quotient, remainder] = div_mod_newton(
        numerator, denominator, backend, counters);
    if (!remainder.is_zero()) {
        quotient.add_small(1U);
    }
    return quotient;
}

[[nodiscard]] bool relaxed_domain_impl(const NormalizedInverseParameters& p) {
    if (p.precision <= 100U || p.source < 2U || p.source >= p.target ||
        p.alpha < 2U || std::gcd(p.source, p.target) != 1U) {
        return false;
    }
    if (p.band_width > (p.source - 1U) / 2U) {
        return false;
    }
    if (size_as_big(p.target) >= BigUInt::power_of_two(p.precision)) {
        return false;
    }
    const BigUInt alpha = size_as_big(p.alpha);
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(alpha, alpha);
    const BigUInt decay_lhs = BigUInt::multiply_schoolbook(
        alpha_square, size_as_big(p.target - p.source));
    return decay_lhs >= size_as_big(p.source);
}

[[nodiscard]] bool published_neumann_domain_impl(
    const NormalizedInverseParameters& p) {
    if (!relaxed_domain_impl(p)) {
        return false;
    }
    const BigUInt alpha = size_as_big(p.alpha);
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(alpha, alpha);
    if (alpha_square >= size_as_big(p.precision)) {
        return false;
    }
    const BigUInt alpha_four = BigUInt::multiply_schoolbook(
        alpha_square, alpha_square);
    const BigUInt lhs = BigUInt::multiply_schoolbook(
        alpha_four, size_as_big(p.target - p.source));
    const BigUInt rhs = BigUInt::multiply_schoolbook(
        size_as_big(p.precision), size_as_big(p.source));
    return lhs > rhs;
}

[[nodiscard]] std::size_t modular_signed_offset(std::size_t base,
                                                std::ptrdiff_t offset,
                                                std::size_t modulus) {
    if (offset >= 0) {
        const auto positive = static_cast<std::size_t>(offset) % modulus;
        return base >= modulus - positive ? base - (modulus - positive)
                                           : base + positive;
    }
    const std::size_t magnitude =
        static_cast<std::size_t>(-(offset + 1)) + 1U;
    const std::size_t reduced = magnitude % modulus;
    return base >= reduced ? base - reduced : modulus - (reduced - base);
}

[[nodiscard]] BigUInt square_signed(const SignedBigInt& value,
                                    const MultiplicationBackend& backend,
                                    CostCounters* counters) {
    return backend.multiply(value.magnitude(), value.magnitude(), counters);
}

[[nodiscard]] SignedBigInt fixed_multiply(
    const SignedBigInt& lhs,
    const SignedBigInt& rhs,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* operation_count = nullptr) {
    SignedBigInt product = SignedBigInt::multiply(lhs, rhs, backend, counters);
    product.truncate_right(precision);
    if (operation_count != nullptr) {
        ++*operation_count;
    }
    return product;
}

[[nodiscard]] SignedBigInt fixed_divide(
    const SignedBigInt& numerator,
    const SignedBigInt& denominator,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* operation_count = nullptr) {
    if (denominator.is_zero()) {
        throw std::runtime_error("zero pivot in untrusted fixed-point LU");
    }
    if (numerator.is_zero()) {
        return SignedBigInt{};
    }
    BigUInt scaled = numerator.magnitude().shifted_left(precision);
    BigUInt quotient = div_mod_newton(
        scaled, denominator.magnitude(), backend, counters).first;
    if (operation_count != nullptr) {
        ++*operation_count;
    }
    return SignedBigInt(numerator.sign() * denominator.sign(), std::move(quotient));
}

[[nodiscard]] BigUInt coordinate_l1_units(const FixedComplex& value) {
    return value.real_scaled().magnitude() + value.imag_scaled().magnitude();
}

[[nodiscard]] const char* method_name(NormalizedCandidateMethod method) {
    switch (method) {
        case NormalizedCandidateMethod::banded_woodbury_lu:
            return "untrusted banded LU + rank-2w Woodbury";
        case NormalizedCandidateMethod::neumann_fallback:
            return "truncated Neumann fallback";
        case NormalizedCandidateMethod::externally_supplied:
            return "externally supplied candidate";
    }
    return "unknown";
}

class BandedLu {
public:
    BandedLu(std::size_t size,
             std::size_t width,
             std::size_t precision,
             const MultiplicationBackend& backend,
             CostCounters* counters)
        : size_(size),
          width_(width),
          precision_(precision),
          backend_(backend),
          counters_(counters),
          rows_(size,
                std::vector<SignedBigInt>(
                    checked_multiply(2U, width, "band width overflow") + 1U)) {}

    [[nodiscard]] SignedBigInt get(std::size_t row, std::size_t column) const {
        if (column >= row) {
            const std::size_t distance = column - row;
            if (distance > width_) {
                return SignedBigInt{};
            }
            return rows_[row][width_ + distance];
        }
        const std::size_t distance = row - column;
        return distance > width_ ? SignedBigInt{}
                                 : rows_[row][width_ - distance];
    }

    SignedBigInt& at(std::size_t row, std::size_t column) {
        if (column >= row) {
            const std::size_t distance = column - row;
            if (distance > width_) {
                throw std::out_of_range("coordinate is outside ordinary band");
            }
            return rows_[row][width_ + distance];
        }
        const std::size_t distance = row - column;
        if (distance > width_) {
            throw std::out_of_range("coordinate is outside ordinary band");
        }
        return rows_[row][width_ - distance];
    }

    void factor(std::size_t& operations) {
        for (std::size_t pivot_index = 0U; pivot_index < size_; ++pivot_index) {
            const SignedBigInt pivot = get(pivot_index, pivot_index);
            if (pivot.is_zero()) {
                throw std::runtime_error("zero pivot in untrusted banded LU");
            }
            const std::size_t available = size_ - 1U - pivot_index;
            const std::size_t last_row =
                width_ > available ? size_ - 1U : pivot_index + width_;
            const std::size_t last_column = last_row;
            for (std::size_t row = pivot_index + 1U; row <= last_row; ++row) {
                SignedBigInt factor_value = fixed_divide(
                    get(row, pivot_index),
                    pivot,
                    precision_,
                    backend_,
                    counters_,
                    &operations);
                at(row, pivot_index) = factor_value;
                for (std::size_t column = pivot_index + 1U;
                     column <= last_column;
                     ++column) {
                    SignedBigInt update = fixed_multiply(
                        factor_value,
                        get(pivot_index, column),
                        precision_,
                        backend_,
                        counters_,
                        &operations);
                    at(row, column) -= update;
                    ++operations;
                }
            }
        }
    }

    [[nodiscard]] std::vector<SignedBigInt> solve(
        const std::vector<SignedBigInt>& rhs,
        std::size_t& phase_operations) const {
        if (rhs.size() != size_) {
            throw std::invalid_argument("banded solve RHS length mismatch");
        }
        std::vector<SignedBigInt> forward(size_);
        for (std::size_t row = 0U; row < size_; ++row) {
            SignedBigInt value = rhs[row];
            const std::size_t first = row > width_ ? row - width_ : 0U;
            for (std::size_t column = first; column < row; ++column) {
                value -= fixed_multiply(
                    get(row, column),
                    forward[column],
                    precision_,
                    backend_,
                    counters_,
                    &phase_operations);
                ++phase_operations;
            }
            forward[row] = std::move(value);
        }
        std::vector<SignedBigInt> result(size_);
        for (std::size_t row = size_; row-- > 0U;) {
            SignedBigInt value = forward[row];
            const std::size_t available = size_ - 1U - row;
            const std::size_t last =
                width_ > available ? size_ - 1U : row + width_;
            for (std::size_t column = row + 1U; column <= last; ++column) {
                value -= fixed_multiply(
                    get(row, column),
                    result[column],
                    precision_,
                    backend_,
                    counters_,
                    &phase_operations);
                ++phase_operations;
            }
            result[row] = fixed_divide(
                value,
                get(row, row),
                precision_,
                backend_,
                counters_,
                &phase_operations);
        }
        return result;
    }

private:
    std::size_t size_;
    std::size_t width_;
    std::size_t precision_;
    const MultiplicationBackend& backend_;
    CostCounters* counters_;
    std::vector<std::vector<SignedBigInt>> rows_;
};

void dense_factor(std::vector<std::vector<SignedBigInt>>& matrix,
                  std::size_t precision,
                  const MultiplicationBackend& backend,
                  CostCounters* counters,
                  std::size_t& operations) {
    const std::size_t size = matrix.size();
    for (std::size_t pivot_index = 0U; pivot_index < size; ++pivot_index) {
        const SignedBigInt pivot = matrix[pivot_index][pivot_index];
        if (pivot.is_zero()) {
            throw std::runtime_error("zero pivot in untrusted Woodbury core LU");
        }
        for (std::size_t row = pivot_index + 1U; row < size; ++row) {
            SignedBigInt factor = fixed_divide(
                matrix[row][pivot_index],
                pivot,
                precision,
                backend,
                counters,
                &operations);
            matrix[row][pivot_index] = factor;
            for (std::size_t column = pivot_index + 1U;
                 column < size;
                 ++column) {
                matrix[row][column] -= fixed_multiply(
                    factor,
                    matrix[pivot_index][column],
                    precision,
                    backend,
                    counters,
                    &operations);
                ++operations;
            }
        }
    }
}

[[nodiscard]] std::vector<SignedBigInt> dense_solve(
    const std::vector<std::vector<SignedBigInt>>& lu,
    const std::vector<SignedBigInt>& rhs,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t& operations) {
    const std::size_t size = lu.size();
    std::vector<SignedBigInt> forward(size);
    for (std::size_t row = 0U; row < size; ++row) {
        SignedBigInt value = rhs[row];
        for (std::size_t column = 0U; column < row; ++column) {
            value -= fixed_multiply(
                lu[row][column],
                forward[column],
                precision,
                backend,
                counters,
                &operations);
            ++operations;
        }
        forward[row] = std::move(value);
    }
    std::vector<SignedBigInt> result(size);
    for (std::size_t row = size; row-- > 0U;) {
        SignedBigInt value = forward[row];
        for (std::size_t column = row + 1U; column < size; ++column) {
            value -= fixed_multiply(
                lu[row][column],
                result[column],
                precision,
                backend,
                counters,
                &operations);
            ++operations;
        }
        result[row] = fixed_divide(
            value,
            lu[row][row],
            precision,
            backend,
            counters,
            &operations);
    }
    return result;
}

}  // namespace

struct ResidualCertifiedNormalizedInverse::PreparedWoodbury {
    PreparedWoodbury(
        const NormalizedInverseParameters& parameters,
        const std::vector<std::vector<BandEntry>>& band_rows,
        const MultiplicationBackend& multiplication_backend,
        CostCounters* cost_counters,
        std::size_t& setup_operations)
        : size(parameters.source),
          width(parameters.band_width),
          precision(parameters.precision),
          backend(multiplication_backend),
          counters(cost_counters),
          ordinary(size, width, precision, multiplication_backend, cost_counters) {
        const SignedBigInt one(1, BigUInt::power_of_two(precision));
        for (std::size_t row = 0U; row < size; ++row) {
            ordinary.at(row, row) = one;
            for (const BandEntry& entry : band_rows[row]) {
                const std::size_t distance =
                    row > entry.column ? row - entry.column : entry.column - row;
                if (distance <= width) {
                    ordinary.at(row, entry.column) += entry.coefficient_scaled;
                }
            }
        }
        ordinary.factor(setup_operations);

        boundary_rows.reserve(2U * width);
        for (std::size_t row = 0U; row < width; ++row) {
            boundary_rows.push_back(row);
        }
        for (std::size_t row = size - width; row < size; ++row) {
            boundary_rows.push_back(row);
        }
        const std::size_t rank = boundary_rows.size();
        corrections.resize(rank);
        for (std::size_t correction_index = 0U;
             correction_index < rank;
             ++correction_index) {
            const std::size_t row = boundary_rows[correction_index];
            for (const BandEntry& entry : band_rows[row]) {
                const std::size_t distance =
                    row > entry.column ? row - entry.column : entry.column - row;
                if (distance > width) {
                    corrections[correction_index].emplace_back(
                        entry.column, entry.coefficient_scaled);
                }
            }
        }

        inverse_u_columns.reserve(rank);
        for (const std::size_t boundary_row : boundary_rows) {
            std::vector<SignedBigInt> basis(size);
            basis[boundary_row] = one;
            inverse_u_columns.push_back(ordinary.solve(
                basis, setup_operations));
        }

        core.assign(rank, std::vector<SignedBigInt>(rank));
        for (std::size_t row = 0U; row < rank; ++row) {
            for (std::size_t column = 0U; column < rank; ++column) {
                SignedBigInt value = row == column ? one : SignedBigInt{};
                for (const auto& [index, coefficient] : corrections[row]) {
                    value += fixed_multiply(
                        coefficient,
                        inverse_u_columns[column][index],
                        precision,
                        backend,
                        counters,
                        &setup_operations);
                    ++setup_operations;
                }
                core[row][column] = std::move(value);
            }
        }
        dense_factor(
            core,
            precision,
            backend,
            counters,
            setup_operations);
    }

    [[nodiscard]] std::vector<FixedComplex> solve(
        const std::vector<FixedComplex>& right_hand_side,
        std::size_t& rhs_operations) const {
        const std::size_t rank = boundary_rows.size();
        const auto solve_coordinate = [&](bool imaginary) {
            std::vector<SignedBigInt> rhs;
            rhs.reserve(size);
            for (const auto& value : right_hand_side) {
                rhs.push_back(
                    imaginary ? value.imag_scaled() : value.real_scaled());
            }
            std::vector<SignedBigInt> base = ordinary.solve(rhs, rhs_operations);
            std::vector<SignedBigInt> projected(rank);
            for (std::size_t row = 0U; row < rank; ++row) {
                SignedBigInt value;
                for (const auto& [index, coefficient] : corrections[row]) {
                    value += fixed_multiply(
                        coefficient,
                        base[index],
                        precision,
                        backend,
                        counters,
                        &rhs_operations);
                    ++rhs_operations;
                }
                projected[row] = std::move(value);
            }
            const std::vector<SignedBigInt> core_solution = dense_solve(
                core,
                projected,
                precision,
                backend,
                counters,
                rhs_operations);
            for (std::size_t row = 0U; row < size; ++row) {
                for (std::size_t column = 0U; column < rank; ++column) {
                    base[row] -= fixed_multiply(
                        inverse_u_columns[column][row],
                        core_solution[column],
                        precision,
                        backend,
                        counters,
                        &rhs_operations);
                    ++rhs_operations;
                }
            }
            return base;
        };

        std::vector<SignedBigInt> real = solve_coordinate(false);
        std::vector<SignedBigInt> imaginary = solve_coordinate(true);
        std::vector<FixedComplex> result;
        result.reserve(size);
        for (std::size_t row = 0U; row < size; ++row) {
            result.emplace_back(
                precision, std::move(real[row]), std::move(imaginary[row]));
        }
        return result;
    }

    std::size_t size;
    std::size_t width;
    std::size_t precision;
    const MultiplicationBackend& backend;
    CostCounters* counters;
    BandedLu ordinary;
    std::vector<std::size_t> boundary_rows;
    std::vector<std::vector<std::pair<std::size_t, SignedBigInt>>> corrections;
    std::vector<std::vector<SignedBigInt>> inverse_u_columns;
    std::vector<std::vector<SignedBigInt>> core;
};

bool normalized_inverse_relaxed_certificate_domain(
    const NormalizedInverseParameters& parameters) {
    return relaxed_domain_impl(parameters);
}

bool normalized_inverse_published_neumann_domain(
    const NormalizedInverseParameters& parameters) {
    return published_neumann_domain_impl(parameters);
}

std::string NormalizedInverseCertificate::summary() const {
    std::ostringstream out;
    out << "method=" << method_name(candidate_method)
        << ", s=" << parameters.source
        << ", t=" << parameters.target
        << ", alpha=" << parameters.alpha
        << ", p=" << parameters.precision
        << ", w=" << parameters.band_width
        << ", q_units=" << q_upper_units.to_decimal()
        << ", residual_2p_units=" << residual_units.to_decimal()
        << ", error_p_units=" << solution_error_units.to_decimal()
        << ", budget_p_units=" << radius_budget_units.to_decimal()
        << ", setup_operations=" << candidate_setup_operations
        << ", setup_count=" << candidate_setup_count
        << ", rhs_operations=" << candidate_rhs_operations
        << ", cumulative_rhs_operations="
        << cumulative_candidate_rhs_operations
        << ", rhs_solve_count=" << candidate_rhs_solve_count
        << ", setup_reused=" << (candidate_setup_reused ? "yes" : "no")
        << ", status=" << (accepted ? "COMPUTATIONALLY VERIFIED" : "REJECTED");
    return out.str();
}

ResidualCertifiedNormalizedInverse::ResidualCertifiedNormalizedInverse(
    NormalizedInverseParameters parameters,
    const MultiplicationBackend& backend,
    CostCounters* counters)
    : parameters_(parameters), backend_(backend), counters_(counters) {
    if (!normalized_inverse_relaxed_certificate_domain(parameters_)) {
        throw std::invalid_argument(
            "normalized inverse parameters violate the relaxed Lemma 4.6 domain");
    }

    const std::size_t s = parameters_.source;
    const std::size_t t = parameters_.target;
    const std::size_t alpha = parameters_.alpha;
    const std::size_t width = parameters_.band_width;
    const std::size_t precision = parameters_.precision;
    const BigUInt alpha_square = BigUInt::multiply_schoolbook(
        size_as_big(alpha), size_as_big(alpha));
    const BigUInt denominator = BigUInt::multiply_schoolbook(
        size_as_big(s), size_as_big(s));

    std::vector<SignedBigInt> centered_remainders;
    centered_remainders.reserve(s);
    for (std::size_t index = 0U; index < s; ++index) {
        const BigUInt product = BigUInt::multiply_schoolbook(
            size_as_big(t), size_as_big(index));
        auto [quotient, remainder] = BigUInt::div_mod(product, size_as_big(s));
        (void)quotient;
        const BigUInt complement = size_as_big(s) - remainder;
        // HvdH use [x] = floor(x + 1/2), hence ties round upward and beta lies
        // in [-1/2, 1/2).  The equality case matters when s is even.
        if (remainder >= complement) {
            centered_remainders.emplace_back(-1, complement);
        } else {
            centered_remainders.emplace_back(1, remainder);
        }
    }

    CertifiedRealExponential exponentials(backend_, counters_);
    band_rows_.resize(s);
    for (std::size_t row = 0U; row < s; ++row) {
        BigUInt row_sum;
        for (std::ptrdiff_t displacement =
                 -static_cast<std::ptrdiff_t>(width);
             displacement <= static_cast<std::ptrdiff_t>(width);
             ++displacement) {
            if (displacement == 0) {
                continue;
            }
            const std::size_t column = modular_signed_offset(
                row, displacement, s);
            const std::size_t displacement_magnitude =
                displacement < 0
                    ? static_cast<std::size_t>(-(displacement + 1)) + 1U
                    : static_cast<std::size_t>(displacement);
            SignedBigInt th(
                displacement < 0 ? -1 : 1,
                BigUInt::multiply_schoolbook(
                    size_as_big(t), size_as_big(displacement_magnitude)));
            SignedBigInt first = th + centered_remainders[row];
            const BigUInt first_square = square_signed(
                first, backend_, counters_);
            const BigUInt second_square = square_signed(
                centered_remainders[column], backend_, counters_);
            if (first_square <= second_square) {
                throw std::logic_error(
                    "normalized Gaussian coefficient is not decaying");
            }
            const BigUInt difference = first_square - second_square;
            const BigUInt numerator = backend_.multiply(
                alpha_square, difference, counters_);
            RealExpTrace trace;
            FixedComplex coefficient = exponentials.negative_pi_ratio(
                numerator, denominator, precision, &trace);
            if (!trace.interval_certificate_holds ||
                !trace.output_error.strict ||
                trace.output_error.units > BigUInt(2U) ||
                !coefficient.imag_scaled().is_zero() ||
                coefficient.real_scaled().sign() < 0) {
                throw std::logic_error(
                    "retained normalized coefficient lacks an interval certificate");
            }
            row_sum += coefficient.real_scaled().magnitude();
            band_rows_[row].push_back(BandEntry{
                displacement, column, coefficient.real_scaled()});
        }
        retained_row_sum_units_ = std::max(
            retained_row_sum_units_, std::move(row_sum));
    }

    // Each retained exponential has certified error < 2 ULP, and there are
    // exactly 2w retained coefficients in every row.
    retained_coefficient_error_units_ = size_as_big(
        checked_multiply(4U, width, "retained coefficient error overflow"));

    // Sharp tail obtained by retaining the stronger displacement estimate in
    // the proof of Lemma 4.6:
    //
    //  delta_w <= 2 exp(pi*a^2/4 - pi*a^2*(t/s)^2*(w+1/2)^2)
    //                 / (1-exp(-pi*a^2*t^2*(2w+1)/s^2)).
    //
    // Both exponentials are independently enclosed by the integer-only
    // CertifiedRealExponential evaluator.  Adding two output ULPs produces a
    // non-strict upper endpoint for each true exponential.
    const BigUInt two_w_plus_one = size_as_big(
        checked_multiply(2U, width, "tail width overflow") + 1U);
    const BigUInt t_square = BigUInt::multiply_schoolbook(
        size_as_big(t), size_as_big(t));
    const BigUInt s_square = denominator;
    BigUInt first_square_term = BigUInt::multiply_schoolbook(
        t_square,
        BigUInt::multiply_schoolbook(two_w_plus_one, two_w_plus_one));
    if (first_square_term <= s_square) {
        throw std::logic_error("sharp Gaussian tail exponent is not positive");
    }
    first_square_term -= s_square;
    const BigUInt first_numerator = backend_.multiply(
        alpha_square, first_square_term, counters_);
    BigUInt first_denominator = s_square;
    first_denominator.multiply_small(4U);
    RealExpTrace first_trace;
    const FixedComplex first_value = exponentials.negative_pi_ratio(
        first_numerator, first_denominator, precision, &first_trace);

    BigUInt ratio_numerator = backend_.multiply(
        alpha_square, t_square, counters_);
    ratio_numerator = backend_.multiply(
        ratio_numerator, two_w_plus_one, counters_);
    RealExpTrace ratio_trace;
    const FixedComplex ratio_value = exponentials.negative_pi_ratio(
        ratio_numerator, s_square, precision, &ratio_trace);
    if (!first_trace.interval_certificate_holds ||
        !ratio_trace.interval_certificate_holds ||
        !first_trace.output_error.strict ||
        !ratio_trace.output_error.strict ||
        first_trace.output_error.units > BigUInt(2U) ||
        ratio_trace.output_error.units > BigUInt(2U)) {
        throw std::logic_error("sharp Gaussian tail exponential was not certified");
    }
    BigUInt first_upper = first_value.real_scaled().magnitude();
    first_upper.add_small(2U);
    BigUInt ratio_upper = ratio_value.real_scaled().magnitude();
    ratio_upper.add_small(2U);
    const BigUInt one = BigUInt::power_of_two(precision);
    if (ratio_upper >= one) {
        throw std::logic_error("Gaussian tail ratio upper bound is not below one");
    }
    const BigUInt tail_numerator = first_upper.shifted_left(precision + 1U);
    omitted_tail_units_ = ceil_div(
        tail_numerator, one - ratio_upper, backend_, counters_);
    matrix_error_units_ =
        retained_coefficient_error_units_ + omitted_tail_units_;
    q_upper_units_ = retained_row_sum_units_ + matrix_error_units_;
    if (q_upper_units_ >= one) {
        throw std::logic_error(
            "exact dyadic q bound cannot certify normalized inverse: q >= 1");
    }

    // The LU factors, selector solves, and Woodbury core depend only on the
    // system parameters.  Prepare them exactly once so all subsequent tensor
    // fibres/right-hand sides pay only triangular solves and corrections.
    candidate_setup_count_ = 1U;
    try {
        prepared_woodbury_ = std::make_shared<PreparedWoodbury>(
            parameters_,
            band_rows_,
            backend_,
            counters_,
            candidate_setup_operations_);
        candidate_setup_succeeded_ = true;
    } catch (const std::runtime_error&) {
        // Candidate generation is deliberately outside the trust boundary.
        // Preserve the old fallback semantics: solve() will certify a zero
        // fast candidate and may use Neumann only on its stronger domain.
        prepared_woodbury_.reset();
        candidate_setup_succeeded_ = false;
    }
}

void ResidualCertifiedNormalizedInverse::require_vector_domain(
    const std::vector<FixedComplex>& values,
    std::size_t expected_size,
    bool require_unit_disk) const {
    if (values.size() != expected_size) {
        throw std::invalid_argument("normalized inverse vector length mismatch");
    }
    for (const auto& value : values) {
        if (value.precision() != parameters_.precision) {
            throw std::invalid_argument("normalized inverse precision mismatch");
        }
        if (require_unit_disk &&
            !value.is_in_closed_unit_disk(backend_, counters_)) {
            throw std::invalid_argument(
                "normalized inverse input lies outside the closed unit disk");
        }
    }
}

NormalizedInverseCertificate
ResidualCertifiedNormalizedInverse::verify_candidate(
    const std::vector<FixedComplex>& right_hand_side,
    const std::vector<FixedComplex>& candidate,
    const BigUInt& radius_budget_units,
    NormalizedCandidateMethod method) const {
    require_vector_domain(right_hand_side, parameters_.source, true);
    require_vector_domain(candidate, parameters_.source, false);

    NormalizedInverseCertificate certificate;
    certificate.parameters = parameters_;
    certificate.candidate_method = method;
    certificate.relaxed_certificate_domain_holds = true;
    certificate.published_neumann_domain_holds =
        normalized_inverse_published_neumann_domain(parameters_);
    certificate.all_inputs_in_unit_disk = true;
    certificate.retained_row_sum_units = retained_row_sum_units_;
    certificate.retained_coefficient_error_units =
        retained_coefficient_error_units_;
    certificate.omitted_tail_units = omitted_tail_units_;
    certificate.matrix_error_units = matrix_error_units_;
    certificate.q_upper_units = q_upper_units_;
    certificate.radius_budget_units = radius_budget_units;
    certificate.candidate = candidate;

    BigUInt maximum_residual;
    BigUInt maximum_candidate;
    for (std::size_t row = 0U; row < parameters_.source; ++row) {
        maximum_candidate = std::max(
            maximum_candidate, coordinate_l1_units(candidate[row]));

        SignedBigInt real_residual = right_hand_side[row].real_scaled();
        SignedBigInt imag_residual = right_hand_side[row].imag_scaled();
        real_residual.shift_left(parameters_.precision);
        imag_residual.shift_left(parameters_.precision);
        SignedBigInt diagonal_real = candidate[row].real_scaled();
        SignedBigInt diagonal_imag = candidate[row].imag_scaled();
        diagonal_real.shift_left(parameters_.precision);
        diagonal_imag.shift_left(parameters_.precision);
        real_residual -= diagonal_real;
        imag_residual -= diagonal_imag;
        for (const BandEntry& entry : band_rows_[row]) {
            real_residual -= SignedBigInt::multiply(
                entry.coefficient_scaled,
                candidate[entry.column].real_scaled(),
                backend_,
                counters_);
            imag_residual -= SignedBigInt::multiply(
                entry.coefficient_scaled,
                candidate[entry.column].imag_scaled(),
                backend_,
                counters_);
        }
        const BigUInt coordinate_residual =
            real_residual.magnitude() + imag_residual.magnitude();
        maximum_residual = std::max(
            maximum_residual, std::move(coordinate_residual));
    }
    certificate.residual_units = maximum_residual;
    certificate.candidate_norm_units = maximum_candidate;
    certificate.full_residual_units = maximum_residual + backend_.multiply(
        matrix_error_units_, maximum_candidate, counters_);

    const BigUInt one = BigUInt::power_of_two(parameters_.precision);
    certificate.q_is_strictly_below_one = q_upper_units_ < one;
    BigUInt twice_q = q_upper_units_;
    twice_q <<= 1U;
    certificate.q_is_strictly_below_half = twice_q < one;
    if (!certificate.q_is_strictly_below_one) {
        throw std::logic_error("normalized inverse certificate lost q < 1");
    }
    certificate.solution_error_units = ceil_div(
        certificate.full_residual_units,
        one - q_upper_units_,
        backend_,
        counters_);
    certificate.residual_postcondition_holds = true;
    certificate.radius_budget_holds =
        certificate.solution_error_units <= radius_budget_units;
    certificate.accepted =
        certificate.relaxed_certificate_domain_holds &&
        certificate.all_inputs_in_unit_disk &&
        certificate.q_is_strictly_below_one &&
        certificate.residual_postcondition_holds &&
        certificate.radius_budget_holds;
    return certificate;
}

std::vector<FixedComplex>
ResidualCertifiedNormalizedInverse::woodbury_candidate(
    const std::vector<FixedComplex>& right_hand_side,
    std::size_t& rhs_operations) const {
    if (!prepared_woodbury_) {
        throw std::runtime_error("prepared Woodbury candidate is unavailable");
    }
    return prepared_woodbury_->solve(right_hand_side, rhs_operations);
}

std::vector<FixedComplex>
ResidualCertifiedNormalizedInverse::neumann_step(
    const std::vector<FixedComplex>& value,
    std::size_t& rhs_operations) const {
    std::vector<FixedComplex> result;
    result.reserve(parameters_.source);
    for (std::size_t row = 0U; row < parameters_.source; ++row) {
        SignedBigInt real;
        SignedBigInt imaginary;
        for (const BandEntry& entry : band_rows_[row]) {
            real -= fixed_multiply(
                entry.coefficient_scaled,
                value[entry.column].real_scaled(),
                parameters_.precision,
                backend_,
                counters_,
                &rhs_operations);
            imaginary -= fixed_multiply(
                entry.coefficient_scaled,
                value[entry.column].imag_scaled(),
                parameters_.precision,
                backend_,
                counters_,
                &rhs_operations);
            rhs_operations += 2U;
        }
        result.emplace_back(
            parameters_.precision, std::move(real), std::move(imaginary));
    }
    return result;
}

NormalizedInverseCertificate ResidualCertifiedNormalizedInverse::solve(
    const std::vector<FixedComplex>& right_hand_side,
    const BigUInt& radius_budget_units,
    std::size_t maximum_neumann_terms) {
    require_vector_domain(right_hand_side, parameters_.source, true);
    if (maximum_neumann_terms == 0U) {
        throw std::invalid_argument("maximum Neumann term count must be positive");
    }
    if (maximum_neumann_terms == std::numeric_limits<std::size_t>::max()) {
        throw std::invalid_argument(
            "maximum Neumann term count must leave an increment sentinel");
    }

    const auto attach_prepared_statistics =
        [&](NormalizedInverseCertificate& certificate) {
            certificate.candidate_precompute_operations =
                candidate_setup_operations_;
            certificate.candidate_setup_operations =
                candidate_setup_operations_;
            certificate.candidate_setup_count = candidate_setup_count_;
            certificate.candidate_setup_succeeded =
                candidate_setup_succeeded_;
            certificate.candidate_setup_reused =
                candidate_setup_succeeded_ && candidate_rhs_solve_count_ > 1U;
            certificate.candidate_rhs_solve_count =
                candidate_rhs_solve_count_;
            certificate.cumulative_candidate_rhs_operations =
                cumulative_candidate_rhs_operations_;
        };

    NormalizedInverseCertificate fast_certificate;
    bool have_fast_certificate = false;
    std::size_t prepared_rhs_operations = 0U;
    if (prepared_woodbury_) {
        candidate_rhs_solve_count_ = checked_add(
            candidate_rhs_solve_count_,
            1U,
            "prepared RHS solve counter overflow");
    }
    try {
        std::vector<FixedComplex> candidate = woodbury_candidate(
            right_hand_side, prepared_rhs_operations);
        fast_certificate = verify_candidate(
            right_hand_side,
            candidate,
            radius_budget_units,
            NormalizedCandidateMethod::banded_woodbury_lu);
        have_fast_certificate = true;
    } catch (const std::runtime_error&) {
        // Candidate generation is not trusted.  Certify an explicit zero
        // candidate so even this failure has a sound residual record.
        std::vector<FixedComplex> zero(
            parameters_.source,
            FixedComplex(parameters_.precision, SignedBigInt{}, SignedBigInt{}));
        fast_certificate = verify_candidate(
            right_hand_side,
            zero,
            radius_budget_units,
            NormalizedCandidateMethod::banded_woodbury_lu);
        have_fast_certificate = true;
    }
    cumulative_candidate_rhs_operations_ = checked_add(
        cumulative_candidate_rhs_operations_,
        prepared_rhs_operations,
        "cumulative prepared RHS operation counter overflow");
    fast_certificate.candidate_rhs_operations = prepared_rhs_operations;
    attach_prepared_statistics(fast_certificate);
    if (!have_fast_certificate) {
        throw std::logic_error("normalized inverse failed to produce a fast certificate");
    }
    if (fast_certificate.accepted) {
        return fast_certificate;
    }

    // The residual certificate is valid on the relaxed Lemma-4.6 domain.  The
    // paper's Neumann truncation is not claimed there unless the additional
    // Proposition-4.7 hypotheses hold.
    if (!normalized_inverse_published_neumann_domain(parameters_)) {
        fast_certificate.fallback_was_permitted = false;
        return fast_certificate;
    }

    std::vector<FixedComplex> term = right_hand_side;
    std::vector<FixedComplex> partial(
        parameters_.source,
        FixedComplex(parameters_.precision, SignedBigInt{}, SignedBigInt{}));
    std::size_t rhs_operations = 0U;
    NormalizedInverseCertificate latest;
    for (std::size_t term_index = 1U;
         term_index <= maximum_neumann_terms;
         ++term_index) {
        for (std::size_t coordinate = 0U;
             coordinate < parameters_.source;
             ++coordinate) {
            SignedBigInt real = partial[coordinate].real_scaled();
            SignedBigInt imaginary = partial[coordinate].imag_scaled();
            real += term[coordinate].real_scaled();
            imaginary += term[coordinate].imag_scaled();
            partial[coordinate] = FixedComplex(
                parameters_.precision, std::move(real), std::move(imaginary));
            rhs_operations += 2U;
        }
        latest = verify_candidate(
            right_hand_side,
            partial,
            radius_budget_units,
            NormalizedCandidateMethod::neumann_fallback);
        latest.candidate_rhs_operations = rhs_operations;
        attach_prepared_statistics(latest);
        latest.neumann_terms = term_index;
        latest.fallback_was_permitted = true;
        if (latest.accepted) {
            return latest;
        }
        if (term_index < maximum_neumann_terms) {
            term = neumann_step(term, rhs_operations);
        }
    }
    return latest;
}

}  // namespace pnm
