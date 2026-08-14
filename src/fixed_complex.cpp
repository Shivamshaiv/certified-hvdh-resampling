#include "pnm/fixed_complex.hpp"

#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {

std::string ScaleProjectTrace::summary() const {
    std::ostringstream out;
    out << "projection=" << (projection_used ? "yes" : "no")
        << ", output_disk=" << (output_in_unit_disk ? "PASS" : "FAIL");
    if (projection_used) {
        out << ", sqrt={" << radius_square_root.summary() << "}"
            << ", real_div={" << real_division.summary() << "}"
            << ", imag_div={" << imaginary_division.summary() << "}";
    }
    return out.str();
}

namespace {

[[nodiscard]] BigUInt square_magnitude(const SignedBigInt& value,
                                       const MultiplicationBackend& backend,
                                       CostCounters* counters) {
    return backend.multiply(value.magnitude(), value.magnitude(), counters);
}

[[nodiscard]] SignedBigInt multiply_by_unsigned(const SignedBigInt& value,
                                                const BigUInt& factor,
                                                const MultiplicationBackend& backend,
                                                CostCounters* counters) {
    if (value.is_zero() || factor.is_zero()) {
        return SignedBigInt{};
    }
    return SignedBigInt(value.sign(), backend.multiply(value.magnitude(), factor, counters));
}

}  // namespace

FixedComplex::FixedComplex(std::size_t precision,
                           SignedBigInt real_scaled,
                           SignedBigInt imag_scaled)
    : precision_(precision),
      real_scaled_(std::move(real_scaled)),
      imag_scaled_(std::move(imag_scaled)) {}

bool FixedComplex::is_in_closed_unit_disk(const MultiplicationBackend& backend,
                                          CostCounters* counters) const {
    BigUInt norm_square = square_magnitude(real_scaled_, backend, counters);
    norm_square += square_magnitude(imag_scaled_, backend, counters);
    return norm_square <= BigUInt::power_of_two(2U * precision_);
}

FixedComplex FixedComplex::half_add_round(const FixedComplex& other,
                                          bool subtract,
                                          CostCounters* counters) const {
    require_same_precision(other);
    SignedBigInt real = subtract ? real_scaled_ - other.real_scaled_
                                 : real_scaled_ + other.real_scaled_;
    SignedBigInt imag = subtract ? imag_scaled_ - other.imag_scaled_
                                 : imag_scaled_ + other.imag_scaled_;
    real.truncate_right(1);
    imag.truncate_right(1);
    if (counters != nullptr) {
        ++counters->fixed_point_rounds;
    }
    return FixedComplex(precision_, std::move(real), std::move(imag));
}

FixedComplex FixedComplex::multiply_round(const FixedComplex& other,
                                          const MultiplicationBackend& backend,
                                          CostCounters* counters) const {
    require_same_precision(other);

    SignedBigInt ac = SignedBigInt::multiply(real_scaled_, other.real_scaled_, backend, counters);
    SignedBigInt bd = SignedBigInt::multiply(imag_scaled_, other.imag_scaled_, backend, counters);
    SignedBigInt ad = SignedBigInt::multiply(real_scaled_, other.imag_scaled_, backend, counters);
    SignedBigInt bc = SignedBigInt::multiply(imag_scaled_, other.real_scaled_, backend, counters);

    SignedBigInt real = ac - bd;
    SignedBigInt imag = ad + bc;
    real.truncate_right(precision_);
    imag.truncate_right(precision_);
    if (counters != nullptr) {
        ++counters->fixed_point_rounds;
    }
    return FixedComplex(precision_, std::move(real), std::move(imag));
}

FixedComplex FixedComplex::scale_and_project(const BigUInt& c,
                                             const MultiplicationBackend& backend,
                                             CostCounters* counters,
                                             ScaleProjectTrace* trace) const {
    if (c.is_zero()) {
        throw std::invalid_argument("scaling factor must be positive");
    }
    if (c > BigUInt::power_of_two(precision_)) {
        throw std::invalid_argument("scaling factor exceeds 2^p");
    }

    ScaleProjectTrace local;
    SignedBigInt x = multiply_by_unsigned(real_scaled_, c, backend, counters);
    SignedBigInt y = multiply_by_unsigned(imag_scaled_, c, backend, counters);
    FixedComplex scaled(precision_, x, y);
    if (scaled.is_in_closed_unit_disk(backend, counters)) {
        local.output_in_unit_disk = true;
        if (trace != nullptr) {
            *trace = local;
        }
        return scaled;
    }

    local.projection_used = true;
    BigUInt norm_square = square_magnitude(x, backend, counters);
    norm_square += square_magnitude(y, backend, counters);
    const BigUInt radius_ceiling = sqrt_ceil_newton(
        norm_square, backend, counters, &local.radius_square_root);

    SignedBigInt projected_x = x;
    SignedBigInt projected_y = y;
    projected_x.shift_left(precision_);
    projected_y.shift_left(precision_);
    projected_x = divide_toward_zero(projected_x,
                                     radius_ceiling,
                                     backend,
                                     counters,
                                     &local.real_division);
    projected_y = divide_toward_zero(projected_y,
                                     radius_ceiling,
                                     backend,
                                     counters,
                                     &local.imaginary_division);
    if (counters != nullptr) {
        ++counters->fixed_point_rounds;
    }
    FixedComplex result(precision_, std::move(projected_x), std::move(projected_y));
    local.output_in_unit_disk = result.is_in_closed_unit_disk(backend, counters);
    if (!local.output_in_unit_disk) {
        throw std::logic_error("scale-and-project escaped unit disk: " + local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return result;
}

ErrorBound FixedComplex::scaling_error(const BigUInt& c,
                                       const ErrorBound& input_error) {
    BigUInt two_c = c;
    two_c <<= 1;
    ErrorBound result = scale(input_error, two_c);
    result.units.add_small(3);
    result.strict = true;
    return result;
}

std::string FixedComplex::debug_string() const {
    std::ostringstream out;
    out << "2^-" << precision_ << " * (" << real_scaled_.to_decimal() << " + i*"
        << imag_scaled_.to_decimal() << ")";
    return out.str();
}

SignedBigInt FixedComplex::divide_toward_zero(
    const SignedBigInt& numerator,
    const BigUInt& denominator,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    DivisionTrace* trace) {
    if (denominator.is_zero()) {
        throw std::domain_error("division by zero");
    }
    if (numerator.is_zero()) {
        return SignedBigInt{};
    }
    auto [quotient, remainder] = div_mod_newton(
        numerator.magnitude(), denominator, backend, counters, trace);
    (void)remainder;
    return SignedBigInt(numerator.sign(), std::move(quotient));
}

void FixedComplex::require_same_precision(const FixedComplex& other) const {
    if (precision_ != other.precision_) {
        throw std::invalid_argument("fixed-point precisions do not match");
    }
}

}  // namespace pnm
