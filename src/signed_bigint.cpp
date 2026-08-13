#include "pnm/signed_bigint.hpp"

#include <limits>
#include <stdexcept>
#include <utility>

namespace pnm {

SignedBigInt::SignedBigInt(std::int64_t value) {
    if (value == 0) {
        return;
    }
    sign_ = value < 0 ? -1 : 1;
    // Avoid negating INT64_MIN in signed arithmetic.
    const auto magnitude = value < 0
                               ? static_cast<std::uint64_t>(-(value + 1)) + 1U
                               : static_cast<std::uint64_t>(value);
    magnitude_ = BigUInt(magnitude);
}

SignedBigInt::SignedBigInt(int sign, BigUInt magnitude)
    : sign_(sign < 0 ? -1 : (sign > 0 ? 1 : 0)), magnitude_(std::move(magnitude)) {
    normalize();
}

std::string SignedBigInt::to_decimal() const {
    if (is_zero()) {
        return "0";
    }
    return sign_ < 0 ? "-" + magnitude_.to_decimal() : magnitude_.to_decimal();
}

std::string SignedBigInt::to_hex() const {
    if (is_zero()) {
        return "0";
    }
    return sign_ < 0 ? "-" + magnitude_.to_hex() : magnitude_.to_hex();
}

SignedBigInt& SignedBigInt::negate() noexcept {
    sign_ = -sign_;
    return *this;
}

SignedBigInt& SignedBigInt::operator+=(const SignedBigInt& other) {
    if (other.is_zero()) {
        return *this;
    }
    if (is_zero()) {
        *this = other;
        return *this;
    }
    if (sign_ == other.sign_) {
        magnitude_ += other.magnitude_;
        return *this;
    }

    const int cmp = magnitude_.compare(other.magnitude_);
    if (cmp == 0) {
        sign_ = 0;
        magnitude_ = BigUInt{};
    } else if (cmp > 0) {
        magnitude_ -= other.magnitude_;
    } else {
        BigUInt new_magnitude = other.magnitude_ - magnitude_;
        magnitude_ = std::move(new_magnitude);
        sign_ = other.sign_;
    }
    normalize();
    return *this;
}

SignedBigInt& SignedBigInt::operator-=(const SignedBigInt& other) {
    SignedBigInt negated = other;
    negated.negate();
    return *this += negated;
}

SignedBigInt& SignedBigInt::shift_left(std::size_t bits) {
    magnitude_ <<= bits;
    normalize();
    return *this;
}

SignedBigInt& SignedBigInt::truncate_right(std::size_t bits) {
    magnitude_ >>= bits;
    normalize();
    return *this;
}

SignedBigInt SignedBigInt::multiply(const SignedBigInt& lhs,
                                    const SignedBigInt& rhs,
                                    const MultiplicationBackend& backend,
                                    CostCounters* counters) {
    if (lhs.is_zero() || rhs.is_zero()) {
        return SignedBigInt{};
    }
    return SignedBigInt(lhs.sign_ * rhs.sign_,
                        backend.multiply(lhs.magnitude_, rhs.magnitude_, counters));
}

void SignedBigInt::normalize() noexcept {
    if (magnitude_.is_zero()) {
        sign_ = 0;
    } else if (sign_ == 0) {
        sign_ = 1;
    }
}

}  // namespace pnm
