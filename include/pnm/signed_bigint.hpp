#pragma once

#include "pnm/big_uint.hpp"
#include "pnm/multiplier.hpp"

#include <cstddef>
#include <cstdint>
#include <string>

namespace pnm {

class SignedBigInt {
public:
    SignedBigInt() = default;
    explicit SignedBigInt(std::int64_t value);
    SignedBigInt(int sign, BigUInt magnitude);

    [[nodiscard]] int sign() const noexcept { return sign_; }
    [[nodiscard]] bool is_zero() const noexcept { return sign_ == 0; }
    [[nodiscard]] const BigUInt& magnitude() const noexcept { return magnitude_; }
    [[nodiscard]] std::size_t bit_length() const noexcept { return magnitude_.bit_length(); }

    [[nodiscard]] std::string to_decimal() const;
    [[nodiscard]] std::string to_hex() const;

    SignedBigInt& negate() noexcept;
    SignedBigInt& operator+=(const SignedBigInt& other);
    SignedBigInt& operator-=(const SignedBigInt& other);
    SignedBigInt& shift_left(std::size_t bits);
    // Division by 2^bits, rounding toward zero.
    SignedBigInt& truncate_right(std::size_t bits);

    [[nodiscard]] static SignedBigInt multiply(const SignedBigInt& lhs,
                                               const SignedBigInt& rhs,
                                               const MultiplicationBackend& backend,
                                               CostCounters* counters = nullptr);

    friend SignedBigInt operator+(SignedBigInt lhs, const SignedBigInt& rhs) {
        lhs += rhs;
        return lhs;
    }
    friend SignedBigInt operator-(SignedBigInt lhs, const SignedBigInt& rhs) {
        lhs -= rhs;
        return lhs;
    }
    friend bool operator==(const SignedBigInt& lhs, const SignedBigInt& rhs) noexcept = default;

private:
    void normalize() noexcept;

    int sign_ = 0;
    BigUInt magnitude_;
};

}  // namespace pnm
