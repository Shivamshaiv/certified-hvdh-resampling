#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pnm {

// A deliberately small, dependency-free unsigned big integer.
//
// Representation: little-endian base-2^32 limbs.  The implementation never
// delegates large products to a host bigint library.  Native 32x32 -> 64 bit
// multiplication is a fixed-size primitive and therefore constant cost in the
// bit model used by this project.
class BigUInt {
public:
    using Limb = std::uint32_t;
    using DoubleLimb = std::uint64_t;
    static constexpr std::size_t kLimbBits = 32;

    BigUInt() = default;
    explicit BigUInt(std::uint64_t value);

    [[nodiscard]] static BigUInt from_hex(std::string_view text);
    [[nodiscard]] static BigUInt from_decimal(std::string_view text);
    [[nodiscard]] static BigUInt power_of_two(std::size_t bit_index);
    // Constructs from little-endian base-2^32 limbs.  This low-level entrypoint
    // is used by linear-time bit-packing routines; trailing zero limbs are removed.
    [[nodiscard]] static BigUInt from_limbs_le(std::vector<Limb> limbs);

    [[nodiscard]] std::string to_hex() const;
    [[nodiscard]] std::string to_decimal() const;

    [[nodiscard]] bool is_zero() const noexcept { return limbs_.empty(); }
    [[nodiscard]] std::size_t limb_count() const noexcept { return limbs_.size(); }
    [[nodiscard]] std::size_t bit_length() const noexcept;
    [[nodiscard]] bool bit(std::size_t index) const noexcept;
    [[nodiscard]] BigUInt extract_bits(std::size_t offset, std::size_t width) const;
    [[nodiscard]] bool any_bits_from(std::size_t offset) const noexcept;
    void set_bit(std::size_t index);

    [[nodiscard]] int compare(const BigUInt& other) const noexcept;

    BigUInt& operator+=(const BigUInt& other);
    // Precondition: *this >= other.
    BigUInt& operator-=(const BigUInt& other);
    BigUInt& operator<<=(std::size_t bits);
    BigUInt& operator>>=(std::size_t bits);

    BigUInt& add_small(std::uint32_t value);
    BigUInt& multiply_small(std::uint32_t value);
    // Divides by a nonzero 32-bit divisor and returns the remainder.
    std::uint32_t divide_small(std::uint32_t divisor);

    [[nodiscard]] BigUInt shifted_left(std::size_t bits) const;
    [[nodiscard]] BigUInt shifted_right(std::size_t bits) const;

    [[nodiscard]] static BigUInt multiply_schoolbook(const BigUInt& lhs,
                                                     const BigUInt& rhs);
    [[nodiscard]] static BigUInt square_schoolbook(const BigUInt& value);

    // Reference exact division.  This is a binary long-division routine whose
    // purpose is correctness and proof transparency; later milestones replace
    // it with a multiplication-time division algorithm where asymptotics matter.
    [[nodiscard]] static std::pair<BigUInt, BigUInt> div_mod(
        const BigUInt& numerator,
        const BigUInt& denominator);

    [[nodiscard]] static BigUInt sqrt_floor(const BigUInt& value);
    [[nodiscard]] static BigUInt sqrt_ceil(const BigUInt& value);

    [[nodiscard]] const std::vector<Limb>& limbs() const noexcept { return limbs_; }

    friend bool operator==(const BigUInt& lhs, const BigUInt& rhs) noexcept = default;
    friend bool operator<(const BigUInt& lhs, const BigUInt& rhs) noexcept {
        return lhs.compare(rhs) < 0;
    }
    friend bool operator>(const BigUInt& lhs, const BigUInt& rhs) noexcept {
        return lhs.compare(rhs) > 0;
    }
    friend bool operator<=(const BigUInt& lhs, const BigUInt& rhs) noexcept {
        return lhs.compare(rhs) <= 0;
    }
    friend bool operator>=(const BigUInt& lhs, const BigUInt& rhs) noexcept {
        return lhs.compare(rhs) >= 0;
    }

    friend BigUInt operator+(BigUInt lhs, const BigUInt& rhs) {
        lhs += rhs;
        return lhs;
    }
    friend BigUInt operator-(BigUInt lhs, const BigUInt& rhs) {
        lhs -= rhs;
        return lhs;
    }
    friend BigUInt operator<<(BigUInt lhs, std::size_t bits) {
        lhs <<= bits;
        return lhs;
    }
    friend BigUInt operator>>(BigUInt lhs, std::size_t bits) {
        lhs >>= bits;
        return lhs;
    }

private:
    explicit BigUInt(std::vector<Limb> limbs) : limbs_(std::move(limbs)) {
        normalize();
    }

    void normalize() noexcept;

    std::vector<Limb> limbs_;
};

}  // namespace pnm
