#include "pnm/big_uint.hpp"

#include <algorithm>
#include <bit>
#include <cctype>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace pnm {
namespace {

[[nodiscard]] int hex_value(char ch) {
    if (ch >= '0' && ch <= '9') {
        return ch - '0';
    }
    if (ch >= 'a' && ch <= 'f') {
        return 10 + (ch - 'a');
    }
    if (ch >= 'A' && ch <= 'F') {
        return 10 + (ch - 'A');
    }
    return -1;
}

}  // namespace

BigUInt::BigUInt(std::uint64_t value) {
    if (value == 0) {
        return;
    }
    limbs_.push_back(static_cast<Limb>(value));
    const auto high = static_cast<Limb>(value >> kLimbBits);
    if (high != 0) {
        limbs_.push_back(high);
    }
}

BigUInt BigUInt::from_hex(std::string_view text) {
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.front())) != 0) {
        text.remove_prefix(1);
    }
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back())) != 0) {
        text.remove_suffix(1);
    }
    if (text.starts_with("0x") || text.starts_with("0X")) {
        text.remove_prefix(2);
    }
    if (text.empty()) {
        throw std::invalid_argument("empty hexadecimal integer");
    }

    BigUInt result;
    for (const char ch : text) {
        const int digit = hex_value(ch);
        if (digit < 0) {
            throw std::invalid_argument("invalid hexadecimal digit");
        }
        result <<= 4;
        result.add_small(static_cast<std::uint32_t>(digit));
    }
    return result;
}

BigUInt BigUInt::from_decimal(std::string_view text) {
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.front())) != 0) {
        text.remove_prefix(1);
    }
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back())) != 0) {
        text.remove_suffix(1);
    }
    if (text.empty()) {
        throw std::invalid_argument("empty decimal integer");
    }

    BigUInt result;
    for (const char ch : text) {
        if (ch < '0' || ch > '9') {
            throw std::invalid_argument("invalid decimal digit");
        }
        result.multiply_small(10);
        result.add_small(static_cast<std::uint32_t>(ch - '0'));
    }
    return result;
}

BigUInt BigUInt::power_of_two(std::size_t bit_index) {
    BigUInt result;
    result.set_bit(bit_index);
    return result;
}

BigUInt BigUInt::from_limbs_le(std::vector<Limb> limbs) {
    return BigUInt(std::move(limbs));
}

std::string BigUInt::to_hex() const {
    if (is_zero()) {
        return "0";
    }
    std::ostringstream out;
    out << std::hex << std::nouppercase;
    out << limbs_.back();
    for (std::size_t i = limbs_.size() - 1; i-- > 0;) {
        out << std::setw(8) << std::setfill('0') << limbs_[i];
    }
    return out.str();
}

std::string BigUInt::to_decimal() const {
    if (is_zero()) {
        return "0";
    }
    constexpr std::uint32_t kBase10Chunk = 1'000'000'000U;
    BigUInt work = *this;
    std::vector<std::uint32_t> chunks;
    while (!work.is_zero()) {
        chunks.push_back(work.divide_small(kBase10Chunk));
    }

    std::ostringstream out;
    out << chunks.back();
    for (std::size_t i = chunks.size() - 1; i-- > 0;) {
        out << std::setw(9) << std::setfill('0') << chunks[i];
    }
    return out.str();
}

std::size_t BigUInt::bit_length() const noexcept {
    if (is_zero()) {
        return 0;
    }
    const auto high = limbs_.back();
    return (limbs_.size() - 1) * kLimbBits +
           (kLimbBits - static_cast<std::size_t>(std::countl_zero(high)));
}

bool BigUInt::bit(std::size_t index) const noexcept {
    const std::size_t limb_index = index / kLimbBits;
    if (limb_index >= limbs_.size()) {
        return false;
    }
    const std::size_t offset = index % kLimbBits;
    return ((limbs_[limb_index] >> offset) & 1U) != 0U;
}

BigUInt BigUInt::extract_bits(std::size_t offset, std::size_t width) const {
    if (width == 0U || offset >= bit_length()) {
        return BigUInt{};
    }
    const std::size_t out_limb_count = (width + kLimbBits - 1U) / kLimbBits;
    std::vector<Limb> out(out_limb_count, 0U);
    for (std::size_t out_index = 0U; out_index < out_limb_count; ++out_index) {
        const std::size_t global_bit = offset + out_index * kLimbBits;
        const std::size_t source_index = global_bit / kLimbBits;
        const std::size_t source_shift = global_bit % kLimbBits;
        DoubleLimb value = 0U;
        if (source_index < limbs_.size()) {
            value = static_cast<DoubleLimb>(limbs_[source_index]) >> source_shift;
        }
        if (source_shift != 0U && source_index + 1U < limbs_.size()) {
            value |= static_cast<DoubleLimb>(limbs_[source_index + 1U])
                     << (kLimbBits - source_shift);
        }
        out[out_index] = static_cast<Limb>(value);
    }
    const std::size_t final_width = width % kLimbBits;
    if (final_width != 0U) {
        const Limb mask = static_cast<Limb>((DoubleLimb{1} << final_width) - 1U);
        out.back() &= mask;
    }
    return BigUInt(std::move(out));
}

bool BigUInt::any_bits_from(std::size_t offset) const noexcept {
    const std::size_t limb_index = offset / kLimbBits;
    if (limb_index >= limbs_.size()) {
        return false;
    }
    const std::size_t bit_offset = offset % kLimbBits;
    if (bit_offset == 0U) {
        for (std::size_t i = limb_index; i < limbs_.size(); ++i) {
            if (limbs_[i] != 0U) {
                return true;
            }
        }
        return false;
    }

    const Limb mask = static_cast<Limb>(~Limb{0} << bit_offset);
    if ((limbs_[limb_index] & mask) != 0U) {
        return true;
    }
    for (std::size_t i = limb_index + 1U; i < limbs_.size(); ++i) {
        if (limbs_[i] != 0U) {
            return true;
        }
    }
    return false;
}

void BigUInt::set_bit(std::size_t index) {
    const std::size_t limb_index = index / kLimbBits;
    const std::size_t offset = index % kLimbBits;
    if (limbs_.size() <= limb_index) {
        limbs_.resize(limb_index + 1, 0);
    }
    limbs_[limb_index] |= static_cast<Limb>(Limb{1} << offset);
}

int BigUInt::compare(const BigUInt& other) const noexcept {
    if (limbs_.size() < other.limbs_.size()) {
        return -1;
    }
    if (limbs_.size() > other.limbs_.size()) {
        return 1;
    }
    for (std::size_t i = limbs_.size(); i-- > 0;) {
        if (limbs_[i] < other.limbs_[i]) {
            return -1;
        }
        if (limbs_[i] > other.limbs_[i]) {
            return 1;
        }
    }
    return 0;
}

BigUInt& BigUInt::operator+=(const BigUInt& other) {
    const std::size_t target = std::max(limbs_.size(), other.limbs_.size());
    limbs_.resize(target, 0);
    DoubleLimb carry = 0;
    for (std::size_t i = 0; i < target; ++i) {
        const DoubleLimb rhs = i < other.limbs_.size() ? other.limbs_[i] : 0;
        const DoubleLimb sum = static_cast<DoubleLimb>(limbs_[i]) + rhs + carry;
        limbs_[i] = static_cast<Limb>(sum);
        carry = sum >> kLimbBits;
    }
    if (carry != 0) {
        limbs_.push_back(static_cast<Limb>(carry));
    }
    return *this;
}

BigUInt& BigUInt::operator-=(const BigUInt& other) {
    if (*this < other) {
        throw std::underflow_error("BigUInt subtraction would be negative");
    }
    DoubleLimb borrow = 0;
    constexpr DoubleLimb kBase = DoubleLimb{1} << kLimbBits;
    for (std::size_t i = 0; i < limbs_.size(); ++i) {
        const DoubleLimb rhs =
            (i < other.limbs_.size() ? static_cast<DoubleLimb>(other.limbs_[i]) : 0) + borrow;
        const DoubleLimb lhs = limbs_[i];
        if (lhs >= rhs) {
            limbs_[i] = static_cast<Limb>(lhs - rhs);
            borrow = 0;
        } else {
            limbs_[i] = static_cast<Limb>(kBase + lhs - rhs);
            borrow = 1;
        }
    }
    normalize();
    return *this;
}

BigUInt& BigUInt::operator<<=(std::size_t bits) {
    if (is_zero() || bits == 0) {
        return *this;
    }
    const std::size_t limb_shift = bits / kLimbBits;
    const std::size_t bit_shift = bits % kLimbBits;

    if (limb_shift != 0) {
        limbs_.insert(limbs_.begin(), limb_shift, 0);
    }
    if (bit_shift != 0) {
        DoubleLimb carry = 0;
        for (std::size_t i = limb_shift; i < limbs_.size(); ++i) {
            const DoubleLimb value =
                (static_cast<DoubleLimb>(limbs_[i]) << bit_shift) | carry;
            limbs_[i] = static_cast<Limb>(value);
            carry = value >> kLimbBits;
        }
        if (carry != 0) {
            limbs_.push_back(static_cast<Limb>(carry));
        }
    }
    return *this;
}

BigUInt& BigUInt::operator>>=(std::size_t bits) {
    if (is_zero() || bits == 0) {
        return *this;
    }
    const std::size_t limb_shift = bits / kLimbBits;
    const std::size_t bit_shift = bits % kLimbBits;
    if (limb_shift >= limbs_.size()) {
        limbs_.clear();
        return *this;
    }
    if (limb_shift != 0) {
        limbs_.erase(limbs_.begin(), limbs_.begin() + static_cast<std::ptrdiff_t>(limb_shift));
    }
    if (bit_shift != 0) {
        Limb carry = 0;
        for (std::size_t i = limbs_.size(); i-- > 0;) {
            const Limb next_carry = static_cast<Limb>(limbs_[i] << (kLimbBits - bit_shift));
            limbs_[i] = static_cast<Limb>((limbs_[i] >> bit_shift) | carry);
            carry = next_carry;
        }
    }
    normalize();
    return *this;
}

BigUInt& BigUInt::add_small(std::uint32_t value) {
    if (value == 0) {
        return *this;
    }
    if (is_zero()) {
        limbs_.push_back(value);
        return *this;
    }
    DoubleLimb carry = value;
    std::size_t i = 0;
    while (carry != 0 && i < limbs_.size()) {
        const DoubleLimb sum = static_cast<DoubleLimb>(limbs_[i]) + carry;
        limbs_[i] = static_cast<Limb>(sum);
        carry = sum >> kLimbBits;
        ++i;
    }
    if (carry != 0) {
        limbs_.push_back(static_cast<Limb>(carry));
    }
    return *this;
}

BigUInt& BigUInt::multiply_small(std::uint32_t value) {
    if (is_zero() || value == 1) {
        return *this;
    }
    if (value == 0) {
        limbs_.clear();
        return *this;
    }
    DoubleLimb carry = 0;
    for (auto& limb : limbs_) {
        const DoubleLimb product = static_cast<DoubleLimb>(limb) * value + carry;
        limb = static_cast<Limb>(product);
        carry = product >> kLimbBits;
    }
    if (carry != 0) {
        limbs_.push_back(static_cast<Limb>(carry));
    }
    return *this;
}

std::uint32_t BigUInt::divide_small(std::uint32_t divisor) {
    if (divisor == 0) {
        throw std::domain_error("division by zero");
    }
    DoubleLimb remainder = 0;
    for (std::size_t i = limbs_.size(); i-- > 0;) {
        const DoubleLimb current = (remainder << kLimbBits) | limbs_[i];
        limbs_[i] = static_cast<Limb>(current / divisor);
        remainder = current % divisor;
    }
    normalize();
    return static_cast<std::uint32_t>(remainder);
}

BigUInt BigUInt::shifted_left(std::size_t bits) const {
    BigUInt result = *this;
    result <<= bits;
    return result;
}

BigUInt BigUInt::shifted_right(std::size_t bits) const {
    BigUInt result = *this;
    result >>= bits;
    return result;
}

BigUInt BigUInt::multiply_schoolbook(const BigUInt& lhs, const BigUInt& rhs) {
    if (lhs.is_zero() || rhs.is_zero()) {
        return BigUInt{};
    }
    std::vector<Limb> out(lhs.limbs_.size() + rhs.limbs_.size(), 0);
    for (std::size_t i = 0; i < lhs.limbs_.size(); ++i) {
        DoubleLimb carry = 0;
        for (std::size_t j = 0; j < rhs.limbs_.size(); ++j) {
            const std::size_t k = i + j;
            const DoubleLimb current = static_cast<DoubleLimb>(out[k]) +
                                       static_cast<DoubleLimb>(lhs.limbs_[i]) * rhs.limbs_[j] +
                                       carry;
            out[k] = static_cast<Limb>(current);
            carry = current >> kLimbBits;
        }
        std::size_t k = i + rhs.limbs_.size();
        while (carry != 0) {
            if (k == out.size()) {
                out.push_back(0);
            }
            const DoubleLimb current = static_cast<DoubleLimb>(out[k]) + carry;
            out[k] = static_cast<Limb>(current);
            carry = current >> kLimbBits;
            ++k;
        }
    }
    return BigUInt(std::move(out));
}

BigUInt BigUInt::square_schoolbook(const BigUInt& value) {
    return multiply_schoolbook(value, value);
}

std::pair<BigUInt, BigUInt> BigUInt::div_mod(const BigUInt& numerator,
                                            const BigUInt& denominator) {
    if (denominator.is_zero()) {
        throw std::domain_error("division by zero");
    }
    if (numerator < denominator) {
        return {BigUInt{}, numerator};
    }

    BigUInt quotient;
    BigUInt remainder;
    for (std::size_t i = numerator.bit_length(); i-- > 0;) {
        remainder <<= 1;
        if (numerator.bit(i)) {
            remainder.add_small(1);
        }
        if (remainder >= denominator) {
            remainder -= denominator;
            quotient.set_bit(i);
        }
    }
    return {std::move(quotient), std::move(remainder)};
}

BigUInt BigUInt::sqrt_floor(const BigUInt& value) {
    if (value.is_zero()) {
        return BigUInt{};
    }

    // Restoring square-root algorithm.  'bit' is the highest power of four not
    // exceeding value; the loop consumes two input bits per iteration.
    std::size_t exponent = value.bit_length() - 1;
    if ((exponent & 1U) != 0U) {
        --exponent;
    }
    BigUInt bit_value = power_of_two(exponent);
    BigUInt remainder = value;
    BigUInt result;

    while (!bit_value.is_zero()) {
        BigUInt candidate = result + bit_value;
        if (remainder >= candidate) {
            remainder -= candidate;
            result >>= 1;
            result += bit_value;
        } else {
            result >>= 1;
        }
        bit_value >>= 2;
    }
    return result;
}

BigUInt BigUInt::sqrt_ceil(const BigUInt& value) {
    BigUInt root = sqrt_floor(value);
    if (square_schoolbook(root) != value) {
        root.add_small(1);
    }
    return root;
}

void BigUInt::normalize() noexcept {
    while (!limbs_.empty() && limbs_.back() == 0) {
        limbs_.pop_back();
    }
}

}  // namespace pnm
