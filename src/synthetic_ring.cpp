#include "pnm/synthetic_ring.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* description) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(description);
    }
    return lhs * rhs;
}

void place_nonoverlapping_bits(std::vector<BigUInt::Limb>& destination,
                               const BigUInt& value,
                               std::size_t bit_offset) {
    if (value.is_zero()) {
        return;
    }
    const std::size_t limb_offset = bit_offset / BigUInt::kLimbBits;
    const std::size_t intra_limb = bit_offset % BigUInt::kLimbBits;
    const auto& source = value.limbs();
    const std::size_t required =
        limb_offset + source.size() + (intra_limb == 0U ? 0U : 1U);
    if (destination.size() < required) {
        destination.resize(required, 0U);
    }

    for (std::size_t index = 0U; index < source.size(); ++index) {
        const BigUInt::DoubleLimb shifted =
            static_cast<BigUInt::DoubleLimb>(source[index]) << intra_limb;
        destination[limb_offset + index] |= static_cast<BigUInt::Limb>(shifted);
        if (intra_limb != 0U) {
            destination[limb_offset + index + 1U] |=
                static_cast<BigUInt::Limb>(shifted >> BigUInt::kLimbBits);
        }
    }
}

[[nodiscard]] SignedBigInt pack_balanced_coefficients(
    const std::vector<SignedBigInt>& coefficients,
    std::size_t precision,
    std::size_t slot_bits) {
    std::vector<BigUInt::Limb> positive_limbs;
    std::vector<BigUInt::Limb> negative_limbs;
    const BigUInt coordinate_bound = BigUInt::power_of_two(precision);

    for (std::size_t index = 0U; index < coefficients.size(); ++index) {
        const auto& coefficient = coefficients[index];
        if (coefficient.magnitude() > coordinate_bound) {
            throw std::invalid_argument("fixed-point coordinate exceeds 2^p");
        }
        const std::size_t offset = checked_multiply(index, slot_bits, "packing offset overflow");
        if (coefficient.sign() > 0) {
            place_nonoverlapping_bits(positive_limbs, coefficient.magnitude(), offset);
        } else if (coefficient.sign() < 0) {
            place_nonoverlapping_bits(negative_limbs, coefficient.magnitude(), offset);
        }
    }

    BigUInt positive = BigUInt::from_limbs_le(std::move(positive_limbs));
    BigUInt negative = BigUInt::from_limbs_le(std::move(negative_limbs));
    if (positive == negative) {
        return SignedBigInt{};
    }
    if (positive > negative) {
        positive -= negative;
        return SignedBigInt(1, std::move(positive));
    }
    negative -= positive;
    return SignedBigInt(-1, std::move(negative));
}

[[nodiscard]] std::vector<SignedBigInt> unpack_balanced_coefficients(
    const SignedBigInt& packed,
    std::size_t slot_bits,
    std::size_t coefficient_count) {
    std::vector<SignedBigInt> coefficients;
    coefficients.reserve(coefficient_count);

    const BigUInt base = BigUInt::power_of_two(slot_bits);
    const BigUInt half_base = BigUInt::power_of_two(slot_bits - 1U);
    bool carry = false;

    for (std::size_t index = 0U; index < coefficient_count; ++index) {
        const std::size_t offset = checked_multiply(index, slot_bits, "unpacking offset overflow");
        BigUInt chunk = packed.magnitude().extract_bits(offset, slot_bits);
        if (carry) {
            chunk.add_small(1U);
        }

        SignedBigInt digit;
        if (chunk >= half_base) {
            carry = true;
            if (chunk != base) {
                BigUInt magnitude = base - chunk;
                digit = SignedBigInt(-1, std::move(magnitude));
            }
        } else {
            carry = false;
            digit = SignedBigInt(1, std::move(chunk));
        }

        if (packed.sign() < 0) {
            digit.negate();
        }
        coefficients.push_back(std::move(digit));
    }

    const std::size_t consumed_bits =
        checked_multiply(coefficient_count, slot_bits, "unpacking length overflow");
    if (carry || packed.magnitude().any_bits_from(consumed_bits)) {
        throw std::logic_error("Kronecker product exceeded the proven coefficient bound");
    }
    return coefficients;
}

[[nodiscard]] std::vector<SignedBigInt> component_vector(
    const SyntheticRingElement& value,
    bool imaginary) {
    std::vector<SignedBigInt> result;
    result.reserve(value.dimension());
    for (const auto& coefficient : value.coefficients()) {
        result.push_back(imaginary ? coefficient.imag_scaled() : coefficient.real_scaled());
    }
    return result;
}

[[nodiscard]] SignedBigInt negacyclic_coefficient(const std::vector<SignedBigInt>& polynomial,
                                                  std::size_t index,
                                                  std::size_t ring_dimension) {
    SignedBigInt result = polynomial.at(index);
    const std::size_t upper = index + ring_dimension;
    if (upper < polynomial.size()) {
        result -= polynomial[upper];
    }
    return result;
}

void verify_shape(const SyntheticRingElement& lhs, const SyntheticRingElement& rhs) {
    if (lhs.precision() != rhs.precision()) {
        throw std::invalid_argument("synthetic-ring precisions do not match");
    }
    if (lhs.dimension() != rhs.dimension()) {
        throw std::invalid_argument("synthetic-ring dimensions do not match");
    }
    const std::size_t r = lhs.dimension();
    if (r < 2U || !std::has_single_bit(r)) {
        throw std::invalid_argument("synthetic-ring dimension must be a power of two >= 2");
    }
    const std::size_t p = lhs.precision();
    if (p < 2U) {
        throw std::invalid_argument("precision is too small for r < 2^(p-1)");
    }
    constexpr std::size_t kSizeBits = std::numeric_limits<std::size_t>::digits;
    if (p - 1U < kSizeBits && r >= (std::size_t{1} << (p - 1U))) {
        throw std::invalid_argument("synthetic-ring dimension violates r < 2^(p-1)");
    }
}

}  // namespace

std::string KroneckerTrace::summary() const {
    std::ostringstream out;
    out << "p=" << precision << ", r=" << ring_dimension << ", slot_bits=" << slot_bits
        << ", operand_bound=" << operand_bit_bound << ", packed_bits=["
        << packed_operand_bits[0] << ',' << packed_operand_bits[1] << ','
        << packed_operand_bits[2] << ',' << packed_operand_bits[3] << "]"
        << ", bound_check=" << (operand_bound_holds ? "PASS" : "FAIL");
    return out.str();
}

SyntheticRingElement::SyntheticRingElement(std::size_t precision,
                                           std::vector<FixedComplex> coefficients)
    : precision_(precision), coefficients_(std::move(coefficients)) {
    if (coefficients_.empty()) {
        throw std::invalid_argument("synthetic-ring element must have positive dimension");
    }
    for (const auto& coefficient : coefficients_) {
        if (coefficient.precision() != precision_) {
            throw std::invalid_argument("coefficient precision does not match ring precision");
        }
    }
}

SyntheticRingElement SyntheticRingElement::multiply_normalized_kronecker(
    const SyntheticRingElement& lhs,
    const SyntheticRingElement& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    KroneckerTrace* trace) {
    verify_shape(lhs, rhs);
    const std::size_t p = lhs.precision();
    const std::size_t r = lhs.dimension();
    const std::size_t slot_bits = checked_multiply(3U, p, "3p overflows size_t");
    const std::size_t operand_bound = checked_multiply(slot_bits, r, "3rp overflows size_t");

    const SignedBigInt u0 =
        pack_balanced_coefficients(component_vector(lhs, false), p, slot_bits);
    const SignedBigInt u1 =
        pack_balanced_coefficients(component_vector(lhs, true), p, slot_bits);
    const SignedBigInt v0 =
        pack_balanced_coefficients(component_vector(rhs, false), p, slot_bits);
    const SignedBigInt v1 =
        pack_balanced_coefficients(component_vector(rhs, true), p, slot_bits);

    const std::array<std::size_t, 4U> packed_bits = {
        u0.bit_length(), u1.bit_length(), v0.bit_length(), v1.bit_length()};
    const bool bound_holds =
        std::ranges::all_of(packed_bits, [operand_bound](std::size_t bits) {
            return bits <= operand_bound;
        });
    if (!bound_holds) {
        throw std::logic_error("packed operand exceeds the Lemma 2.5 size bound");
    }

    const SignedBigInt w00 = SignedBigInt::multiply(u0, v0, backend, counters);
    const SignedBigInt w11 = SignedBigInt::multiply(u1, v1, backend, counters);
    const SignedBigInt w01 = SignedBigInt::multiply(u0, v1, backend, counters);
    const SignedBigInt w10 = SignedBigInt::multiply(u1, v0, backend, counters);

    const std::size_t polynomial_size = checked_multiply(2U, r, "2r overflows size_t") - 1U;
    const auto poly00 = unpack_balanced_coefficients(w00, slot_bits, polynomial_size);
    const auto poly11 = unpack_balanced_coefficients(w11, slot_bits, polynomial_size);
    const auto poly01 = unpack_balanced_coefficients(w01, slot_bits, polynomial_size);
    const auto poly10 = unpack_balanced_coefficients(w10, slot_bits, polynomial_size);

    const std::size_t log2_r = static_cast<std::size_t>(std::countr_zero(r));
    if (p > std::numeric_limits<std::size_t>::max() - log2_r) {
        throw std::overflow_error("p + log2(r) overflows size_t");
    }
    const std::size_t scaling_shift = p + log2_r;

    std::vector<FixedComplex> output;
    output.reserve(r);
    for (std::size_t index = 0U; index < r; ++index) {
        SignedBigInt real = negacyclic_coefficient(poly00, index, r) -
                            negacyclic_coefficient(poly11, index, r);
        SignedBigInt imag = negacyclic_coefficient(poly01, index, r) +
                            negacyclic_coefficient(poly10, index, r);
        real.truncate_right(scaling_shift);
        imag.truncate_right(scaling_shift);
        output.emplace_back(p, std::move(real), std::move(imag));
    }

    if (counters != nullptr) {
        counters->fixed_point_rounds += static_cast<std::uint64_t>(r);
    }
    if (trace != nullptr) {
        *trace = KroneckerTrace{
            .precision = p,
            .ring_dimension = r,
            .slot_bits = slot_bits,
            .operand_bit_bound = operand_bound,
            .packed_operand_bits = packed_bits,
            .operand_bound_holds = bound_holds,
        };
    }
    return SyntheticRingElement(p, std::move(output));
}

}  // namespace pnm
