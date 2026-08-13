#pragma once

#include "pnm/fixed_complex.hpp"

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

// Executable audit information for Harvey--van der Hoeven, Lemma 2.5.
// The four packed operands must each fit in at most 3*r*p bits before the
// multiplication backend is invoked.
struct KroneckerTrace {
    std::size_t precision = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t slot_bits = 0U;
    std::size_t operand_bit_bound = 0U;
    std::array<std::size_t, 4U> packed_operand_bits{};  // U0, U1, V0, V1
    bool operand_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// An element of R~_o for R = C[y]/(y^r + 1), represented by r fixed-point
// complex coefficients at one common precision p.
class SyntheticRingElement {
public:
    SyntheticRingElement(std::size_t precision, std::vector<FixedComplex> coefficients);

    [[nodiscard]] std::size_t precision() const noexcept { return precision_; }
    [[nodiscard]] std::size_t dimension() const noexcept { return coefficients_.size(); }
    [[nodiscard]] const std::vector<FixedComplex>& coefficients() const noexcept {
        return coefficients_;
    }
    [[nodiscard]] const FixedComplex& coefficient(std::size_t index) const {
        return coefficients_.at(index);
    }

    // Lemma 2.5: compute rho(uv/r) via four integer products obtained through
    // Kronecker substitution at base 2^(3p).  The caller supplies a backend for
    // those four products; in the final algorithm that backend becomes the
    // recursive integer multiplier itself.
    //
    // Preconditions from the paper:
    //   * r >= 2 is a power of two;
    //   * r < 2^(p-1);
    //   * each coefficient of u and v lies in the closed complex unit disk.
    [[nodiscard]] static SyntheticRingElement multiply_normalized_kronecker(
        const SyntheticRingElement& lhs,
        const SyntheticRingElement& rhs,
        const MultiplicationBackend& backend,
        CostCounters* counters = nullptr,
        KroneckerTrace* trace = nullptr);

    friend bool operator==(const SyntheticRingElement& lhs,
                           const SyntheticRingElement& rhs) noexcept = default;

private:
    std::size_t precision_;
    std::vector<FixedComplex> coefficients_;
};

}  // namespace pnm
