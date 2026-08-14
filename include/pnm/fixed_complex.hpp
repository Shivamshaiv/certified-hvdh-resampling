#pragma once

#include "pnm/error_bound.hpp"
#include "pnm/fast_arithmetic.hpp"
#include "pnm/signed_bigint.hpp"

#include <cstddef>
#include <cstdint>
#include <string>

namespace pnm {

struct ScaleProjectTrace {
    bool projection_used = false;
    SquareRootTrace radius_square_root;
    DivisionTrace real_division;
    DivisionTrace imaginary_division;
    bool output_in_unit_disk = false;

    [[nodiscard]] std::string summary() const;
};

// Represents 2^{-p}(real_scaled + i*imag_scaled), exactly.
//
// This type implements the concrete round-towards-zero operations used in
// Harvey--van der Hoeven, Section 2.  It intentionally stores integers rather
// than machine floating point values, so rounding behaviour is platform
// independent and auditable.
class FixedComplex {
public:
    FixedComplex(std::size_t precision,
                 SignedBigInt real_scaled,
                 SignedBigInt imag_scaled);

    [[nodiscard]] std::size_t precision() const noexcept { return precision_; }
    [[nodiscard]] const SignedBigInt& real_scaled() const noexcept { return real_scaled_; }
    [[nodiscard]] const SignedBigInt& imag_scaled() const noexcept { return imag_scaled_; }

    [[nodiscard]] bool is_in_closed_unit_disk(const MultiplicationBackend& backend,
                                              CostCounters* counters = nullptr) const;

    // Lemma 2.1: rho((u +/- v)/2), with paper error < 1 ULP.
    [[nodiscard]] FixedComplex half_add_round(const FixedComplex& other,
                                              bool subtract = false,
                                              CostCounters* counters = nullptr) const;

    // Lemma 2.4: rho(u*v), using four exact integer products and truncation
    // toward zero.  For unit-disc inputs, the paper error is < 2 ULP.
    [[nodiscard]] FixedComplex multiply_round(const FixedComplex& other,
                                              const MultiplicationBackend& backend,
                                              CostCounters* counters = nullptr) const;

    // Lemma 2.2's executable projection/scaling construction.  The caller is
    // responsible for the theorem preconditions: 1 <= c <= 2^p, ||u|| <= 1/c,
    // and a supplied approximation to u.  This routine itself only needs the
    // fixed-point approximation and c.
    [[nodiscard]] FixedComplex scale_and_project(const BigUInt& c,
                                                 const MultiplicationBackend& backend,
                                                 CostCounters* counters = nullptr,
                                                 ScaleProjectTrace* trace = nullptr) const;

    [[nodiscard]] static ErrorBound half_add_error() { return ErrorBound::less_than(1); }
    [[nodiscard]] static ErrorBound product_rounding_error() {
        return ErrorBound::less_than(2);
    }
    [[nodiscard]] static ErrorBound scaling_error(const BigUInt& c,
                                                  const ErrorBound& input_error);

    [[nodiscard]] std::string debug_string() const;

    friend bool operator==(const FixedComplex& lhs, const FixedComplex& rhs) noexcept = default;

private:
    [[nodiscard]] static SignedBigInt divide_toward_zero(
        const SignedBigInt& numerator,
        const BigUInt& denominator,
        const MultiplicationBackend& backend,
        CostCounters* counters,
        DivisionTrace* trace);
    void require_same_precision(const FixedComplex& other) const;

    std::size_t precision_;
    SignedBigInt real_scaled_;
    SignedBigInt imag_scaled_;
};

}  // namespace pnm
