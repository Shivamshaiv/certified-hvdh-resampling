#pragma once

#include "pnm/fixed_complex.hpp"

#include <cstddef>
#include <map>
#include <string>

namespace pnm {

// Closed interval [lower, upper] * 2^{-precision}.  The endpoints are
// non-negative integers.  Every interval operation in this module rounds
// outwards, so membership is an executable integer certificate rather than a
// floating-point assertion.
struct DyadicInterval {
    std::size_t precision = 0U;
    BigUInt lower;
    BigUInt upper;

    [[nodiscard]] bool valid() const noexcept { return lower <= upper; }
    [[nodiscard]] BigUInt width_units() const { return upper - lower; }
};

struct PiIntervalTrace {
    std::size_t precision = 0U;
    std::size_t arctan_five_terms = 0U;
    std::size_t arctan_239_terms = 0U;
    std::size_t product_tree_nodes = 0U;
    std::size_t maximum_integer_bits = 0U;
    BigUInt interval_width_units;
    bool remainder_bounds_hold = false;
    bool machin_interval_positive = false;

    [[nodiscard]] std::string summary() const;
};

struct RealExpTrace {
    std::size_t precision = 0U;
    std::size_t work_precision = 0U;
    std::size_t argument_precision = 0U;
    std::size_t guard_bits = 0U;
    std::size_t guard_attempts = 0U;
    std::size_t range_reduction_squarings = 0U;
    std::size_t bit_burst_chunks = 0U;
    std::size_t taylor_terms = 0U;
    std::size_t product_tree_nodes = 0U;
    std::size_t maximum_integer_bits = 0U;
    bool positive_scaled = false;
    bool zero_shortcut = false;
    bool pi_cache_hit = false;
    bool interval_certificate_holds = false;
    bool unit_disk_holds = false;
    BigUInt final_interval_width_work_units;
    BigUInt maximum_error_work_units;
    ErrorBound output_error = ErrorBound::less_than(2U);
    PiIntervalTrace pi;

    [[nodiscard]] std::string summary() const;
};

// Certified implementations of Harvey--van der Hoeven Lemmas 2.13 and 2.14.
//
// The evaluator is stateful only to cache certified dyadic intervals for pi.
// The arithmetic path itself is dependency-free and uses:
//   * Machin's formula with hypergeometric binary splitting;
//   * bit-burst decomposition of the reduced argument;
//   * balanced binary splitting for each exponential Taylor block;
//   * outward dyadic interval arithmetic;
//   * reciprocal Newton division for the positive scaled case.
//
// All variable-size products cross MultiplicationBackend.  No host floating
// point or transcendental function occurs in the production implementation.
class CertifiedRealExponential {
public:
    explicit CertifiedRealExponential(const MultiplicationBackend& backend,
                                      CostCounters* counters = nullptr)
        : backend_(backend), counters_(counters) {}

    // Lemma 2.13: approximation to exp(-pi*j/k), for k>1 and j>=0.
    [[nodiscard]] FixedComplex negative_pi_ratio(
        const BigUInt& j,
        const BigUInt& k,
        std::size_t precision,
        RealExpTrace* trace = nullptr);

    // Lemma 2.14: approximation to 2^{-sigma} exp(pi*j/k).  The caller's
    // theorem contract supplies exp(pi*j/k) <= 2^sigma and sigma <= 2p; this
    // routine verifies the representable consequences and returns a unit-disc
    // value with certified error <2 ULP.
    [[nodiscard]] FixedComplex positive_pi_ratio_scaled(
        const BigUInt& j,
        const BigUInt& k,
        std::size_t sigma,
        std::size_t precision,
        RealExpTrace* trace = nullptr);

    [[nodiscard]] DyadicInterval pi_interval(
        std::size_t precision,
        PiIntervalTrace* trace = nullptr,
        bool* cache_hit = nullptr);

private:
    [[nodiscard]] DyadicInterval negative_interval(
        const BigUInt& j,
        const BigUInt& k,
        std::size_t output_precision,
        RealExpTrace& trace);

    const MultiplicationBackend& backend_;
    CostCounters* counters_;
    std::map<std::size_t, std::pair<DyadicInterval, PiIntervalTrace>> pi_cache_;
};

}  // namespace pnm
