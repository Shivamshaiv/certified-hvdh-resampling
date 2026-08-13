#pragma once

#include "pnm/error_bound.hpp"
#include "pnm/synthetic_ring.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

struct SyntheticFftTrace {
    std::size_t transform_length = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t precision = 0U;
    std::size_t stages = 0U;
    std::size_t butterflies = 0U;
    std::size_t ring_half_operations = 0U;
    std::size_t coordinate_half_rounds = 0U;
    std::size_t twiddle_rotations = 0U;
    std::size_t twiddle_coefficient_moves = 0U;
    std::size_t interleave_ring_moves = 0U;
    ErrorBound error_bound = ErrorBound::exact_zero();

    [[nodiscard]] std::string summary() const;
};

// Lemma 3.2: normalized synthetic DFT G_t over
// R = C[y]/(y^r + 1), where t is a power-of-two divisor of 2r.
//
// The implementation uses the paper's radix-two decimation-in-frequency
// recursion.  Multiplication by powers of y is an exact signed coefficient
// permutation; the only numerical errors come from half-add/subtract butterflies.
//
// Mathematical precondition: every input coefficient lies in the closed complex
// unit disc, i.e. input is an element of R~_o^t in the paper's notation.  The
// implementation checks shape/divisibility, while callers and higher-level proof
// certificates are responsible for this unit-ball precondition.
[[nodiscard]] std::vector<SyntheticRingElement> synthetic_fft_normalized(
    const std::vector<SyntheticRingElement>& input,
    bool inverse = false,
    CostCounters* counters = nullptr,
    SyntheticFftTrace* trace = nullptr);

}  // namespace pnm
