#pragma once

#include "pnm/coprime_transform.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

struct IntegerMultiplicationProfile {
    std::vector<std::size_t> source_shape;
    std::vector<std::size_t> target_shape;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;
    std::size_t chunk_bits = 0U;
    bool theorem_profile = false;
    std::string name;
};

struct IntegerReductionTrace {
    IntegerMultiplicationProfile profile;
    std::size_t input_bits = 0U;
    std::size_t chunks = 0U;
    std::size_t source_points = 0U;
    std::size_t target_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t polynomial_degree_bound = 0U;
    bool no_cyclic_wrap = false;
    bool pairwise_coprime_source = false;
    bool profile_hypotheses_hold = false;

    std::size_t forward_layout_comparisons = 0U;
    std::size_t forward_layout_moves = 0U;
    std::size_t inverse_layout_comparisons = 0U;
    std::size_t inverse_layout_moves = 0U;
    std::size_t overlap_add_coefficients = 0U;

    CoprimeConvolutionTrace convolution;
    CostCounters convolution_counters;
    CostCounters recovery_counters;

    BigUInt recovery_error_units;
    BigUInt recovery_scale;
    bool quarter_error_certificate_holds = false;
    bool all_imaginary_coordinates_round_to_zero = false;
    bool all_coefficients_nonnegative = false;
    std::size_t maximum_recovered_coefficient_bits = 0U;
    bool three_b_coefficient_bound_holds = false;
    bool reconstruction_certificate_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Proposition 5.4 for an explicit admissible profile.  Every multiplication
// inside Propositions 5.2--5.3 is routed through `backend`, so passing a
// recursive backend closes the self-reference required by the main algorithm.
[[nodiscard]] BigUInt multiply_via_section_5(
    const BigUInt& lhs,
    const BigUInt& rhs,
    const IntegerMultiplicationProfile& profile,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    IntegerReductionTrace* trace = nullptr);

// A deliberately small, fully executable profile used to exercise the entire
// Proposition 5.4 reduction.  It is not the asymptotic theorem profile; the
// theorem profile is certified separately by Section5TheoremCertificate.
[[nodiscard]] IntegerMultiplicationProfile executable_section_5_profile();

}  // namespace pnm
