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
    // Reserved provenance bit.  multiply_via_section_5 rejects `true` until a
    // source-refined theorem-profile constructor can authenticate it; callers
    // cannot promote a reduced profile by mutating this field.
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
// recursive backend routes those multiplication requests back through
// Section 5 and closes the finite executable call graph.  This interface alone
// does not provide a uniform theorem-profile recurrence.
[[nodiscard]] BigUInt multiply_via_section_5(
    const BigUInt& lhs,
    const BigUInt& rhs,
    const IntegerMultiplicationProfile& profile,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    IntegerReductionTrace* trace = nullptr,
    const ResidualGaussianTensorOptions* residual_options = nullptr);

// A deliberately small, fully executable profile used to exercise the entire
// Proposition 5.4 reduction.  It is not the asymptotic theorem profile; the
// theorem profile is certified separately by Section5TheoremCertificate.
[[nodiscard]] IntegerMultiplicationProfile executable_section_5_profile();

// Reduced but complete Proposition-5.4 profile whose Gaussian inverse lies in
// the relaxed Lemma-4.6 regime and fails the published Neumann hypothesis.
// It is an executable integration witness, not an asymptotically contracting
// theorem profile.
[[nodiscard]] IntegerMultiplicationProfile
executable_section_5_residual_profile();

[[nodiscard]] ResidualGaussianTensorOptions
executable_section_5_residual_options();

}  // namespace pnm
