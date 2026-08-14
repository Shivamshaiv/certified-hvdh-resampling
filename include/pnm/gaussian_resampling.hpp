#pragma once

#include "pnm/complex_tensor.hpp"
#include "pnm/normalized_inverse.hpp"
#include "pnm/real_exp.hpp"

#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace pnm {

struct GaussianParameters {
    std::size_t source = 0U;
    std::size_t target = 0U;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;

    [[nodiscard]] std::size_t gamma() const;
};

// Section 4.4.2 residual-certified replacement for the published truncated
// Neumann construction of J_0.  The radius is measured in complex L1 ULPs at
// precision p.  A zero radius is permitted as an explicit rejection test, but
// apply_B then succeeds only if the exact residual certificate actually meets
// that budget.
struct ResidualGaussianInverseOptions {
    std::size_t band_width = 0U;
    BigUInt inverse_radius_budget_units;
    std::size_t maximum_neumann_terms = 128U;
};

struct GaussianMapTrace {
    GaussianParameters parameters;
    std::size_t source_truncation_radius = 0U;
    std::size_t inverse_truncation_radius = 0U;
    std::size_t neumann_terms = 0U;
    std::size_t gaussian_weights = 0U;
    std::size_t complex_products = 0U;
    std::size_t exact_coordinate_additions = 0U;
    std::size_t tape_head_moves = 0U;
    std::size_t tape_head_move_bound = 0U;
    std::size_t permutation_sort_comparisons = 0U;
    std::size_t permutation_sort_moves = 0U;
    std::size_t maximum_exp_taylor_terms = 0U;
    std::size_t maximum_exp_temporary_bits = 0U;
    bool parameter_certificate_holds = false;
    bool source_tail_certificate_holds = false;
    bool source_term_count_certificate_holds = false;
    bool source_exponential_certificates_hold = false;
    bool source_error_certificate_holds = false;
    bool source_map_norm_certificate_holds = false;
    bool source_error_implies_16p = false;
    bool inverse_tail_certificate_holds = false;
    bool neumann_tail_certificate_holds = false;
    bool residual_inverse_used = false;
    bool inverse_solution_certificate_holds = false;
    bool half_candidate_in_unit_disk = false;
    bool diagonal_weight_certificate_holds = false;
    bool map_norm_certificate_holds = false;
    bool tape_bound_holds = false;
    // `tape_bound_holds` covers the literal Gaussian strip/permutation path.
    // This stronger bit is false when the residual solver's setup, solve, and
    // verification work has not yet been refined to the multitape ledger.
    bool complete_tape_cost_certificate_holds = false;
    bool all_outputs_in_unit_disk = false;
    std::size_t maximum_source_retained_terms = 0U;
    BigUInt maximum_source_coefficient_error_units;
    BigUInt maximum_source_product_rounding_error_units;
    BigUInt source_tail_error_units;
    BigUInt source_map_norm_upper_units;
    BigUInt inverse_solution_error_units;
    BigUInt half_inverse_error_units;
    BigUInt half_candidate_norm_units;
    BigUInt maximum_diagonal_weight_units;
    BigUInt maximum_diagonal_weight_error_units;
    BigUInt map_norm_upper_units;
    NormalizedInverseCertificate normalized_inverse;
    ErrorBound a_error = ErrorBound::exact_zero();
    ErrorBound e_error = ErrorBound::exact_zero();
    ErrorBound j_error = ErrorBound::exact_zero();
    ErrorBound d_error = ErrorBound::exact_zero();
    ErrorBound output_error = ErrorBound::exact_zero();

    [[nodiscard]] std::string summary() const;
};

// Proposition 4.7.  The input and output vectors use the same fixed precision
// p.  The constructor verifies all integer hypotheses exactly, including
//   alpha^4 (t-s) > p s.
// Both public maps reject coordinates outside the closed unit disk; this is a
// theorem precondition, not merely an output diagnostic.
class GaussianResampler1D {
public:
    GaussianResampler1D(GaussianParameters parameters,
                        const MultiplicationBackend& backend,
                        CostCounters* counters = nullptr);

    // Constructs the same A and B maps, but replaces J_0 by the prepared,
    // residual-certified normalized inverse.  This overload accepts the
    // relaxed Lemma-4.6 gap alpha^2 (t-s) >= s while retaining the remaining
    // finite fixed-point hypotheses needed by the complete Gaussian map.
    GaussianResampler1D(GaussianParameters parameters,
                        ResidualGaussianInverseOptions residual_options,
                        const MultiplicationBackend& backend,
                        CostCounters* counters = nullptr);

    [[nodiscard]] const GaussianParameters& parameters() const noexcept {
        return parameters_;
    }

    // Exact finite parameter plan used by C and by the normalized inverse.
    // Exposing it makes the paper's ties-up nearest-integer convention
    // independently regression-testable, including even source lengths.
    [[nodiscard]] const std::vector<std::size_t>& nearest_quotients() const noexcept {
        return nearest_quotient_;
    }
    [[nodiscard]] const std::vector<SignedBigInt>& centered_remainders() const noexcept {
        return centered_remainder_;
    }

    // A = S/2 : C^s -> C^t.
    [[nodiscard]] std::vector<FixedComplex> apply_A(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace* trace = nullptr);

    // B = P_s^{-1} D_0 J_0 C P_t : C^t -> C^s.
    [[nodiscard]] std::vector<FixedComplex> apply_B(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace* trace = nullptr);

private:
    void initialize_index_plan();
    [[nodiscard]] std::vector<FixedComplex> apply_E(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace);
    [[nodiscard]] std::vector<FixedComplex> apply_J0(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace);
    [[nodiscard]] std::vector<FixedComplex> apply_D0(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace);
    [[nodiscard]] std::vector<FixedComplex> apply_Pt(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace) const;
    [[nodiscard]] std::vector<FixedComplex> apply_C(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace) const;
    [[nodiscard]] std::vector<FixedComplex> apply_Ps_inverse(
        const std::vector<FixedComplex>& input,
        GaussianMapTrace& trace) const;

    GaussianParameters parameters_;
    const MultiplicationBackend& backend_;
    CostCounters* counters_;
    CertifiedRealExponential exponentials_;
    std::vector<std::size_t> nearest_quotient_;
    std::vector<SignedBigInt> centered_remainder_;
    std::map<BigUInt, FixedComplex> source_weight_cache_;
    std::map<BigUInt, FixedComplex> inverse_weight_cache_;
    std::map<BigUInt, FixedComplex> diagonal_weight_cache_;
    std::optional<ResidualGaussianInverseOptions> residual_options_;
    std::unique_ptr<ResidualCertifiedNormalizedInverse> residual_inverse_;
};

struct ResidualGaussianTensorOptions {
    std::vector<std::size_t> band_widths;
    BigUInt inverse_radius_budget_units;
    std::size_t maximum_neumann_terms = 128U;
};

struct GaussianTensorTrace {
    std::vector<std::size_t> source_shape;
    std::vector<std::size_t> target_shape;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;
    std::size_t gamma = 0U;
    std::size_t axis_maps = 0U;
    std::size_t layout_sort_comparisons = 0U;
    std::size_t layout_sort_moves = 0U;
    std::size_t layout_move_bound = 0U;
    bool layout_bound_holds = false;
    bool all_axis_certificates_hold = false;
    bool residual_inverse_used = false;
    bool composed_error_certificate_holds = false;
    bool all_outputs_in_unit_disk = false;
    ErrorBound output_error = ErrorBound::exact_zero();
    std::vector<GaussianMapTrace> axes;

    [[nodiscard]] std::string summary() const;
};

// Theorem 4.1, obtained by tensoring Proposition 4.7 along each axis.  Axis
// exposure/restoration is implemented by an explicit stable merge sort on
// integer labels, so every non-contiguous layout operation is a sequential
// scan with a charged comparison/move count.
class GaussianTensorResampler {
public:
    GaussianTensorResampler(std::vector<std::size_t> source_shape,
                            std::vector<std::size_t> target_shape,
                            std::size_t alpha,
                            std::size_t precision,
                            const MultiplicationBackend& backend,
                            CostCounters* counters = nullptr);

    GaussianTensorResampler(std::vector<std::size_t> source_shape,
                            std::vector<std::size_t> target_shape,
                            std::size_t alpha,
                            std::size_t precision,
                            ResidualGaussianTensorOptions residual_options,
                            const MultiplicationBackend& backend,
                            CostCounters* counters = nullptr);

    [[nodiscard]] std::size_t gamma() const;

    [[nodiscard]] ComplexTensor apply_A(
        const ComplexTensor& input,
        GaussianTensorTrace* trace = nullptr);

    [[nodiscard]] ComplexTensor apply_B(
        const ComplexTensor& input,
        GaussianTensorTrace* trace = nullptr);

private:
    std::vector<std::size_t> source_shape_;
    std::vector<std::size_t> target_shape_;
    std::size_t alpha_;
    std::size_t precision_;
    const MultiplicationBackend& backend_;
    CostCounters* counters_;
    std::optional<ResidualGaussianTensorOptions> residual_options_;
    std::vector<std::unique_ptr<GaussianResampler1D>> axis_resamplers_;
};

}  // namespace pnm
