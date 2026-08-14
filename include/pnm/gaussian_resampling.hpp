#pragma once

#include "pnm/complex_tensor.hpp"
#include "pnm/real_exp.hpp"

#include <cstddef>
#include <map>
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
    bool inverse_tail_certificate_holds = false;
    bool neumann_tail_certificate_holds = false;
    bool tape_bound_holds = false;
    bool all_outputs_in_unit_disk = false;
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
};

}  // namespace pnm
