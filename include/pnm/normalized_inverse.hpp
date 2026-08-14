#pragma once

#include "pnm/fixed_complex.hpp"
#include "pnm/real_exp.hpp"

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace pnm {

// Parameters for the normalized one-dimensional Gaussian system N = I + E
// occurring in Harvey--van der Hoeven, Lemma 4.6.  This component deliberately
// has a separate public type from GaussianResampler1D: a candidate solve is not
// silently substituted into Proposition 4.7 until its residual certificate has
// been checked.
struct NormalizedInverseParameters {
    std::size_t source = 0U;
    std::size_t target = 0U;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;
    std::size_t band_width = 0U;
};

// The residual proof only needs the Lemma-4.6 contraction endpoint.  It does
// not inherit Proposition 4.7's alpha^4(t-s)>ps hypothesis.
[[nodiscard]] bool normalized_inverse_relaxed_certificate_domain(
    const NormalizedInverseParameters& parameters);

// The truncation count used by the published fixed-point Neumann construction
// additionally depends on the stronger Proposition-4.7 inequalities.
[[nodiscard]] bool normalized_inverse_published_neumann_domain(
    const NormalizedInverseParameters& parameters);

enum class NormalizedCandidateMethod {
    banded_woodbury_lu,
    neumann_fallback,
    externally_supplied,
};

// All integer bounds have an explicit common scale:
//
//   matrix_*_units, q_upper_units, candidate_norm_units, solution_error_units
//       are measured in units of 2^-p;
//   residual_units and full_residual_units are measured in units of 2^-2p.
//
// The acceptance proof is
//
//   ||x_hat - N^-1 y||_inf,1
//       <= (||y-N_hat x_hat|| + delta ||x_hat||) / (1-q),
//
// where q >= ||N-I||, delta >= ||N-N_hat||, and every quantity on the
// right is computed with exact integers.  The norm on a complex coordinate is
// |Re|+|Im|.  Candidate arithmetic is never part of the proof.
struct NormalizedInverseCertificate {
    NormalizedInverseParameters parameters;
    NormalizedCandidateMethod candidate_method =
        NormalizedCandidateMethod::externally_supplied;
    // `candidate_precompute_operations` is retained as the serialized legacy
    // name for the one-time prepared setup cost.  It is always equal to
    // `candidate_setup_operations`; neither counter is charged again when a
    // second right-hand side is solved by the same object.
    std::size_t candidate_precompute_operations = 0U;
    std::size_t candidate_setup_operations = 0U;
    std::size_t candidate_setup_count = 0U;
    bool candidate_setup_succeeded = false;
    bool candidate_setup_reused = false;
    // Work for the candidate represented by this certificate.  For the fast
    // method this is one prepared solve; for a fallback certificate it is the
    // work in the displayed truncated-Neumann candidate.
    std::size_t candidate_rhs_operations = 0U;
    // Cumulative prepared-solve counters, excluding fallback work and exact
    // residual verification.  These make setup amortization directly
    // testable without trusting wall-clock measurements.
    std::size_t candidate_rhs_solve_count = 0U;
    std::size_t cumulative_candidate_rhs_operations = 0U;
    std::size_t neumann_terms = 0U;
    bool relaxed_certificate_domain_holds = false;
    bool published_neumann_domain_holds = false;
    bool fallback_was_permitted = false;
    bool all_inputs_in_unit_disk = false;
    bool q_is_strictly_below_one = false;
    // Diagnostic only.  Candidate stability is never inferred from this bit;
    // acceptance remains entirely a posteriori and residual based.
    bool q_is_strictly_below_half = false;
    bool residual_postcondition_holds = false;
    bool radius_budget_holds = false;
    bool accepted = false;
    BigUInt retained_row_sum_units;
    BigUInt retained_coefficient_error_units;
    BigUInt omitted_tail_units;
    BigUInt matrix_error_units;
    BigUInt q_upper_units;
    BigUInt residual_units;
    BigUInt candidate_norm_units;
    BigUInt full_residual_units;
    BigUInt solution_error_units;
    BigUInt radius_budget_units;
    std::vector<FixedComplex> candidate;

    [[nodiscard]] std::string summary() const;
};

// A residual-certified experimental fast inverse for N=I+E.
//
// The ordinary band is factorized by no-pivot fixed-point LU and the circular
// corners are restored with a rank-2w Woodbury correction.  This generator is
// intentionally untrusted.  verify_candidate() recomputes the residual using
// exact products at scale 2^-2p, includes <2 ULP error for every certified
// exponential coefficient, bounds the infinite omitted Gaussian tail, and
// proves invertibility by q<1.  If the LU candidate misses the requested
// radius, solve() may use the paper's truncated Neumann shape only when the
// stronger Proposition-4.7 domain predicate also holds.
class ResidualCertifiedNormalizedInverse {
public:
    ResidualCertifiedNormalizedInverse(
        NormalizedInverseParameters parameters,
        const MultiplicationBackend& backend,
        CostCounters* counters = nullptr);

    [[nodiscard]] const NormalizedInverseParameters& parameters() const noexcept {
        return parameters_;
    }

    [[nodiscard]] NormalizedInverseCertificate solve(
        const std::vector<FixedComplex>& right_hand_side,
        const BigUInt& radius_budget_units,
        std::size_t maximum_neumann_terms = 128U);

    // Public by design: tests and callers can submit adversarial or externally
    // generated candidates.  Acceptance does not depend on their provenance.
    [[nodiscard]] NormalizedInverseCertificate verify_candidate(
        const std::vector<FixedComplex>& right_hand_side,
        const std::vector<FixedComplex>& candidate,
        const BigUInt& radius_budget_units,
        NormalizedCandidateMethod method =
            NormalizedCandidateMethod::externally_supplied) const;

private:
    struct PreparedWoodbury;

    struct BandEntry {
        std::ptrdiff_t displacement = 0;
        std::size_t column = 0U;
        SignedBigInt coefficient_scaled;
    };

    [[nodiscard]] std::vector<FixedComplex> woodbury_candidate(
        const std::vector<FixedComplex>& right_hand_side,
        std::size_t& rhs_operations) const;
    [[nodiscard]] std::vector<FixedComplex> neumann_step(
        const std::vector<FixedComplex>& value,
        std::size_t& rhs_operations) const;
    void require_vector_domain(const std::vector<FixedComplex>& values,
                               std::size_t expected_size,
                               bool require_unit_disk) const;

    NormalizedInverseParameters parameters_;
    const MultiplicationBackend& backend_;
    CostCounters* counters_;
    std::vector<std::vector<BandEntry>> band_rows_;
    BigUInt retained_row_sum_units_;
    BigUInt retained_coefficient_error_units_;
    BigUInt omitted_tail_units_;
    BigUInt matrix_error_units_;
    BigUInt q_upper_units_;
    std::shared_ptr<const PreparedWoodbury> prepared_woodbury_;
    std::size_t candidate_setup_operations_ = 0U;
    std::size_t candidate_setup_count_ = 0U;
    bool candidate_setup_succeeded_ = false;
    std::size_t candidate_rhs_solve_count_ = 0U;
    std::size_t cumulative_candidate_rhs_operations_ = 0U;
};

}  // namespace pnm
