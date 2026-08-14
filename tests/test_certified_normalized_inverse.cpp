#include "pnm/gaussian_resampling.hpp"
#include "pnm/normalized_inverse.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

#define PNM_CERT_CHECK(condition)                                               \
    do {                                                                        \
        if (!(condition)) {                                                     \
            throw std::runtime_error(                                           \
                std::string("check failed at line ") +                         \
                std::to_string(__LINE__) + ": " + #condition);                \
        }                                                                       \
    } while (false)

[[nodiscard]] pnm::FixedComplex small_value(std::size_t precision,
                                            int real_numerator,
                                            int imag_numerator,
                                            std::size_t denominator_bits = 8U) {
    const auto coordinate = [precision, denominator_bits](int numerator) {
        if (numerator == 0) {
            return pnm::SignedBigInt{};
        }
        pnm::BigUInt magnitude(
            static_cast<std::uint64_t>(numerator < 0 ? -numerator : numerator));
        magnitude <<= precision - denominator_bits;
        return pnm::SignedBigInt(numerator < 0 ? -1 : 1, std::move(magnitude));
    };
    return pnm::FixedComplex(
        precision, coordinate(real_numerator), coordinate(imag_numerator));
}

[[nodiscard]] std::vector<pnm::FixedComplex> deterministic_rhs(
    std::size_t precision,
    std::uint64_t seed,
    std::size_t length = 5U) {
    std::vector<pnm::FixedComplex> values;
    values.reserve(length);
    for (std::size_t index = 0U; index < length; ++index) {
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const int real = static_cast<int>((seed >> 32U) % 17U) - 8;
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const int imaginary = static_cast<int>((seed >> 32U) % 17U) - 8;
        values.push_back(small_value(precision, real, imaginary));
    }
    return values;
}

[[nodiscard]] pnm::SignedBigInt centered_remainder_ties_up(
    std::size_t index,
    std::size_t source,
    std::size_t target) {
    const pnm::BigUInt product = pnm::BigUInt::multiply_schoolbook(
        pnm::BigUInt(static_cast<std::uint64_t>(target)),
        pnm::BigUInt(static_cast<std::uint64_t>(index)));
    auto [quotient, remainder] = pnm::BigUInt::div_mod(
        product, pnm::BigUInt(static_cast<std::uint64_t>(source)));
    (void)quotient;
    const pnm::BigUInt complement =
        pnm::BigUInt(static_cast<std::uint64_t>(source)) - remainder;
    return remainder >= complement
               ? pnm::SignedBigInt(-1, complement)
               : pnm::SignedBigInt(1, remainder);
}

[[nodiscard]] std::size_t modular_offset(std::size_t base,
                                         std::ptrdiff_t offset,
                                         std::size_t modulus) {
    if (offset >= 0) {
        return (base + static_cast<std::size_t>(offset)) % modulus;
    }
    const std::size_t magnitude =
        static_cast<std::size_t>(-(offset + 1)) + 1U;
    return (base + modulus - magnitude % modulus) % modulus;
}

[[nodiscard]] pnm::BigUInt square(const pnm::SignedBigInt& value) {
    return pnm::BigUInt::multiply_schoolbook(
        value.magnitude(), value.magnitude());
}

void expect_invalid_argument(const auto& callback) {
    bool rejected = false;
    try {
        callback();
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    PNM_CERT_CHECK(rejected);
}

void test_public_gaussian_domain_is_enforced() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::GaussianResampler1D resampler(
        pnm::GaussianParameters{5U, 8U, 7U, precision}, backend);

    pnm::BigUInt outside = pnm::BigUInt::power_of_two(precision);
    outside.add_small(1U);
    const pnm::FixedComplex outside_disk(
        precision,
        pnm::SignedBigInt(1, std::move(outside)),
        pnm::SignedBigInt{});

    std::vector<pnm::FixedComplex> source(
        5U, small_value(precision, 1, 0));
    source[2] = outside_disk;
    expect_invalid_argument([&]() { (void)resampler.apply_A(source); });

    std::vector<pnm::FixedComplex> target(
        8U, small_value(precision, 1, 0));
    target[6] = outside_disk;
    expect_invalid_argument([&]() { (void)resampler.apply_B(target); });
}

void test_even_source_uses_paper_ties_up_convention() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t source = 8U;
    constexpr std::size_t target = 9U;
    constexpr std::size_t resampler_alpha = 6U;
    constexpr std::size_t inverse_alpha = 3U;
    constexpr std::size_t precision = 104U;
    constexpr std::size_t width = 3U;

    // At ell=4, t*ell/s = 9/2.  HvdH define [x]=floor(x+1/2), so the
    // nearest quotient is 5 and the centered numerator is -4.
    pnm::GaussianResampler1D resampler(
        pnm::GaussianParameters{
            source, target, resampler_alpha, precision},
        backend);
    PNM_CERT_CHECK(resampler.nearest_quotients().at(4U) == 5U);
    PNM_CERT_CHECK(
        resampler.centered_remainders().at(4U) ==
        pnm::SignedBigInt(-1, pnm::BigUInt(4U)));

    // Independently rebuild the ties-up retained coefficients for one basis
    // column.  Cancelling the diagonal makes the exact 2p-scale residual the
    // largest retained off-diagonal coefficient times the basis amplitude.
    // This catches a self-consistent certificate for the wrong ties-down
    // operator, which an ordinary residual test cannot detect.
    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{
            source, target, inverse_alpha, precision, width},
        backend);
    const std::size_t basis_column = 3U;
    const pnm::BigUInt amplitude =
        pnm::BigUInt::power_of_two(precision - 4U);
    std::vector<pnm::FixedComplex> candidate(
        source,
        pnm::FixedComplex(
            precision, pnm::SignedBigInt{}, pnm::SignedBigInt{}));
    candidate[basis_column] = pnm::FixedComplex(
        precision, pnm::SignedBigInt(1, amplitude), pnm::SignedBigInt{});
    std::vector<pnm::FixedComplex> rhs = candidate;

    pnm::CertifiedRealExponential exponentials(backend);
    const pnm::BigUInt denominator = pnm::BigUInt::multiply_schoolbook(
        pnm::BigUInt(source), pnm::BigUInt(source));
    const pnm::BigUInt alpha_square = pnm::BigUInt::multiply_schoolbook(
        pnm::BigUInt(inverse_alpha), pnm::BigUInt(inverse_alpha));
    pnm::BigUInt expected_residual;
    for (std::size_t row = 0U; row < source; ++row) {
        for (std::ptrdiff_t displacement =
                 -static_cast<std::ptrdiff_t>(width);
             displacement <= static_cast<std::ptrdiff_t>(width);
             ++displacement) {
            if (displacement == 0 ||
                modular_offset(row, displacement, source) != basis_column) {
                continue;
            }
            const std::size_t magnitude = displacement < 0
                                              ? static_cast<std::size_t>(
                                                    -(displacement + 1)) + 1U
                                              : static_cast<std::size_t>(displacement);
            pnm::SignedBigInt th(
                displacement < 0 ? -1 : 1,
                pnm::BigUInt::multiply_schoolbook(
                    pnm::BigUInt(target), pnm::BigUInt(magnitude)));
            const pnm::SignedBigInt first =
                th + centered_remainder_ties_up(row, source, target);
            const std::size_t column =
                modular_offset(row, displacement, source);
            pnm::BigUInt first_square = square(first);
            const pnm::BigUInt second_square = square(
                centered_remainder_ties_up(column, source, target));
            PNM_CERT_CHECK(first_square > second_square);
            first_square -= second_square;
            const pnm::BigUInt numerator = pnm::BigUInt::multiply_schoolbook(
                alpha_square, first_square);
            pnm::RealExpTrace trace;
            const pnm::FixedComplex coefficient = exponentials.negative_pi_ratio(
                numerator, denominator, precision, &trace);
            PNM_CERT_CHECK(trace.interval_certificate_holds);
            const pnm::BigUInt contribution = pnm::BigUInt::multiply_schoolbook(
                coefficient.real_scaled().magnitude(), amplitude);
            expected_residual = std::max(expected_residual, contribution);
        }
    }
    const auto certificate = inverse.verify_candidate(
        rhs, candidate, pnm::BigUInt::power_of_two(precision));
    PNM_CERT_CHECK(certificate.residual_units == expected_residual);
    PNM_CERT_CHECK(certificate.q_is_strictly_below_half);
}

void test_woodbury_candidate_is_residual_certified() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{5U, 8U, 7U, precision, 1U},
        backend);
    const auto rhs = deterministic_rhs(precision, 0x123456789abcdef0ULL);
    const auto certificate = inverse.solve(rhs, pnm::BigUInt(128U));
    PNM_CERT_CHECK(certificate.accepted);
    PNM_CERT_CHECK(
        certificate.candidate_method ==
        pnm::NormalizedCandidateMethod::banded_woodbury_lu);
    PNM_CERT_CHECK(certificate.q_is_strictly_below_one);
    PNM_CERT_CHECK(certificate.q_is_strictly_below_half);
    PNM_CERT_CHECK(certificate.residual_postcondition_holds);
    PNM_CERT_CHECK(certificate.solution_error_units <= pnm::BigUInt(128U));
    PNM_CERT_CHECK(certificate.candidate_precompute_operations > 0U);
    PNM_CERT_CHECK(certificate.candidate_rhs_operations > 0U);
    PNM_CERT_CHECK(!certificate.summary().empty());
}

void test_forged_candidates_are_rejected() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{5U, 8U, 7U, precision, 1U},
        backend);
    const auto rhs = deterministic_rhs(precision, 7U);
    const std::vector<pnm::FixedComplex> forged(
        5U,
        pnm::FixedComplex(
            precision, pnm::SignedBigInt{}, pnm::SignedBigInt{}));
    const auto rejected = inverse.verify_candidate(
        rhs, forged, pnm::BigUInt(128U));
    PNM_CERT_CHECK(!rejected.accepted);
    PNM_CERT_CHECK(rejected.residual_units > pnm::BigUInt{});
    PNM_CERT_CHECK(rejected.solution_error_units > pnm::BigUInt(128U));

    auto honest = inverse.solve(rhs, pnm::BigUInt(128U));
    PNM_CERT_CHECK(honest.accepted);
    std::vector<pnm::FixedComplex> perturbed = honest.candidate;
    pnm::BigUInt large_error = pnm::BigUInt::power_of_two(precision - 3U);
    pnm::SignedBigInt changed_real = perturbed[0].real_scaled();
    changed_real += pnm::SignedBigInt(1, std::move(large_error));
    perturbed[0] = pnm::FixedComplex(
        precision,
        std::move(changed_real),
        perturbed[0].imag_scaled());
    const auto perturbed_certificate = inverse.verify_candidate(
        rhs, perturbed, pnm::BigUInt(128U));
    PNM_CERT_CHECK(!perturbed_certificate.accepted);
}

void test_neumann_fallback_path_is_not_falsely_accepted() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{5U, 8U, 7U, precision, 1U},
        backend);
    const auto rhs = deterministic_rhs(precision, 11U);
    const auto certificate = inverse.solve(rhs, pnm::BigUInt{}, 2U);
    PNM_CERT_CHECK(!certificate.accepted);
    PNM_CERT_CHECK(
        certificate.candidate_method ==
        pnm::NormalizedCandidateMethod::neumann_fallback);
    PNM_CERT_CHECK(certificate.neumann_terms == 2U);
    PNM_CERT_CHECK(certificate.published_neumann_domain_holds);
    PNM_CERT_CHECK(certificate.fallback_was_permitted);
    PNM_CERT_CHECK(certificate.residual_postcondition_holds);
}

void test_relaxed_domain_does_not_mislabel_neumann_fallback() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const pnm::NormalizedInverseParameters parameters{
        5U, 8U, 2U, precision, 1U};
    PNM_CERT_CHECK(
        pnm::normalized_inverse_relaxed_certificate_domain(parameters));
    PNM_CERT_CHECK(
        !pnm::normalized_inverse_published_neumann_domain(parameters));
    pnm::ResidualCertifiedNormalizedInverse inverse(parameters, backend);
    const auto rhs = deterministic_rhs(precision, 0xfeedU);

    const auto accepted = inverse.solve(rhs, pnm::BigUInt(256U));
    PNM_CERT_CHECK(accepted.accepted);
    PNM_CERT_CHECK(accepted.relaxed_certificate_domain_holds);
    PNM_CERT_CHECK(!accepted.published_neumann_domain_holds);
    PNM_CERT_CHECK(
        accepted.candidate_method ==
        pnm::NormalizedCandidateMethod::banded_woodbury_lu);

    const auto rejected = inverse.solve(rhs, pnm::BigUInt{}, 8U);
    PNM_CERT_CHECK(!rejected.accepted);
    PNM_CERT_CHECK(!rejected.published_neumann_domain_holds);
    PNM_CERT_CHECK(!rejected.fallback_was_permitted);
    PNM_CERT_CHECK(rejected.neumann_terms == 0U);
    PNM_CERT_CHECK(
        rejected.candidate_method ==
        pnm::NormalizedCandidateMethod::banded_woodbury_lu);
}

void test_deterministic_randomized_candidates() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{5U, 8U, 7U, precision, 1U},
        backend);
    for (std::uint64_t seed = 1U; seed <= 24U; ++seed) {
        const auto certificate = inverse.solve(
            deterministic_rhs(precision, seed), pnm::BigUInt(192U));
        PNM_CERT_CHECK(certificate.accepted);
        PNM_CERT_CHECK(certificate.radius_budget_holds);
    }
}

void test_prepared_setup_is_reused_across_right_hand_sides() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<pnm::NormalizedInverseParameters> cases{
        {5U, 8U, 7U, precision, 0U},
        {5U, 8U, 7U, precision, 1U},
        {7U, 9U, 2U, precision, 2U},
        // Even source and the maximum collision-free width exercise the
        // ties-up convention together with a rank-six Woodbury core.
        {8U, 9U, 3U, precision, 3U},
    };

    std::uint64_t seed = 0x243f6a8885a308d3ULL;
    for (const auto& parameters : cases) {
        pnm::ResidualCertifiedNormalizedInverse inverse(parameters, backend);
        const pnm::BigUInt generous_budget =
            pnm::BigUInt::power_of_two(precision);
        const auto first_rhs = deterministic_rhs(
            precision, seed, parameters.source);
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const auto second_rhs = deterministic_rhs(
            precision, seed, parameters.source);
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;

        const auto first = inverse.solve(first_rhs, generous_budget);
        PNM_CERT_CHECK(first.accepted);
        PNM_CERT_CHECK(first.candidate_setup_succeeded);
        PNM_CERT_CHECK(first.candidate_setup_count == 1U);
        PNM_CERT_CHECK(
            first.candidate_precompute_operations ==
            first.candidate_setup_operations);
        PNM_CERT_CHECK(first.candidate_rhs_solve_count == 1U);
        PNM_CERT_CHECK(!first.candidate_setup_reused);
        PNM_CERT_CHECK(
            first.cumulative_candidate_rhs_operations ==
            first.candidate_rhs_operations);

        // Replay the accepted candidate through the exact residual checker.
        // This must neither trust nor mutate the prepared solve state.
        const auto replay = inverse.verify_candidate(
            first_rhs,
            first.candidate,
            generous_budget,
            pnm::NormalizedCandidateMethod::banded_woodbury_lu);
        PNM_CERT_CHECK(replay.accepted);
        PNM_CERT_CHECK(replay.residual_units == first.residual_units);
        PNM_CERT_CHECK(replay.full_residual_units == first.full_residual_units);
        PNM_CERT_CHECK(
            replay.solution_error_units == first.solution_error_units);

        // An unrelated forged candidate remains subject to the same exact
        // residual proof after preparation has occurred.
        const std::vector<pnm::FixedComplex> forged(
            parameters.source,
            pnm::FixedComplex(
                precision, pnm::SignedBigInt{}, pnm::SignedBigInt{}));
        const auto rejected = inverse.verify_candidate(
            first_rhs, forged, pnm::BigUInt{});
        PNM_CERT_CHECK(!rejected.accepted);
        PNM_CERT_CHECK(rejected.residual_units > pnm::BigUInt{});

        const auto second = inverse.solve(second_rhs, generous_budget);
        PNM_CERT_CHECK(second.accepted);
        PNM_CERT_CHECK(second.candidate_setup_succeeded);
        PNM_CERT_CHECK(second.candidate_setup_count == 1U);
        PNM_CERT_CHECK(second.candidate_setup_reused);
        PNM_CERT_CHECK(second.candidate_rhs_solve_count == 2U);
        PNM_CERT_CHECK(
            second.candidate_setup_operations ==
            first.candidate_setup_operations);
        PNM_CERT_CHECK(
            second.candidate_precompute_operations ==
            first.candidate_precompute_operations);
        PNM_CERT_CHECK(
            second.cumulative_candidate_rhs_operations ==
            first.cumulative_candidate_rhs_operations +
                second.candidate_rhs_operations);
    }
}

void test_nontrivial_woodbury_ranks_and_zero_width() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<pnm::NormalizedInverseParameters> cases{
        {7U, 9U, 2U, precision, 2U},
        {8U, 9U, 3U, precision, 3U},
    };
    std::uint64_t seed = 0x9e3779b97f4a7c15ULL;
    for (const auto& parameters : cases) {
        pnm::ResidualCertifiedNormalizedInverse inverse(parameters, backend);
        const auto rhs = deterministic_rhs(
            precision, seed, parameters.source);
        seed ^= seed << 7U;
        const auto certificate = inverse.solve(rhs, pnm::BigUInt(4096U));
        PNM_CERT_CHECK(certificate.accepted);
        PNM_CERT_CHECK(certificate.q_is_strictly_below_half);
        PNM_CERT_CHECK(
            certificate.candidate_method ==
            pnm::NormalizedCandidateMethod::banded_woodbury_lu);
        PNM_CERT_CHECK(certificate.candidate_precompute_operations > 0U);
    }

    const pnm::NormalizedInverseParameters identity_band{
        5U, 8U, 7U, precision, 0U};
    pnm::ResidualCertifiedNormalizedInverse inverse(identity_band, backend);
    const auto rhs = deterministic_rhs(precision, 0x1020304050607080ULL);
    const auto certificate = inverse.solve(
        rhs, pnm::BigUInt::power_of_two(precision));
    PNM_CERT_CHECK(certificate.accepted);
    PNM_CERT_CHECK(certificate.candidate.size() == rhs.size());
    for (std::size_t index = 0U; index < rhs.size(); ++index) {
        PNM_CERT_CHECK(
            certificate.candidate[index].real_scaled() ==
            rhs[index].real_scaled());
        PNM_CERT_CHECK(
            certificate.candidate[index].imag_scaled() ==
            rhs[index].imag_scaled());
    }
}

void test_normalized_domain_rejections() {
    pnm::SchoolbookBackend backend;
    expect_invalid_argument([&]() {
        (void)pnm::ResidualCertifiedNormalizedInverse(
            pnm::NormalizedInverseParameters{5U, 8U, 7U, 100U, 1U},
            backend);
    });
    expect_invalid_argument([&]() {
        (void)pnm::ResidualCertifiedNormalizedInverse(
            pnm::NormalizedInverseParameters{5U, 8U, 7U, 104U, 3U},
            backend);
    });

    pnm::ResidualCertifiedNormalizedInverse inverse(
        pnm::NormalizedInverseParameters{5U, 8U, 7U, 104U, 1U},
        backend);
    auto rhs = deterministic_rhs(104U, 99U);
    pnm::BigUInt outside = pnm::BigUInt::power_of_two(104U);
    outside.add_small(1U);
    rhs[0] = pnm::FixedComplex(
        104U,
        pnm::SignedBigInt(1, std::move(outside)),
        pnm::SignedBigInt{});
    expect_invalid_argument(
        [&]() { (void)inverse.solve(rhs, pnm::BigUInt(128U)); });

    const auto valid_rhs = deterministic_rhs(104U, 100U);
    expect_invalid_argument([&]() {
        (void)inverse.solve(
            valid_rhs,
            pnm::BigUInt(128U),
            std::numeric_limits<std::size_t>::max());
    });
}

}  // namespace

int main() {
    try {
        test_public_gaussian_domain_is_enforced();
        test_even_source_uses_paper_ties_up_convention();
        test_woodbury_candidate_is_residual_certified();
        test_forged_candidates_are_rejected();
        test_neumann_fallback_path_is_not_falsely_accepted();
        test_relaxed_domain_does_not_mislabel_neumann_fallback();
        test_deterministic_randomized_candidates();
        test_prepared_setup_is_reused_across_right_hand_sides();
        test_nontrivial_woodbury_ranks_and_zero_width();
        test_normalized_domain_rejections();
        std::cout << "certified normalized inverse: 10/10 test groups passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "certified normalized inverse test failed: "
                  << error.what() << '\n';
        return 1;
    }
}
