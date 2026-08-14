#include "pnm/coprime_transform.hpp"
#include "pnm/gaussian_resampling.hpp"
#include "pnm/integer_reduction.hpp"

#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

#define PNM_GAUSSIAN_CHECK(condition)                                           \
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
                                            std::size_t denominator_bits = 9U) {
    const auto coordinate = [precision, denominator_bits](int numerator) {
        if (numerator == 0) {
            return pnm::SignedBigInt{};
        }
        pnm::BigUInt magnitude(
            static_cast<std::uint64_t>(numerator < 0 ? -numerator : numerator));
        magnitude <<= precision - denominator_bits;
        return pnm::SignedBigInt(
            numerator < 0 ? -1 : 1, std::move(magnitude));
    };
    return pnm::FixedComplex(
        precision, coordinate(real_numerator), coordinate(imag_numerator));
}

[[nodiscard]] std::vector<pnm::FixedComplex> deterministic_values(
    std::size_t precision,
    std::size_t length,
    std::uint64_t seed) {
    std::vector<pnm::FixedComplex> values;
    values.reserve(length);
    for (std::size_t index = 0U; index < length; ++index) {
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const int real = static_cast<int>((seed >> 32U) % 15U) - 7;
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const int imaginary = static_cast<int>((seed >> 32U) % 15U) - 7;
        values.push_back(small_value(precision, real, imaginary));
    }
    return values;
}

[[nodiscard]] pnm::BigUInt ceil_half(const pnm::BigUInt& value) {
    auto [quotient, remainder] = pnm::BigUInt::div_mod(
        value, pnm::BigUInt(2U));
    if (!remainder.is_zero()) {
        quotient.add_small(1U);
    }
    return quotient;
}

[[nodiscard]] pnm::BigUInt coordinate_difference_l1(
    const pnm::FixedComplex& lhs,
    const pnm::FixedComplex& rhs) {
    pnm::SignedBigInt real = lhs.real_scaled() - rhs.real_scaled();
    pnm::SignedBigInt imaginary = lhs.imag_scaled() - rhs.imag_scaled();
    return real.magnitude() + imaginary.magnitude();
}

void test_relaxed_one_dimensional_composition() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const pnm::GaussianParameters parameters{5U, 8U, 2U, precision};
    const pnm::ResidualGaussianInverseOptions options{
        .band_width = 1U,
        .inverse_radius_budget_units = pnm::BigUInt(4096U),
        .maximum_neumann_terms = 16U,
    };
    pnm::GaussianResampler1D resampler(parameters, options, backend);
    const auto input = deterministic_values(
        precision, parameters.target, 0x6a09e667f3bcc909ULL);

    pnm::GaussianMapTrace first;
    const auto first_output = resampler.apply_B(input, &first);
    PNM_GAUSSIAN_CHECK(first_output.size() == parameters.source);
    PNM_GAUSSIAN_CHECK(first.residual_inverse_used);
    PNM_GAUSSIAN_CHECK(first.inverse_solution_certificate_holds);
    PNM_GAUSSIAN_CHECK(first.normalized_inverse.accepted);
    PNM_GAUSSIAN_CHECK(!first.normalized_inverse.published_neumann_domain_holds);
    PNM_GAUSSIAN_CHECK(first.normalized_inverse.q_is_strictly_below_half);
    PNM_GAUSSIAN_CHECK(first.half_candidate_in_unit_disk);
    PNM_GAUSSIAN_CHECK(first.diagonal_weight_certificate_holds);
    PNM_GAUSSIAN_CHECK(first.map_norm_certificate_holds);
    PNM_GAUSSIAN_CHECK(first.all_outputs_in_unit_disk);
    PNM_GAUSSIAN_CHECK(first.tape_bound_holds);
    PNM_GAUSSIAN_CHECK(!first.complete_tape_cost_certificate_holds);
    PNM_GAUSSIAN_CHECK(first.normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(first.normalized_inverse.candidate_rhs_solve_count == 1U);
    PNM_GAUSSIAN_CHECK(!first.normalized_inverse.candidate_setup_reused);

    pnm::BigUInt expected = ceil_half(
        first.normalized_inverse.solution_error_units);
    expected.add_small(5U);
    PNM_GAUSSIAN_CHECK(first.output_error.strict);
    PNM_GAUSSIAN_CHECK(first.output_error.units == expected);
    PNM_GAUSSIAN_CHECK(
        first.output_error.units <
        pnm::BigUInt::multiply_schoolbook(
            pnm::BigUInt(precision), pnm::BigUInt(precision)));

    // A second right-hand side on the same map must reuse the prepared band
    // and Woodbury factors while retaining an independent exact residual.
    const auto second_input = deterministic_values(
        precision, parameters.target, 0xbb67ae8584caa73bULL);
    pnm::GaussianMapTrace second;
    const auto second_output = resampler.apply_B(second_input, &second);
    PNM_GAUSSIAN_CHECK(second_output.size() == parameters.source);
    PNM_GAUSSIAN_CHECK(second.normalized_inverse.accepted);
    PNM_GAUSSIAN_CHECK(second.normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(second.normalized_inverse.candidate_setup_reused);
    PNM_GAUSSIAN_CHECK(second.normalized_inverse.candidate_rhs_solve_count == 2U);
    PNM_GAUSSIAN_CHECK(
        second.normalized_inverse.candidate_setup_operations ==
        first.normalized_inverse.candidate_setup_operations);
}

void test_published_and_residual_paths_enclose_the_same_map() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const pnm::GaussianParameters parameters{5U, 8U, 7U, precision};
    const auto input = deterministic_values(
        precision, parameters.target, 0x3c6ef372fe94f82bULL);
    pnm::GaussianResampler1D published(parameters, backend);
    pnm::GaussianResampler1D residual(
        parameters,
        pnm::ResidualGaussianInverseOptions{
            .band_width = 1U,
            .inverse_radius_budget_units = pnm::BigUInt(4096U),
            .maximum_neumann_terms = 32U,
        },
        backend);

    pnm::GaussianMapTrace published_trace;
    pnm::GaussianMapTrace residual_trace;
    const auto published_output = published.apply_B(input, &published_trace);
    const auto residual_output = residual.apply_B(input, &residual_trace);
    PNM_GAUSSIAN_CHECK(published_trace.complete_tape_cost_certificate_holds);
    PNM_GAUSSIAN_CHECK(!residual_trace.complete_tape_cost_certificate_holds);
    pnm::BigUInt joint_radius =
        published_trace.output_error.units + residual_trace.output_error.units;
    for (std::size_t index = 0U; index < parameters.source; ++index) {
        PNM_GAUSSIAN_CHECK(
            coordinate_difference_l1(
                published_output[index], residual_output[index]) < joint_radius);
    }
}

void test_relaxed_tensor_composition_and_setup_reuse() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<std::size_t> source_shape{5U, 7U};
    const std::vector<std::size_t> target_shape{8U, 9U};
    pnm::GaussianTensorResampler resampler(
        source_shape,
        target_shape,
        2U,
        precision,
        pnm::ResidualGaussianTensorOptions{
            .band_widths = {2U, 3U},
            .inverse_radius_budget_units = pnm::BigUInt(8192U),
            .maximum_neumann_terms = 16U,
        },
        backend);
    pnm::ComplexTensor input(
        target_shape,
        deterministic_values(precision, 72U, 0xa54ff53a5f1d36f1ULL));

    pnm::GaussianTensorTrace trace;
    const pnm::ComplexTensor output = resampler.apply_B(input, &trace);
    PNM_GAUSSIAN_CHECK(output.shape() == source_shape);
    PNM_GAUSSIAN_CHECK(trace.residual_inverse_used);
    PNM_GAUSSIAN_CHECK(trace.all_axis_certificates_hold);
    PNM_GAUSSIAN_CHECK(trace.composed_error_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.all_outputs_in_unit_disk);
    PNM_GAUSSIAN_CHECK(trace.axes.size() == 2U);
    // Reverse-axis execution: eight length-seven lines, then seven length-five
    // lines.  Each family shares one prepared factorization.
    PNM_GAUSSIAN_CHECK(
        trace.axes[0].normalized_inverse.candidate_rhs_solve_count == 8U);
    PNM_GAUSSIAN_CHECK(
        trace.axes[1].normalized_inverse.candidate_rhs_solve_count == 7U);
    PNM_GAUSSIAN_CHECK(
        trace.axes[0].normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(
        trace.axes[1].normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(
        trace.axes[0].normalized_inverse.candidate_setup_reused);
    PNM_GAUSSIAN_CHECK(
        trace.axes[1].normalized_inverse.candidate_setup_reused);

    pnm::BigUInt published_envelope = pnm::BigUInt::multiply_schoolbook(
        pnm::BigUInt(precision), pnm::BigUInt(precision));
    published_envelope.multiply_small(
        static_cast<std::uint32_t>(source_shape.size()));
    PNM_GAUSSIAN_CHECK(trace.output_error.units <= published_envelope);

    pnm::ComplexTensor second_input(
        target_shape,
        deterministic_values(precision, 72U, 0x1f83d9abfb41bd6bULL));
    pnm::GaussianTensorTrace second_trace;
    (void)resampler.apply_B(second_input, &second_trace);
    PNM_GAUSSIAN_CHECK(
        second_trace.axes[0].normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(
        second_trace.axes[1].normalized_inverse.candidate_setup_count == 1U);
    PNM_GAUSSIAN_CHECK(
        second_trace.axes[0].normalized_inverse.candidate_rhs_solve_count == 16U);
    PNM_GAUSSIAN_CHECK(
        second_trace.axes[1].normalized_inverse.candidate_rhs_solve_count == 14U);
}

void test_strict_inverse_budget_rejects_complete_map() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    pnm::GaussianResampler1D resampler(
        pnm::GaussianParameters{5U, 8U, 2U, precision},
        pnm::ResidualGaussianInverseOptions{
            .band_width = 1U,
            .inverse_radius_budget_units = pnm::BigUInt{},
            .maximum_neumann_terms = 8U,
        },
        backend);
    const auto input = deterministic_values(precision, 8U, 0x510e527fade682d1ULL);
    bool rejected = false;
    try {
        (void)resampler.apply_B(input);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    PNM_GAUSSIAN_CHECK(rejected);
}

void test_forward_a_exact_ledger_and_open_boundary() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const pnm::GaussianParameters parameters{5U, 8U, 2U, precision};
    pnm::GaussianResampler1D resampler(
        parameters,
        pnm::ResidualGaussianInverseOptions{
            .band_width = 1U,
            .inverse_radius_budget_units = pnm::BigUInt(4096U),
            .maximum_neumann_terms = 16U,
        },
        backend);
    const auto input = deterministic_values(
        precision, parameters.source, 0x9b05688c2b3e6c1fULL);

    pnm::GaussianMapTrace trace;
    const auto output = resampler.apply_A(input, &trace);
    PNM_GAUSSIAN_CHECK(output.size() == parameters.target);
    PNM_GAUSSIAN_CHECK(trace.source_truncation_radius == 22U);
    // The open cutoff |8*j-r| < 176 retains 43 terms when r=0 and 44
    // terms on each of the other seven target rows.  These assertions catch
    // both replacing '<' by '<=' and dropping either endpoint.
    PNM_GAUSSIAN_CHECK(trace.maximum_source_retained_terms == 44U);
    PNM_GAUSSIAN_CHECK(trace.gaussian_weights == 351U);
    PNM_GAUSSIAN_CHECK(trace.source_term_count_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.source_exponential_certificates_hold);
    PNM_GAUSSIAN_CHECK(trace.source_tail_certificate_holds);
    PNM_GAUSSIAN_CHECK(
        trace.maximum_source_coefficient_error_units == pnm::BigUInt(66U));
    PNM_GAUSSIAN_CHECK(
        trace.maximum_source_product_rounding_error_units == pnm::BigUInt(88U));
    PNM_GAUSSIAN_CHECK(trace.source_tail_error_units == pnm::BigUInt(1U));
    PNM_GAUSSIAN_CHECK(trace.source_error_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.a_error.strict);
    PNM_GAUSSIAN_CHECK(trace.a_error.units == pnm::BigUInt(155U));
    PNM_GAUSSIAN_CHECK(trace.output_error.units == trace.a_error.units);

    pnm::BigUInt expected_norm = pnm::BigUInt::power_of_two(precision - 2U);
    expected_norm.multiply_small(3U);
    PNM_GAUSSIAN_CHECK(trace.source_map_norm_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.source_map_norm_upper_units == expected_norm);
    PNM_GAUSSIAN_CHECK(trace.source_error_implies_16p);
    PNM_GAUSSIAN_CHECK(trace.all_outputs_in_unit_disk);
}

void test_relaxed_inverse_reaches_coprime_dft_pipeline() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<std::size_t> source_shape{5U, 7U};
    const std::vector<std::size_t> target_shape{8U, 16U};
    std::vector<pnm::FixedComplex> values(
        35U,
        pnm::FixedComplex(
            precision, pnm::SignedBigInt{}, pnm::SignedBigInt{}));
    values[0] = small_value(precision, 4, 0);
    const pnm::ComplexTensor input(source_shape, std::move(values));
    const pnm::ResidualGaussianTensorOptions options{
        .band_widths = {2U, 3U},
        .inverse_radius_budget_units = pnm::BigUInt(8192U),
        .maximum_neumann_terms = 16U,
    };

    pnm::CoprimeDftTrace trace;
    const pnm::ComplexTensor output = pnm::coprime_dft_normalized(
        input,
        target_shape,
        2U,
        backend,
        false,
        nullptr,
        &trace,
        &options);
    PNM_GAUSSIAN_CHECK(output.shape() == source_shape);
    PNM_GAUSSIAN_CHECK(trace.residual_gaussian_inverse_used);
    PNM_GAUSSIAN_CHECK(trace.forward_resampling.composed_error_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.inverse_resampling.residual_inverse_used);
    PNM_GAUSSIAN_CHECK(trace.inverse_resampling.all_axis_certificates_hold);
    PNM_GAUSSIAN_CHECK(trace.inverse_resampling.composed_error_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.all_outputs_in_unit_disk);
    PNM_GAUSSIAN_CHECK(trace.recursive_budget_holds);
    PNM_GAUSSIAN_CHECK(trace.recursive_operand_bound_holds);
    PNM_GAUSSIAN_CHECK(
        trace.forward_resampling.output_error.units == pnm::BigUInt(272U));
    // The paper's dimension-absorption inequality is still false for this
    // deliberately tiny T.  It is only a coarse sufficient-condition
    // diagnostic: the exact finite operator/error ledger nevertheless fits
    // the actual Proposition-5.2 output envelope.
    PNM_GAUSSIAN_CHECK(!trace.dimension_term_absorbed);
    PNM_GAUSSIAN_CHECK(trace.proposition_error_bound_holds);
    PNM_GAUSSIAN_CHECK(
        trace.power_of_two_dft.output_error.units == pnm::BigUInt(201U));
    PNM_GAUSSIAN_CHECK(
        trace.inverse_resampling.output_error.units == pnm::BigUInt(7U));
    PNM_GAUSSIAN_CHECK(trace.unscaled_error.units == pnm::BigUInt(480U));
    PNM_GAUSSIAN_CHECK(trace.output_error.units == pnm::BigUInt(62'914'563U));
    PNM_GAUSSIAN_CHECK(
        trace.proposition_error_bound == pnm::BigUInt(1'879'048'192U));
    for (const pnm::GaussianMapTrace& axis :
         trace.inverse_resampling.axes) {
        PNM_GAUSSIAN_CHECK(axis.residual_inverse_used);
        PNM_GAUSSIAN_CHECK(axis.normalized_inverse.accepted);
        PNM_GAUSSIAN_CHECK(
            !axis.normalized_inverse.published_neumann_domain_holds);
    }
}

void test_complete_relaxed_proposition_5_4_multiplier() {
    pnm::SchoolbookBackend backend;
    const pnm::IntegerMultiplicationProfile profile =
        pnm::executable_section_5_residual_profile();
    const pnm::ResidualGaussianTensorOptions options =
        pnm::executable_section_5_residual_options();
    const pnm::BigUInt lhs = pnm::BigUInt::from_hex("d5b1a9c77f");
    const pnm::BigUInt rhs = pnm::BigUInt::from_hex("8c02e59b73");

    pnm::IntegerReductionTrace trace;
    const pnm::BigUInt actual = pnm::multiply_via_section_5(
        lhs, rhs, profile, backend, nullptr, &trace, &options);
    const pnm::BigUInt expected = pnm::BigUInt::multiply_schoolbook(lhs, rhs);
    PNM_GAUSSIAN_CHECK(actual == expected);
    PNM_GAUSSIAN_CHECK(trace.profile_hypotheses_hold);
    PNM_GAUSSIAN_CHECK(trace.no_cyclic_wrap);
    PNM_GAUSSIAN_CHECK(trace.quarter_error_certificate_holds);
    PNM_GAUSSIAN_CHECK(trace.reconstruction_certificate_holds);
    PNM_GAUSSIAN_CHECK(!trace.profile.theorem_profile);
    PNM_GAUSSIAN_CHECK(trace.convolution.proposition_error_bound_holds);
    PNM_GAUSSIAN_CHECK(
        trace.convolution.lhs_forward.forward_resampling.output_error.units ==
        pnm::BigUInt(394U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.rhs_forward.forward_resampling.output_error.units ==
        pnm::BigUInt(394U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.inverse.forward_resampling.output_error.units ==
        pnm::BigUInt(394U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.lhs_forward.output_error.units ==
        pnm::BigUInt(79'167'491U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.rhs_forward.output_error.units ==
        pnm::BigUInt(79'167'491U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.inverse.output_error.units ==
        pnm::BigUInt(79'036'419U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.inverse_input_error.units ==
        pnm::BigUInt(237'371'403U));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.output_error.units ==
        pnm::BigUInt(16'615'998'213ULL));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.proposition_error_bound ==
        pnm::BigUInt(1'924'145'348'608ULL));
    PNM_GAUSSIAN_CHECK(
        trace.convolution.residual_gaussian_inverse_used);
    PNM_GAUSSIAN_CHECK(
        trace.convolution.lhs_forward.residual_gaussian_inverse_used);
    PNM_GAUSSIAN_CHECK(
        trace.convolution.rhs_forward.residual_gaussian_inverse_used);
    PNM_GAUSSIAN_CHECK(
        trace.convolution.inverse.residual_gaussian_inverse_used);
    PNM_GAUSSIAN_CHECK(
        !trace.convolution.lhs_forward.inverse_resampling.axes[0]
             .normalized_inverse.published_neumann_domain_holds);
}

void test_theorem_profile_metadata_cannot_be_forged() {
    pnm::SchoolbookBackend backend;
    pnm::IntegerMultiplicationProfile forged =
        pnm::executable_section_5_residual_profile();
    forged.theorem_profile = true;
    const pnm::ResidualGaussianTensorOptions options =
        pnm::executable_section_5_residual_options();
    bool rejected = false;
    try {
        (void)pnm::multiply_via_section_5(
            pnm::BigUInt(3U),
            pnm::BigUInt(5U),
            forged,
            backend,
            nullptr,
            nullptr,
            &options);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    PNM_GAUSSIAN_CHECK(rejected);
}

void test_chunk_width_overflow_is_rejected() {
    pnm::SchoolbookBackend backend;
    const pnm::ResidualGaussianTensorOptions options =
        pnm::executable_section_5_residual_options();
    const std::vector<std::size_t> invalid_widths{
        std::numeric_limits<std::size_t>::max(),
        std::numeric_limits<std::size_t>::max() / 3U + 1U,
    };
    for (const std::size_t width : invalid_widths) {
        pnm::IntegerMultiplicationProfile invalid =
            pnm::executable_section_5_residual_profile();
        invalid.chunk_bits = width;
        invalid.precision = std::numeric_limits<std::size_t>::max();
        bool rejected = false;
        try {
            (void)pnm::multiply_via_section_5(
                pnm::BigUInt(3U),
                pnm::BigUInt(5U),
                invalid,
                backend,
                nullptr,
                nullptr,
                &options);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        PNM_GAUSSIAN_CHECK(rejected);
    }
}

}  // namespace

int main() {
    try {
        test_relaxed_one_dimensional_composition();
        test_published_and_residual_paths_enclose_the_same_map();
        test_relaxed_tensor_composition_and_setup_reuse();
        test_strict_inverse_budget_rejects_complete_map();
        test_forward_a_exact_ledger_and_open_boundary();
        test_relaxed_inverse_reaches_coprime_dft_pipeline();
        test_complete_relaxed_proposition_5_4_multiplier();
        test_theorem_profile_metadata_cannot_be_forged();
        test_chunk_width_overflow_is_rejected();
        std::cout << "residual Gaussian composition: 9/9 test groups passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "residual Gaussian composition test failed: "
                  << error.what() << '\n';
        return 1;
    }
}
