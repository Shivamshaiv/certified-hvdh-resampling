#include "pnm/gaussian_resampling.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

struct ReplayCase {
    const char* name;
    const char* profile;
    pnm::GaussianParameters parameters;
    std::size_t band_width;
    std::uint64_t seed;
    pnm::BigUInt radius_budget_units;
    bool published_neumann_domain;
};

struct CoefficientRecord {
    std::size_t row = 0U;
    std::ptrdiff_t displacement = 0;
    std::size_t column = 0U;
    pnm::SignedBigInt scaled;
};

[[nodiscard]] pnm::BigUInt size_as_big(std::size_t value) {
    return pnm::BigUInt(static_cast<std::uint64_t>(value));
}

[[nodiscard]] std::size_t modular_add(std::size_t lhs,
                                      std::size_t rhs,
                                      std::size_t modulus) {
    return lhs >= modulus - rhs ? lhs - (modulus - rhs) : lhs + rhs;
}

[[nodiscard]] std::size_t modular_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           std::size_t modulus) {
    lhs %= modulus;
    std::size_t result = 0U;
    while (rhs != 0U) {
        if ((rhs & 1U) != 0U) {
            result = modular_add(result, lhs, modulus);
        }
        rhs >>= 1U;
        if (rhs != 0U) {
            lhs = modular_add(lhs, lhs, modulus);
        }
    }
    return result;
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

[[nodiscard]] pnm::SignedBigInt centered_remainder_ties_up(
    std::size_t index,
    std::size_t source,
    std::size_t target) {
    const pnm::BigUInt product = pnm::BigUInt::multiply_schoolbook(
        size_as_big(target), size_as_big(index));
    auto [quotient, remainder] = pnm::BigUInt::div_mod(
        product, size_as_big(source));
    (void)quotient;
    const pnm::BigUInt complement = size_as_big(source) - remainder;
    return remainder >= complement
               ? pnm::SignedBigInt(-1, complement)
               : pnm::SignedBigInt(1, remainder);
}

[[nodiscard]] pnm::BigUInt square(const pnm::SignedBigInt& value) {
    return pnm::BigUInt::multiply_schoolbook(
        value.magnitude(), value.magnitude());
}

[[nodiscard]] pnm::FixedComplex small_value(std::size_t precision,
                                            int real_numerator,
                                            int imaginary_numerator) {
    constexpr std::size_t denominator_bits = 9U;
    const auto coordinate = [precision](int numerator) {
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
        precision, coordinate(real_numerator), coordinate(imaginary_numerator));
}

[[nodiscard]] std::vector<pnm::FixedComplex> deterministic_input(
    std::size_t precision,
    std::uint64_t seed,
    std::size_t length) {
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

[[nodiscard]] std::vector<pnm::FixedComplex> normalized_right_hand_side(
    const std::vector<pnm::FixedComplex>& input,
    const pnm::GaussianParameters& parameters,
    const std::vector<std::size_t>& nearest_quotients) {
    // P_t sends output label k to input label -s*k (mod t).  C then keeps
    // k=[t*ell/s].  This direct formula is also checked against the residual
    // integers produced by the private apply_B composition.
    const std::size_t negative_source =
        parameters.target - parameters.source % parameters.target;
    std::vector<pnm::FixedComplex> result;
    result.reserve(parameters.source);
    for (const std::size_t quotient : nearest_quotients) {
        result.push_back(input[modular_multiply(
            negative_source, quotient, parameters.target)]);
    }
    return result;
}

[[nodiscard]] std::vector<CoefficientRecord> reconstruct_coefficients(
    const pnm::NormalizedInverseParameters& parameters,
    const pnm::MultiplicationBackend& backend,
    pnm::BigUInt& maximum_row_sum) {
    const std::size_t source = parameters.source;
    const std::size_t target = parameters.target;
    const std::size_t alpha = parameters.alpha;
    const std::size_t precision = parameters.precision;
    const std::size_t width = parameters.band_width;
    const pnm::BigUInt denominator = pnm::BigUInt::multiply_schoolbook(
        size_as_big(source), size_as_big(source));
    const pnm::BigUInt alpha_square = pnm::BigUInt::multiply_schoolbook(
        size_as_big(alpha), size_as_big(alpha));

    std::vector<pnm::SignedBigInt> centered;
    centered.reserve(source);
    for (std::size_t index = 0U; index < source; ++index) {
        centered.push_back(centered_remainder_ties_up(index, source, target));
    }

    pnm::CertifiedRealExponential exponentials(backend);
    std::vector<CoefficientRecord> records;
    records.reserve(source * 2U * width);
    for (std::size_t row = 0U; row < source; ++row) {
        pnm::BigUInt row_sum;
        for (std::ptrdiff_t displacement =
                 -static_cast<std::ptrdiff_t>(width);
             displacement <= static_cast<std::ptrdiff_t>(width);
             ++displacement) {
            if (displacement == 0) {
                continue;
            }
            const std::size_t column = modular_offset(
                row, displacement, source);
            const std::size_t magnitude = displacement < 0
                                              ? static_cast<std::size_t>(
                                                    -(displacement + 1)) +
                                                    1U
                                              : static_cast<std::size_t>(
                                                    displacement);
            pnm::SignedBigInt th(
                displacement < 0 ? -1 : 1,
                pnm::BigUInt::multiply_schoolbook(
                    size_as_big(target), size_as_big(magnitude)));
            const pnm::SignedBigInt first = th + centered[row];
            const pnm::BigUInt first_square = square(first);
            const pnm::BigUInt second_square = square(centered[column]);
            if (first_square <= second_square) {
                throw std::logic_error(
                    "composition replay coefficient is not decaying");
            }
            const pnm::BigUInt numerator = pnm::BigUInt::multiply_schoolbook(
                alpha_square, first_square - second_square);
            pnm::RealExpTrace exp_trace;
            const pnm::FixedComplex coefficient =
                exponentials.negative_pi_ratio(
                    numerator, denominator, precision, &exp_trace);
            if (!exp_trace.interval_certificate_holds ||
                !exp_trace.output_error.strict ||
                exp_trace.output_error.units > pnm::BigUInt(2U) ||
                coefficient.real_scaled().sign() < 0 ||
                !coefficient.imag_scaled().is_zero()) {
                throw std::logic_error(
                    "composition replay coefficient lacks a certificate");
            }
            row_sum += coefficient.real_scaled().magnitude();
            records.push_back(CoefficientRecord{
                row, displacement, column, coefficient.real_scaled()});
        }
        maximum_row_sum = std::max(maximum_row_sum, std::move(row_sum));
    }
    return records;
}

[[nodiscard]] std::vector<pnm::FixedComplex> reconstruct_diagonal_weights(
    const pnm::GaussianParameters& parameters,
    const std::vector<pnm::SignedBigInt>& centered_remainders,
    const pnm::MultiplicationBackend& backend) {
    const pnm::BigUInt denominator = pnm::BigUInt::multiply_schoolbook(
        size_as_big(parameters.source), size_as_big(parameters.source));
    const pnm::BigUInt alpha_square = pnm::BigUInt::multiply_schoolbook(
        size_as_big(parameters.alpha), size_as_big(parameters.alpha));
    const std::size_t sigma = parameters.gamma() - 2U;
    pnm::CertifiedRealExponential exponentials(backend);
    std::vector<pnm::FixedComplex> weights;
    weights.reserve(parameters.source);
    for (const auto& remainder : centered_remainders) {
        const pnm::BigUInt numerator = pnm::BigUInt::multiply_schoolbook(
            alpha_square, square(remainder));
        pnm::RealExpTrace exp_trace;
        pnm::FixedComplex weight = exponentials.positive_pi_ratio_scaled(
            numerator,
            denominator,
            sigma,
            parameters.precision,
            &exp_trace);
        if (!exp_trace.interval_certificate_holds ||
            !exp_trace.output_error.strict ||
            exp_trace.output_error.units > pnm::BigUInt(2U) ||
            !exp_trace.unit_disk_holds ||
            weight.real_scaled().sign() < 0 ||
            !weight.imag_scaled().is_zero()) {
            throw std::logic_error(
                "composition replay D0 weight lacks a certificate");
        }
        weights.push_back(std::move(weight));
    }
    return weights;
}

void require_same_certificate_core(
    const pnm::NormalizedInverseCertificate& emitted,
    const pnm::NormalizedInverseCertificate& replayed) {
    if (emitted.retained_row_sum_units != replayed.retained_row_sum_units ||
        emitted.retained_coefficient_error_units !=
            replayed.retained_coefficient_error_units ||
        emitted.omitted_tail_units != replayed.omitted_tail_units ||
        emitted.matrix_error_units != replayed.matrix_error_units ||
        emitted.q_upper_units != replayed.q_upper_units ||
        emitted.residual_units != replayed.residual_units ||
        emitted.candidate_norm_units != replayed.candidate_norm_units ||
        emitted.full_residual_units != replayed.full_residual_units ||
        emitted.solution_error_units != replayed.solution_error_units ||
        emitted.radius_budget_units != replayed.radius_budget_units ||
        emitted.accepted != replayed.accepted) {
        throw std::logic_error(
            "public C/Pt replay disagrees with apply_B's residual certificate");
    }
}

[[nodiscard]] const char* method_name(pnm::NormalizedCandidateMethod method) {
    switch (method) {
        case pnm::NormalizedCandidateMethod::banded_woodbury_lu:
            return "banded_woodbury_lu";
        case pnm::NormalizedCandidateMethod::neumann_fallback:
            return "neumann_fallback";
        case pnm::NormalizedCandidateMethod::externally_supplied:
            return "externally_supplied";
    }
    throw std::logic_error("unknown normalized candidate method");
}

void emit_bool(bool value) {
    std::cout << (value ? "true" : "false");
}

void emit_fixed_vector(const std::vector<pnm::FixedComplex>& values) {
    std::cout << '[';
    for (std::size_t index = 0U; index < values.size(); ++index) {
        if (index != 0U) {
            std::cout << ',';
        }
        std::cout << "{\"real_scaled\":\""
                  << values[index].real_scaled().to_decimal()
                  << "\",\"imag_scaled\":\""
                  << values[index].imag_scaled().to_decimal() << "\"}";
    }
    std::cout << ']';
}

void emit_size_vector(const std::vector<std::size_t>& values) {
    std::cout << '[';
    for (std::size_t index = 0U; index < values.size(); ++index) {
        if (index != 0U) {
            std::cout << ',';
        }
        std::cout << values[index];
    }
    std::cout << ']';
}

void emit_signed_vector(const std::vector<pnm::SignedBigInt>& values) {
    std::cout << '[';
    for (std::size_t index = 0U; index < values.size(); ++index) {
        if (index != 0U) {
            std::cout << ',';
        }
        std::cout << '\"' << values[index].to_decimal() << '\"';
    }
    std::cout << ']';
}

void emit_case(const ReplayCase& replay_case,
               const pnm::MultiplicationBackend& backend) {
    const auto& parameters = replay_case.parameters;
    const std::vector<pnm::FixedComplex> input = deterministic_input(
        parameters.precision, replay_case.seed, parameters.target);
    pnm::GaussianResampler1D resampler(
        parameters,
        pnm::ResidualGaussianInverseOptions{
            .band_width = replay_case.band_width,
            .inverse_radius_budget_units = replay_case.radius_budget_units,
            .maximum_neumann_terms = 32U,
        },
        backend);
    pnm::GaussianMapTrace trace;
    const std::vector<pnm::FixedComplex> output = resampler.apply_B(
        input, &trace);

    if (!trace.residual_inverse_used ||
        !trace.inverse_solution_certificate_holds ||
        !trace.inverse_tail_certificate_holds ||
        !trace.half_candidate_in_unit_disk ||
        !trace.diagonal_weight_certificate_holds ||
        !trace.map_norm_certificate_holds ||
        !trace.all_outputs_in_unit_disk ||
        !trace.output_error.strict ||
        !trace.normalized_inverse.accepted ||
        trace.normalized_inverse.candidate_method !=
            pnm::NormalizedCandidateMethod::banded_woodbury_lu ||
        trace.normalized_inverse.published_neumann_domain_holds !=
            replay_case.published_neumann_domain) {
        throw std::logic_error(
            std::string("composition replay case failed its built-in checks: ") +
            replay_case.name);
    }

    const pnm::NormalizedInverseParameters inverse_parameters{
        parameters.source,
        parameters.target,
        parameters.alpha,
        parameters.precision,
        replay_case.band_width};
    const std::vector<pnm::FixedComplex> normalized_rhs =
        normalized_right_hand_side(
            input, parameters, resampler.nearest_quotients());
    pnm::ResidualCertifiedNormalizedInverse inverse(
        inverse_parameters, backend);
    const auto replayed = inverse.verify_candidate(
        normalized_rhs,
        trace.normalized_inverse.candidate,
        replay_case.radius_budget_units,
        pnm::NormalizedCandidateMethod::banded_woodbury_lu);
    require_same_certificate_core(trace.normalized_inverse, replayed);

    pnm::BigUInt reconstructed_row_sum;
    const std::vector<CoefficientRecord> coefficients =
        reconstruct_coefficients(
            inverse_parameters, backend, reconstructed_row_sum);
    if (reconstructed_row_sum !=
        trace.normalized_inverse.retained_row_sum_units) {
        throw std::logic_error(
            "composition replay coefficient table row sum disagrees");
    }

    const std::vector<pnm::FixedComplex> diagonal_weights =
        reconstruct_diagonal_weights(
            parameters, resampler.centered_remainders(), backend);
    pnm::BigUInt maximum_diagonal_weight;
    for (const auto& weight : diagonal_weights) {
        maximum_diagonal_weight = std::max(
            maximum_diagonal_weight,
            weight.real_scaled().magnitude());
    }
    if (maximum_diagonal_weight != trace.maximum_diagonal_weight_units) {
        throw std::logic_error(
            "composition replay D0 table disagrees with apply_B trace");
    }

    const auto& certificate = trace.normalized_inverse;
    std::cout << "{\"name\":\"" << replay_case.name << "\""
              << ",\"profile\":\"" << replay_case.profile << "\""
              << ",\"source\":" << parameters.source
              << ",\"target\":" << parameters.target
              << ",\"alpha\":" << parameters.alpha
              << ",\"precision\":" << parameters.precision
              << ",\"band_width\":" << replay_case.band_width
              << ",\"d0_scale_exponent\":" << parameters.gamma() - 2U
              << ",\"seed\":\"" << replay_case.seed << "\""
              << ",\"radius_budget_units\":\""
              << replay_case.radius_budget_units.to_decimal() << "\""
              << ",\"nearest_quotients\":";
    emit_size_vector(resampler.nearest_quotients());
    std::cout << ",\"centered_remainders\":";
    emit_signed_vector(resampler.centered_remainders());
    std::cout << ",\"input\":";
    emit_fixed_vector(input);
    std::cout << ",\"normalized_rhs\":";
    emit_fixed_vector(normalized_rhs);
    std::cout << ",\"normalized_candidate\":";
    emit_fixed_vector(certificate.candidate);
    std::cout << ",\"retained_coefficients\":[";
    for (std::size_t index = 0U; index < coefficients.size(); ++index) {
        if (index != 0U) {
            std::cout << ',';
        }
        const auto& coefficient = coefficients[index];
        std::cout << "{\"row\":" << coefficient.row
                  << ",\"displacement\":" << coefficient.displacement
                  << ",\"column\":" << coefficient.column
                  << ",\"scaled\":\""
                  << coefficient.scaled.to_decimal() << "\"}";
    }
    std::cout << "]"
              << ",\"diagonal_weights\":";
    emit_fixed_vector(diagonal_weights);
    std::cout << ",\"output\":";
    emit_fixed_vector(output);
    std::cout << ",\"certificate\":{"
              << "\"parameter_certificate_holds\":";
    emit_bool(trace.parameter_certificate_holds);
    std::cout << ",\"residual_inverse_used\":";
    emit_bool(trace.residual_inverse_used);
    std::cout << ",\"inverse_solution_certificate_holds\":";
    emit_bool(trace.inverse_solution_certificate_holds);
    std::cout << ",\"inverse_tail_certificate_holds\":";
    emit_bool(trace.inverse_tail_certificate_holds);
    std::cout << ",\"half_candidate_in_unit_disk\":";
    emit_bool(trace.half_candidate_in_unit_disk);
    std::cout << ",\"diagonal_weight_certificate_holds\":";
    emit_bool(trace.diagonal_weight_certificate_holds);
    std::cout << ",\"map_norm_certificate_holds\":";
    emit_bool(trace.map_norm_certificate_holds);
    std::cout << ",\"all_outputs_in_unit_disk\":";
    emit_bool(trace.all_outputs_in_unit_disk);
    std::cout << ",\"output_error_strict\":";
    emit_bool(trace.output_error.strict);
    std::cout << ",\"inverse_solution_error_units\":\""
              << trace.inverse_solution_error_units.to_decimal()
              << "\",\"half_inverse_error_units\":\""
              << trace.half_inverse_error_units.to_decimal()
              << "\",\"half_candidate_norm_units\":\""
              << trace.half_candidate_norm_units.to_decimal()
              << "\",\"maximum_diagonal_weight_units\":\""
              << trace.maximum_diagonal_weight_units.to_decimal()
              << "\",\"maximum_diagonal_weight_error_units\":\""
              << trace.maximum_diagonal_weight_error_units.to_decimal()
              << "\",\"map_norm_upper_units\":\""
              << trace.map_norm_upper_units.to_decimal()
              << "\",\"e_error_units\":\""
              << trace.e_error.units.to_decimal()
              << "\",\"j_error_units\":\""
              << trace.j_error.units.to_decimal()
              << "\",\"d_error_units\":\""
              << trace.d_error.units.to_decimal()
              << "\",\"output_error_units\":\""
              << trace.output_error.units.to_decimal()
              << "\",\"normalized\":{"
              << "\"method\":\"" << method_name(certificate.candidate_method)
              << "\",\"accepted\":";
    emit_bool(certificate.accepted);
    std::cout << ",\"relaxed_domain_holds\":";
    emit_bool(certificate.relaxed_certificate_domain_holds);
    std::cout << ",\"published_neumann_domain_holds\":";
    emit_bool(certificate.published_neumann_domain_holds);
    std::cout << ",\"q_below_one\":";
    emit_bool(certificate.q_is_strictly_below_one);
    std::cout << ",\"q_below_half\":";
    emit_bool(certificate.q_is_strictly_below_half);
    std::cout << ",\"residual_postcondition_holds\":";
    emit_bool(certificate.residual_postcondition_holds);
    std::cout << ",\"radius_budget_holds\":";
    emit_bool(certificate.radius_budget_holds);
    std::cout << ",\"retained_row_sum_units\":\""
              << certificate.retained_row_sum_units.to_decimal()
              << "\",\"retained_coefficient_error_units\":\""
              << certificate.retained_coefficient_error_units.to_decimal()
              << "\",\"omitted_tail_units\":\""
              << certificate.omitted_tail_units.to_decimal()
              << "\",\"matrix_error_units\":\""
              << certificate.matrix_error_units.to_decimal()
              << "\",\"q_upper_units\":\""
              << certificate.q_upper_units.to_decimal()
              << "\",\"residual_units\":\""
              << certificate.residual_units.to_decimal()
              << "\",\"candidate_norm_units\":\""
              << certificate.candidate_norm_units.to_decimal()
              << "\",\"full_residual_units\":\""
              << certificate.full_residual_units.to_decimal()
              << "\",\"solution_error_units\":\""
              << certificate.solution_error_units.to_decimal()
              << "\",\"radius_budget_units\":\""
              << certificate.radius_budget_units.to_decimal()
              << "\",\"candidate_setup_operations\":"
              << certificate.candidate_setup_operations
              << ",\"candidate_setup_count\":"
              << certificate.candidate_setup_count
              << ",\"candidate_setup_succeeded\":";
    emit_bool(certificate.candidate_setup_succeeded);
    std::cout << ",\"candidate_setup_reused\":";
    emit_bool(certificate.candidate_setup_reused);
    std::cout << ",\"candidate_rhs_operations\":"
              << certificate.candidate_rhs_operations
              << ",\"candidate_rhs_solve_count\":"
              << certificate.candidate_rhs_solve_count
              << ",\"cumulative_candidate_rhs_operations\":"
              << certificate.cumulative_candidate_rhs_operations
              << "}}}";
}

}  // namespace

int main() {
    try {
        pnm::SchoolbookBackend backend;
        constexpr std::size_t precision = 104U;
        const std::vector<ReplayCase> cases{
            {"w0_strong",
             "strong_domain",
             {5U, 8U, 7U, precision},
             0U,
             0x510e527fade682d1ULL,
             pnm::BigUInt(10'000U),
             true},
            {"relaxed_only",
             "relaxed_only",
             {5U, 8U, 2U, precision},
             1U,
             0x6a09e667f3bcc909ULL,
             pnm::BigUInt(4096U),
             false},
            {"strong_domain",
             "strong_domain",
             {5U, 8U, 7U, precision},
             1U,
             0xbb67ae8584caa73bULL,
             pnm::BigUInt(4096U),
             true},
            {"w2_relaxed",
             "relaxed_only",
             {7U, 9U, 2U, precision},
             2U,
             0xa54ff53a5f1d36f1ULL,
             pnm::BigUInt(8192U),
             false},
            {"even_s_ties_up",
             "even_s",
             {8U, 9U, 3U, precision},
             3U,
             0x3c6ef372fe94f82bULL,
             pnm::BigUInt(4096U),
             false},
        };

        std::cout << "{\"schema\":\"pnm.gaussian-composition-replay\""
                  << ",\"schema_version\":1"
                  << ",\"norm\":\"complex-coordinate-l1\""
                  << ",\"fixed_point_encoding\":"
                     "\"signed-decimal-integer-times-2^-precision\""
                  << ",\"operator_order\":[\"Pt\",\"C\",\"N_inverse_half\","
                     "\"D0\",\"Ps_inverse\"]"
                  << ",\"cases\":[";
        for (std::size_t index = 0U; index < cases.size(); ++index) {
            if (index != 0U) {
                std::cout << ',';
            }
            emit_case(cases[index], backend);
        }
        std::cout << "]}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Gaussian composition replay generation failed: "
                  << error.what() << '\n';
        return 1;
    }
}
