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
    pnm::GaussianParameters parameters;
    std::size_t band_width;
    std::uint64_t seed;
};

[[nodiscard]] std::size_t ceil_sqrt(std::size_t value) {
    std::size_t result = 0U;
    while (result == 0U || result < value / result || result * result < value) {
        ++result;
    }
    return result;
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

struct RowPlan {
    std::vector<std::size_t> floor_quotients;
    std::vector<std::size_t> remainders;
    std::vector<std::size_t> retained_counts;
};

[[nodiscard]] RowPlan exact_row_plan(const pnm::GaussianParameters& parameters) {
    const std::size_t radius =
        parameters.alpha * ceil_sqrt(parameters.precision);
    const std::int64_t signed_radius = static_cast<std::int64_t>(radius);
    const std::int64_t target = static_cast<std::int64_t>(parameters.target);
    const std::int64_t cutoff = signed_radius * target;

    RowPlan result;
    result.floor_quotients.reserve(parameters.target);
    result.remainders.reserve(parameters.target);
    result.retained_counts.reserve(parameters.target);
    for (std::size_t row = 0U; row < parameters.target; ++row) {
        const std::size_t product = parameters.source * row;
        const std::size_t quotient = product / parameters.target;
        const std::size_t remainder = product % parameters.target;
        std::size_t count = 0U;
        for (std::int64_t displacement = -signed_radius;
             displacement <= signed_radius;
             ++displacement) {
            const std::int64_t signed_distance =
                displacement * target - static_cast<std::int64_t>(remainder);
            const std::int64_t distance =
                signed_distance < 0 ? -signed_distance : signed_distance;
            if (distance < cutoff) {
                ++count;
            }
        }
        result.floor_quotients.push_back(quotient);
        result.remainders.push_back(remainder);
        result.retained_counts.push_back(count);
    }
    return result;
}

void emit_bool(bool value) {
    std::cout << (value ? "true" : "false");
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

void emit_case(const ReplayCase& replay_case,
               const pnm::MultiplicationBackend& backend) {
    const pnm::GaussianParameters& parameters = replay_case.parameters;
    const std::vector<pnm::FixedComplex> input = deterministic_input(
        parameters.precision, replay_case.seed, parameters.source);
    pnm::GaussianResampler1D resampler(
        parameters,
        pnm::ResidualGaussianInverseOptions{
            .band_width = replay_case.band_width,
            .inverse_radius_budget_units = pnm::BigUInt(16'384U),
            .maximum_neumann_terms = 32U,
        },
        backend);
    pnm::GaussianMapTrace trace;
    const std::vector<pnm::FixedComplex> output = resampler.apply_A(input, &trace);
    const RowPlan plan = exact_row_plan(parameters);
    const std::size_t maximum_q = *std::max_element(
        plan.retained_counts.begin(), plan.retained_counts.end());

    if (!trace.parameter_certificate_holds ||
        !trace.source_tail_certificate_holds ||
        !trace.source_term_count_certificate_holds ||
        !trace.source_exponential_certificates_hold ||
        !trace.source_error_certificate_holds ||
        !trace.source_map_norm_certificate_holds ||
        !trace.source_error_implies_16p ||
        !trace.complete_tape_cost_certificate_holds ||
        !trace.all_outputs_in_unit_disk ||
        !trace.a_error.strict || !trace.output_error.strict ||
        trace.a_error.units != trace.output_error.units ||
        trace.maximum_source_retained_terms != maximum_q) {
        throw std::logic_error(
            std::string("forward A replay case failed its C++ certificate: ") +
            replay_case.name);
    }

    std::cout << "{\"name\":\"" << replay_case.name << "\""
              << ",\"source\":" << parameters.source
              << ",\"target\":" << parameters.target
              << ",\"alpha\":" << parameters.alpha
              << ",\"precision\":" << parameters.precision
              << ",\"band_width\":" << replay_case.band_width
              << ",\"seed\":\"" << replay_case.seed << "\""
              << ",\"floor_quotients\":";
    emit_size_vector(plan.floor_quotients);
    std::cout << ",\"remainders\":";
    emit_size_vector(plan.remainders);
    std::cout << ",\"q_per_target\":";
    emit_size_vector(plan.retained_counts);
    std::cout << ",\"input\":";
    emit_fixed_vector(input);
    std::cout << ",\"output\":";
    emit_fixed_vector(output);
    std::cout << ",\"trace\":{"
              << "\"parameter_certificate_holds\":";
    emit_bool(trace.parameter_certificate_holds);
    std::cout << ",\"source_tail_certificate_holds\":";
    emit_bool(trace.source_tail_certificate_holds);
    std::cout << ",\"source_term_count_certificate_holds\":";
    emit_bool(trace.source_term_count_certificate_holds);
    std::cout << ",\"source_exponential_certificates_hold\":";
    emit_bool(trace.source_exponential_certificates_hold);
    std::cout << ",\"source_error_certificate_holds\":";
    emit_bool(trace.source_error_certificate_holds);
    std::cout << ",\"source_map_norm_certificate_holds\":";
    emit_bool(trace.source_map_norm_certificate_holds);
    std::cout << ",\"source_error_implies_16p\":";
    emit_bool(trace.source_error_implies_16p);
    std::cout << ",\"complete_tape_cost_certificate_holds\":";
    emit_bool(trace.complete_tape_cost_certificate_holds);
    std::cout << ",\"all_outputs_in_unit_disk\":";
    emit_bool(trace.all_outputs_in_unit_disk);
    std::cout << ",\"a_error_strict\":";
    emit_bool(trace.a_error.strict);
    std::cout << ",\"output_error_strict\":";
    emit_bool(trace.output_error.strict);
    std::cout << ",\"source_truncation_radius\":"
              << trace.source_truncation_radius
              << ",\"gaussian_weights\":" << trace.gaussian_weights
              << ",\"complex_products\":" << trace.complex_products
              << ",\"exact_coordinate_additions\":"
              << trace.exact_coordinate_additions
              << ",\"maximum_source_retained_terms\":"
              << trace.maximum_source_retained_terms
              << ",\"maximum_source_coefficient_error_units\":\""
              << trace.maximum_source_coefficient_error_units.to_decimal()
              << "\",\"maximum_source_product_rounding_error_units\":\""
              << trace.maximum_source_product_rounding_error_units.to_decimal()
              << "\",\"source_tail_error_units\":\""
              << trace.source_tail_error_units.to_decimal()
              << "\",\"source_map_norm_upper_units\":\""
              << trace.source_map_norm_upper_units.to_decimal()
              << "\",\"a_error_units\":\""
              << trace.a_error.units.to_decimal()
              << "\",\"output_error_units\":\""
              << trace.output_error.units.to_decimal() << "\"}}";
}

}  // namespace

int main() {
    try {
        pnm::SchoolbookBackend backend;
        const std::vector<ReplayCase> cases{
            {"p104_s5_t8",
             {5U, 8U, 2U, 104U},
             2U,
             0x243f6a8885a308d3ULL},
            {"p104_s7_t16",
             {7U, 16U, 2U, 104U},
             3U,
             0x13198a2e03707344ULL},
            {"p256_s5_t8",
             {5U, 8U, 2U, 256U},
             2U,
             0xa4093822299f31d0ULL},
            {"p256_s7_t16",
             {7U, 16U, 2U, 256U},
             3U,
             0x082efa98ec4e6c89ULL},
        };

        std::cout << "{\"schema\":\"pnm.forward-a-replay\""
                  << ",\"schema_version\":1"
                  << ",\"norm\":\"complex-coordinate-l1\""
                  << ",\"fixed_point_encoding\":"
                     "\"signed-decimal-integer-times-2^-precision\""
                  << ",\"ideal_operator\":\"full-periodic-S-over-2\""
                  << ",\"cutoff\":\"abs(target*j-remainder)<m*target\""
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
        std::cerr << "Forward Gaussian A replay generation failed: "
                  << error.what() << '\n';
        return 1;
    }
}
