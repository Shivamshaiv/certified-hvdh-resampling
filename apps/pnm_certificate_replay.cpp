#include "pnm/normalized_inverse.hpp"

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
    pnm::NormalizedInverseParameters parameters;
    std::uint64_t seed;
    pnm::BigUInt radius_budget_units;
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
    std::size_t length) {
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

[[nodiscard]] std::vector<CoefficientRecord> reconstruct_coefficients(
    const pnm::NormalizedInverseParameters& parameters,
    const pnm::MultiplicationBackend& backend,
    pnm::BigUInt& maximum_row_sum) {
    const std::size_t s = parameters.source;
    const std::size_t t = parameters.target;
    const std::size_t alpha = parameters.alpha;
    const std::size_t precision = parameters.precision;
    const std::size_t width = parameters.band_width;
    const pnm::BigUInt denominator = pnm::BigUInt::multiply_schoolbook(
        size_as_big(s), size_as_big(s));
    const pnm::BigUInt alpha_square = pnm::BigUInt::multiply_schoolbook(
        size_as_big(alpha), size_as_big(alpha));

    std::vector<pnm::SignedBigInt> centered;
    centered.reserve(s);
    for (std::size_t index = 0U; index < s; ++index) {
        centered.push_back(centered_remainder_ties_up(index, s, t));
    }

    pnm::CertifiedRealExponential exponentials(backend);
    std::vector<CoefficientRecord> records;
    records.reserve(s * 2U * width);
    for (std::size_t row = 0U; row < s; ++row) {
        pnm::BigUInt row_sum;
        for (std::ptrdiff_t displacement =
                 -static_cast<std::ptrdiff_t>(width);
             displacement <= static_cast<std::ptrdiff_t>(width);
             ++displacement) {
            if (displacement == 0) {
                continue;
            }
            const std::size_t column = modular_offset(row, displacement, s);
            const std::size_t magnitude =
                displacement < 0
                    ? static_cast<std::size_t>(-(displacement + 1)) + 1U
                    : static_cast<std::size_t>(displacement);
            pnm::SignedBigInt th(
                displacement < 0 ? -1 : 1,
                pnm::BigUInt::multiply_schoolbook(
                    size_as_big(t), size_as_big(magnitude)));
            const pnm::SignedBigInt first = th + centered[row];
            const pnm::BigUInt first_square = square(first);
            const pnm::BigUInt second_square = square(centered[column]);
            if (first_square <= second_square) {
                throw std::logic_error("replay coefficient is not decaying");
            }
            const pnm::BigUInt numerator = pnm::BigUInt::multiply_schoolbook(
                alpha_square, first_square - second_square);
            pnm::RealExpTrace trace;
            const pnm::FixedComplex coefficient = exponentials.negative_pi_ratio(
                numerator, denominator, precision, &trace);
            if (!trace.interval_certificate_holds ||
                !trace.output_error.strict ||
                trace.output_error.units > pnm::BigUInt(2U) ||
                coefficient.real_scaled().sign() < 0 ||
                !coefficient.imag_scaled().is_zero()) {
                throw std::logic_error(
                    "replay coefficient lacks the expected exponential certificate");
            }
            row_sum += coefficient.real_scaled().magnitude();
            records.push_back(CoefficientRecord{
                row, displacement, column, coefficient.real_scaled()});
        }
        maximum_row_sum = std::max(maximum_row_sum, std::move(row_sum));
    }
    return records;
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

void require_coefficient_table_basis_replay(
    const pnm::ResidualCertifiedNormalizedInverse& inverse,
    const pnm::NormalizedInverseParameters& parameters,
    const std::vector<CoefficientRecord>& coefficients) {
    const pnm::SignedBigInt one(
        1, pnm::BigUInt::power_of_two(parameters.precision));
    for (std::size_t basis_column = 0U;
         basis_column < parameters.source;
         ++basis_column) {
        std::vector<pnm::SignedBigInt> rhs_real(parameters.source);
        std::vector<pnm::SignedBigInt> candidate_real(parameters.source);
        rhs_real[basis_column] = one;
        candidate_real[basis_column] = one;
        for (const auto& coefficient : coefficients) {
            if (coefficient.column == basis_column) {
                if (coefficient.row == basis_column) {
                    throw std::logic_error(
                        "retained off-diagonal coefficient became diagonal");
                }
                rhs_real[coefficient.row] += coefficient.scaled;
            }
        }

        std::vector<pnm::FixedComplex> rhs;
        std::vector<pnm::FixedComplex> candidate;
        rhs.reserve(parameters.source);
        candidate.reserve(parameters.source);
        for (std::size_t row = 0U; row < parameters.source; ++row) {
            rhs.emplace_back(
                parameters.precision, rhs_real[row], pnm::SignedBigInt{});
            candidate.emplace_back(
                parameters.precision,
                candidate_real[row],
                pnm::SignedBigInt{});
        }
        const auto probe = inverse.verify_candidate(
            rhs, candidate, pnm::BigUInt{});
        if (!probe.residual_units.is_zero()) {
            throw std::logic_error(
                "emitted coefficient table differs from the private solver table");
        }
    }
}

void emit_bool(bool value) {
    std::cout << (value ? "true" : "false");
}

void emit_vector(const std::vector<pnm::FixedComplex>& values) {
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
    const auto rhs = deterministic_rhs(
        replay_case.parameters.precision,
        replay_case.seed,
        replay_case.parameters.source);
    pnm::ResidualCertifiedNormalizedInverse inverse(
        replay_case.parameters, backend);
    const pnm::NormalizedInverseCertificate certificate = inverse.solve(
        rhs, replay_case.radius_budget_units);
    if (!certificate.accepted ||
        certificate.candidate_method !=
            pnm::NormalizedCandidateMethod::banded_woodbury_lu) {
        throw std::runtime_error(
            std::string("built-in replay case was not accepted by Woodbury: ") +
            replay_case.name);
    }

    pnm::BigUInt reconstructed_row_sum;
    const auto coefficients = reconstruct_coefficients(
        replay_case.parameters, backend, reconstructed_row_sum);
    if (reconstructed_row_sum != certificate.retained_row_sum_units) {
        throw std::logic_error(
            "public exponential replay disagrees with the solver coefficient table");
    }
    require_coefficient_table_basis_replay(
        inverse, replay_case.parameters, coefficients);

    const auto& p = replay_case.parameters;
    std::cout << "{\"name\":\"" << replay_case.name << "\""
              << ",\"source\":" << p.source
              << ",\"target\":" << p.target
              << ",\"alpha\":" << p.alpha
              << ",\"precision\":" << p.precision
              << ",\"band_width\":" << p.band_width
              << ",\"seed\":\"" << replay_case.seed << "\""
              << ",\"rhs\":";
    emit_vector(rhs);
    std::cout << ",\"retained_coefficients\":[";
    for (std::size_t index = 0U; index < coefficients.size(); ++index) {
        if (index != 0U) {
            std::cout << ',';
        }
        const auto& coefficient = coefficients[index];
        std::cout << "{\"row\":" << coefficient.row
                  << ",\"displacement\":" << coefficient.displacement
                  << ",\"column\":" << coefficient.column
                  << ",\"scaled\":\"" << coefficient.scaled.to_decimal()
                  << "\"}";
    }
    std::cout << "]"
              << ",\"candidate\":";
    emit_vector(certificate.candidate);
    std::cout << ",\"certificate\":{"
              << "\"method\":\"" << method_name(certificate.candidate_method)
              << "\",\"coefficient_table_basis_replay\":true"
              << ",\"accepted\":";
    emit_bool(certificate.accepted);
    std::cout << ",\"q_below_one\":";
    emit_bool(certificate.q_is_strictly_below_one);
    std::cout << ",\"q_below_half\":";
    emit_bool(certificate.q_is_strictly_below_half);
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
              << "\",\"candidate_precompute_operations\":"
              << certificate.candidate_precompute_operations
              << ",\"candidate_rhs_operations\":"
              << certificate.candidate_rhs_operations
              << "}}";
}

}  // namespace

int main() {
    try {
        pnm::SchoolbookBackend backend;
        constexpr std::size_t precision = 104U;
        const std::vector<ReplayCase> cases{
            {"s5_w1",
             {5U, 8U, 7U, precision, 1U},
             0x123456789abcdef0ULL,
             pnm::BigUInt(128U)},
            {"s7_w2",
             {7U, 9U, 2U, precision, 2U},
             0x9e3779b97f4a7c15ULL,
             pnm::BigUInt(4096U)},
            {"s8_w3_ties_up",
             {8U, 9U, 3U, precision, 3U},
             0x4f1bbcdc676d384fULL,
             pnm::BigUInt(4096U)},
            {"s5_w0",
             {5U, 8U, 7U, precision, 0U},
             0x1020304050607080ULL,
             pnm::BigUInt::power_of_two(precision)},
        };

        std::cout << "{\"schema\":\"pnm.normalized-inverse-replay\""
                  << ",\"schema_version\":1"
                  << ",\"norm\":\"complex-coordinate-l1\""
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
        std::cerr << "certificate replay generation failed: "
                  << error.what() << '\n';
        return 1;
    }
}
