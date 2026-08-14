#include "pnm/big_uint.hpp"
#include "pnm/complex_convolution.hpp"
#include "pnm/complex_dft.hpp"
#include "pnm/coprime_transform.hpp"
#include "pnm/fixed_complex.hpp"
#include "pnm/fast_arithmetic.hpp"
#include "pnm/gaussian_resampling.hpp"
#include "pnm/integer_reduction.hpp"
#include "pnm/multiplier.hpp"
#include "pnm/paper_constants.hpp"
#include "pnm/roots_of_unity.hpp"
#include "pnm/section5_parameters.hpp"
#include "pnm/real_exp.hpp"
#include "pnm/signed_bigint.hpp"
#include "pnm/synthetic_convolution.hpp"
#include "pnm/synthetic_fft.hpp"
#include "pnm/synthetic_ring.hpp"
#include "pnm/synthetic_tensor.hpp"

#include <cmath>
#include <complex>
#include <cstdint>
#include <exception>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

class TestFailure final : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

#define PNM_CHECK(condition)                                                                   \
    do {                                                                                       \
        if (!(condition)) {                                                                    \
            throw TestFailure(std::string("check failed: ") + #condition + " at " + __FILE__ + \
                              ":" + std::to_string(__LINE__));                                \
        }                                                                                      \
    } while (false)

#define PNM_CHECK_EQ(lhs, rhs) PNM_CHECK((lhs) == (rhs))

#if defined(__SIZEOF_INT128__)
__extension__ using UInt128 = unsigned __int128;

pnm::BigUInt from_u128(UInt128 value) {
    const auto low = static_cast<std::uint64_t>(value);
    const auto high = static_cast<std::uint64_t>(value >> 64U);
    pnm::BigUInt result(low);
    if (high != 0U) {
        pnm::BigUInt upper(high);
        upper <<= 64U;
        result += upper;
    }
    return result;
}
#endif

std::uint64_t floor_sqrt_u64(std::uint64_t value) {
    auto root = static_cast<std::uint64_t>(std::sqrt(static_cast<long double>(value)));
    while (root != 0U && root > value / root) {
        --root;
    }
    while (root < std::numeric_limits<std::uint32_t>::max()) {
        const std::uint64_t next = root + 1U;
        if (next > value / next) {
            break;
        }
        root = next;
    }
    return root;
}

void test_big_uint_parsing_and_formatting() {
    const std::vector<std::string> hex_values = {
        "0",
        "1",
        "ffffffff",
        "100000000",
        "0123456789abcdef0123456789abcdef",
        "ffffffffffffffffffffffffffffffffffffffffffffffff",
    };
    for (const auto& text : hex_values) {
        const auto value = pnm::BigUInt::from_hex(text);
        const auto round_trip = pnm::BigUInt::from_hex(value.to_hex());
        PNM_CHECK_EQ(value, round_trip);
    }

    const std::vector<std::string> decimal_values = {
        "0",
        "1",
        "4294967296",
        "18446744073709551615",
        "340282366920938463463374607431768211455",
        "12345678901234567890123456789012345678901234567890",
    };
    for (const auto& text : decimal_values) {
        const auto value = pnm::BigUInt::from_decimal(text);
        PNM_CHECK_EQ(value.to_decimal(), text);
    }

    PNM_CHECK_EQ(pnm::BigUInt::from_hex("  0X00aBcD  ").to_hex(), "abcd");
}

void test_big_uint_add_subtract_and_shift() {
    pnm::BigUInt value = pnm::BigUInt::from_hex("ffffffffffffffff");
    value.add_small(1U);
    PNM_CHECK_EQ(value.to_hex(), "10000000000000000");
    value -= pnm::BigUInt(1U);
    PNM_CHECK_EQ(value.to_hex(), "ffffffffffffffff");

    for (std::size_t shift = 0; shift < 260; ++shift) {
        pnm::BigUInt one(1U);
        one <<= shift;
        PNM_CHECK_EQ(one, pnm::BigUInt::power_of_two(shift));
        one >>= shift;
        PNM_CHECK_EQ(one, pnm::BigUInt(1U));
    }

    const auto original = pnm::BigUInt::from_hex("123456789abcdef00112233445566778899aabbccddeeff");
    for (std::size_t shift = 0; shift < 196; ++shift) {
        auto shifted = original;
        shifted <<= shift;
        shifted >>= shift;
        PNM_CHECK_EQ(shifted, original);
    }
}

void test_schoolbook_multiplication() {
    pnm::SchoolbookBackend backend;
    pnm::CostCounters counters;

    const auto lhs = pnm::BigUInt::from_decimal("123456789012345678901234567890");
    const auto rhs = pnm::BigUInt::from_decimal("987654321098765432109876543210");
    const auto product = backend.multiply(lhs, rhs, &counters);
    PNM_CHECK_EQ(product.to_decimal(),
                 "121932631137021795226185032733622923332237463801111263526900");
    PNM_CHECK(counters.multiplication_calls == 1U);
    PNM_CHECK(counters.limb_multiplications > 0U);

#if defined(__SIZEOF_INT128__)
    std::mt19937_64 rng(0x4f6e4c6f674eULL);
    for (int iteration = 0; iteration < 20'000; ++iteration) {
        const std::uint64_t a = rng();
        const std::uint64_t b = rng();
        const auto actual = backend.multiply(pnm::BigUInt(a), pnm::BigUInt(b));
        const auto expected = from_u128(static_cast<UInt128>(a) * static_cast<UInt128>(b));
        PNM_CHECK_EQ(actual, expected);
    }
#endif

    // A multi-limb identity independent of a precomputed product:
    // (2^200 - 1)^2 = 2^400 - 2^201 + 1.
    auto mersenne = pnm::BigUInt::power_of_two(200U);
    mersenne -= pnm::BigUInt(1U);
    auto expected = pnm::BigUInt::power_of_two(400U);
    expected -= pnm::BigUInt::power_of_two(201U);
    expected.add_small(1U);
    PNM_CHECK_EQ(backend.multiply(mersenne, mersenne), expected);
}

void test_division() {
    for (std::uint64_t numerator = 0U; numerator < 2'000U; ++numerator) {
        for (std::uint64_t denominator = 1U; denominator < 100U; ++denominator) {
            const auto [quotient, remainder] =
                pnm::BigUInt::div_mod(pnm::BigUInt(numerator), pnm::BigUInt(denominator));
            PNM_CHECK_EQ(quotient, pnm::BigUInt(numerator / denominator));
            PNM_CHECK_EQ(remainder, pnm::BigUInt(numerator % denominator));
        }
    }

    auto numerator = pnm::BigUInt::power_of_two(256U);
    numerator -= pnm::BigUInt(1U);
    auto denominator = pnm::BigUInt::power_of_two(128U);
    denominator -= pnm::BigUInt(1U);
    auto expected_quotient = pnm::BigUInt::power_of_two(128U);
    expected_quotient.add_small(1U);
    const auto [quotient, remainder] = pnm::BigUInt::div_mod(numerator, denominator);
    PNM_CHECK_EQ(quotient, expected_quotient);
    PNM_CHECK(remainder.is_zero());
}

void test_newton_division() {
    pnm::SchoolbookBackend backend;
    for (std::uint64_t numerator = 0U; numerator < 750U; ++numerator) {
        for (std::uint64_t denominator = 1U; denominator < 73U; ++denominator) {
            pnm::DivisionTrace trace;
            const auto actual = pnm::div_mod_newton(
                pnm::BigUInt(numerator), pnm::BigUInt(denominator), backend, nullptr, &trace);
            PNM_CHECK_EQ(actual.first, pnm::BigUInt(numerator / denominator));
            PNM_CHECK_EQ(actual.second, pnm::BigUInt(numerator % denominator));
            PNM_CHECK(trace.quotient_remainder_identity);
            PNM_CHECK(trace.remainder_bound_holds);
            PNM_CHECK(trace.correction_bound_holds);
        }
    }

    std::mt19937_64 rng(0x4e4557544f4e4449ULL);
    for (std::size_t bits = 1U; bits <= 1024U; bits += 37U) {
        for (int iteration = 0; iteration < 40; ++iteration) {
            std::vector<pnm::BigUInt::Limb> numerator_limbs((bits + 31U) / 32U);
            std::vector<pnm::BigUInt::Limb> denominator_limbs((bits + 63U) / 64U);
            for (auto& limb : numerator_limbs) {
                limb = static_cast<pnm::BigUInt::Limb>(rng());
            }
            for (auto& limb : denominator_limbs) {
                limb = static_cast<pnm::BigUInt::Limb>(rng());
            }
            auto numerator = pnm::BigUInt::from_limbs_le(std::move(numerator_limbs));
            auto denominator = pnm::BigUInt::from_limbs_le(std::move(denominator_limbs));
            if (denominator.is_zero()) {
                denominator = pnm::BigUInt(1U);
            }
            const auto expected = pnm::BigUInt::div_mod(numerator, denominator);
            pnm::DivisionTrace trace;
            const auto actual = pnm::div_mod_newton(
                numerator, denominator, backend, nullptr, &trace);
            PNM_CHECK_EQ(actual.first, expected.first);
            PNM_CHECK_EQ(actual.second, expected.second);
            PNM_CHECK(trace.final_corrections <= 4U);
        }
    }
}

void test_newton_square_root() {
    pnm::SchoolbookBackend backend;
    for (std::uint64_t value = 0U; value < 20'000U; ++value) {
        pnm::SquareRootTrace trace;
        const auto floor = pnm::sqrt_floor_newton(
            pnm::BigUInt(value), backend, nullptr, &trace);
        PNM_CHECK_EQ(floor, pnm::BigUInt(floor_sqrt_u64(value)));
        PNM_CHECK(trace.floor_certificate_holds);
        PNM_CHECK(trace.iteration_bound_holds);
        const auto expected_floor = floor_sqrt_u64(value);
        const auto expected_ceil = expected_floor * expected_floor == value
                                       ? expected_floor
                                       : expected_floor + 1U;
        PNM_CHECK_EQ(pnm::sqrt_ceil_newton(pnm::BigUInt(value), backend),
                     pnm::BigUInt(expected_ceil));
    }

    std::mt19937_64 rng(0x4e4557544f4e5351ULL);
    for (std::size_t bits = 1U; bits <= 1024U; bits += 31U) {
        for (int iteration = 0; iteration < 25; ++iteration) {
            std::vector<pnm::BigUInt::Limb> limbs((bits + 31U) / 32U);
            for (auto& limb : limbs) {
                limb = static_cast<pnm::BigUInt::Limb>(rng());
            }
            const auto value = pnm::BigUInt::from_limbs_le(std::move(limbs));
            pnm::SquareRootTrace trace;
            const auto actual = pnm::sqrt_floor_newton(value, backend, nullptr, &trace);
            const auto expected = pnm::BigUInt::sqrt_floor(value);
            PNM_CHECK_EQ(actual, expected);
            PNM_CHECK(trace.floor_certificate_holds);
            PNM_CHECK(trace.iteration_bound_holds);
        }
    }

    for (std::size_t bits = 1U; bits <= 1024U; bits += 29U) {
        auto root = pnm::BigUInt::power_of_two(bits);
        root += pnm::BigUInt(12345U);
        const auto square = backend.multiply(root, root);
        PNM_CHECK_EQ(pnm::sqrt_floor_newton(square, backend), root);
        PNM_CHECK_EQ(pnm::sqrt_ceil_newton(square, backend), root);
    }
}

void test_square_root() {
    for (std::uint64_t value = 0U; value < 100'000U; ++value) {
        const auto expected = floor_sqrt_u64(value);
        PNM_CHECK_EQ(pnm::BigUInt::sqrt_floor(pnm::BigUInt(value)), pnm::BigUInt(expected));
        const auto ceil_expected = expected * expected == value ? expected : expected + 1U;
        PNM_CHECK_EQ(pnm::BigUInt::sqrt_ceil(pnm::BigUInt(value)),
                     pnm::BigUInt(ceil_expected));
    }

    std::mt19937_64 rng(0x53515254ULL);
    for (int iteration = 0; iteration < 10'000; ++iteration) {
        const std::uint64_t value = rng();
        PNM_CHECK_EQ(pnm::BigUInt::sqrt_floor(pnm::BigUInt(value)),
                     pnm::BigUInt(floor_sqrt_u64(value)));
    }

    const auto exact_square = pnm::BigUInt::power_of_two(400U);
    const auto exact_root = pnm::BigUInt::power_of_two(200U);
    PNM_CHECK_EQ(pnm::BigUInt::sqrt_floor(exact_square), exact_root);
    PNM_CHECK_EQ(pnm::BigUInt::sqrt_ceil(exact_square), exact_root);

    auto just_below = exact_square;
    just_below -= pnm::BigUInt(1U);
    auto floor_root = exact_root;
    floor_root -= pnm::BigUInt(1U);
    PNM_CHECK_EQ(pnm::BigUInt::sqrt_floor(just_below), floor_root);
    PNM_CHECK_EQ(pnm::BigUInt::sqrt_ceil(just_below), exact_root);
}

void test_signed_bigint() {
    pnm::SignedBigInt a(-17);
    pnm::SignedBigInt b(9);
    PNM_CHECK_EQ((a + b).to_decimal(), "-8");
    PNM_CHECK_EQ((a - b).to_decimal(), "-26");
    PNM_CHECK_EQ((b - a).to_decimal(), "26");

    pnm::SignedBigInt odd_negative(-3);
    odd_negative.truncate_right(1U);
    PNM_CHECK_EQ(odd_negative.to_decimal(), "-1");

    pnm::SchoolbookBackend backend;
    PNM_CHECK_EQ(pnm::SignedBigInt::multiply(a, b, backend).to_decimal(), "-153");
}

void test_fixed_complex_section_2_primitives() {
    pnm::SchoolbookBackend backend;
    pnm::CostCounters counters;
    constexpr std::size_t precision = 8U;

    const pnm::FixedComplex u(
        precision, pnm::SignedBigInt(128), pnm::SignedBigInt(64));  // 1/2 + i/4
    const pnm::FixedComplex v(
        precision, pnm::SignedBigInt(64), pnm::SignedBigInt(-128));  // 1/4 - i/2

    const auto half_sum = u.half_add_round(v, false, &counters);
    PNM_CHECK_EQ(half_sum.real_scaled().to_decimal(), "96");
    PNM_CHECK_EQ(half_sum.imag_scaled().to_decimal(), "-32");

    const auto product = u.multiply_round(v, backend, &counters);
    PNM_CHECK_EQ(product.real_scaled().to_decimal(), "64");
    PNM_CHECK_EQ(product.imag_scaled().to_decimal(), "-48");
    PNM_CHECK(product.is_in_closed_unit_disk(backend));

    const pnm::FixedComplex inside(
        precision, pnm::SignedBigInt(64), pnm::SignedBigInt(0));
    pnm::ScaleProjectTrace inside_trace;
    const auto doubled = inside.scale_and_project(
        pnm::BigUInt(2U), backend, nullptr, &inside_trace);
    PNM_CHECK_EQ(doubled.real_scaled().to_decimal(), "128");
    PNM_CHECK_EQ(doubled.imag_scaled().to_decimal(), "0");
    PNM_CHECK(!inside_trace.projection_used);
    PNM_CHECK(inside_trace.output_in_unit_disk);

    // Exercise the projection branch.  This input is for implementation testing;
    // it is not presented as satisfying Lemma 2.2's mathematical preconditions.
    const pnm::FixedComplex outside(
        precision, pnm::SignedBigInt(200), pnm::SignedBigInt(200));
    pnm::ScaleProjectTrace projection_trace;
    const auto projected = outside.scale_and_project(
        pnm::BigUInt(2U), backend, nullptr, &projection_trace);
    PNM_CHECK(projected.is_in_closed_unit_disk(backend));
    PNM_CHECK(projection_trace.projection_used);
    PNM_CHECK(projection_trace.output_in_unit_disk);
    PNM_CHECK(projection_trace.radius_square_root.floor_certificate_holds);
    PNM_CHECK(projection_trace.real_division.quotient_remainder_identity);
    PNM_CHECK(projection_trace.imaginary_division.quotient_remainder_identity);

    const auto scaling_error =
        pnm::FixedComplex::scaling_error(pnm::BigUInt(3U), pnm::ErrorBound::less_than(5U));
    PNM_CHECK_EQ(scaling_error.units, pnm::BigUInt(33U));
    PNM_CHECK(scaling_error.strict);

    PNM_CHECK_EQ(pnm::FixedComplex::half_add_error().units, pnm::BigUInt(1U));
    PNM_CHECK_EQ(pnm::FixedComplex::product_rounding_error().units, pnm::BigUInt(2U));
    PNM_CHECK(counters.fixed_point_rounds == 2U);
}



long double fixed_coordinate_to_long_double(
    const pnm::SignedBigInt& value,
    std::size_t precision);

std::vector<std::size_t> decode_tensor_index(
    std::size_t flat,
    const std::vector<std::size_t>& shape) {
    std::vector<std::size_t> coordinates(shape.size());
    for (std::size_t axis = shape.size(); axis-- > 0U;) {
        coordinates[axis] = flat % shape[axis];
        flat /= shape[axis];
    }
    return coordinates;
}

std::size_t encode_tensor_index(
    const std::vector<std::size_t>& coordinates,
    const std::vector<std::size_t>& shape) {
    std::size_t flat = 0U;
    for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
        flat = flat * shape[axis] + coordinates[axis];
    }
    return flat;
}

void check_complex_convolution_against_direct(
    const pnm::ComplexTensor& lhs,
    const pnm::ComplexTensor& rhs,
    const pnm::ComplexTensor& actual,
    const pnm::ComplexConvolutionTrace& trace) {
    const auto& shape = lhs.shape();
    const long double scale = std::ldexp(
        1.0L, static_cast<int>(lhs.precision()));
    const long double error_limit =
        std::stold(trace.output_error.units.to_decimal()) / scale;
    for (std::size_t output_flat = 0U; output_flat < lhs.size(); ++output_flat) {
        const auto output_coordinates = decode_tensor_index(output_flat, shape);
        long double expected_real = 0.0L;
        long double expected_imag = 0.0L;
        for (std::size_t left_flat = 0U; left_flat < lhs.size(); ++left_flat) {
            const auto left_coordinates = decode_tensor_index(left_flat, shape);
            std::vector<std::size_t> right_coordinates(shape.size());
            for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
                right_coordinates[axis] =
                    (output_coordinates[axis] + shape[axis] - left_coordinates[axis]) %
                    shape[axis];
            }
            const std::size_t right_flat =
                encode_tensor_index(right_coordinates, shape);
            const long double ar = fixed_coordinate_to_long_double(
                lhs.value(left_flat).real_scaled(), lhs.precision());
            const long double ai = fixed_coordinate_to_long_double(
                lhs.value(left_flat).imag_scaled(), lhs.precision());
            const long double br = fixed_coordinate_to_long_double(
                rhs.value(right_flat).real_scaled(), rhs.precision());
            const long double bi = fixed_coordinate_to_long_double(
                rhs.value(right_flat).imag_scaled(), rhs.precision());
            expected_real += ar * br - ai * bi;
            expected_imag += ar * bi + ai * br;
        }
        expected_real /= static_cast<long double>(lhs.size());
        expected_imag /= static_cast<long double>(lhs.size());
        const long double actual_real = fixed_coordinate_to_long_double(
            actual.value(output_flat).real_scaled(), actual.precision());
        const long double actual_imag = fixed_coordinate_to_long_double(
            actual.value(output_flat).imag_scaled(), actual.precision());
        const long double error = std::hypotl(
            actual_real - expected_real, actual_imag - expected_imag);
        PNM_CHECK(error < error_limit);
    }
}

void check_complex_dft_against_direct(
    const pnm::ComplexTensor& input,
    const pnm::ComplexTensor& actual,
    bool inverse,
    const pnm::ComplexDftTrace& trace) {
    const auto& shape = input.shape();
    const long double pi = std::acos(-1.0L);
    const long double scale = std::ldexp(
        1.0L, static_cast<int>(input.precision()));
    const long double error_limit =
        std::stold(trace.output_error.units.to_decimal()) / scale;
    const long double sign = inverse ? 1.0L : -1.0L;
    for (std::size_t output_flat = 0U; output_flat < input.size(); ++output_flat) {
        const auto output_coordinates = decode_tensor_index(output_flat, shape);
        std::complex<long double> expected(0.0L, 0.0L);
        for (std::size_t input_flat = 0U; input_flat < input.size(); ++input_flat) {
            const auto input_coordinates = decode_tensor_index(input_flat, shape);
            long double phase_fraction = 0.0L;
            for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
                phase_fraction +=
                    static_cast<long double>(output_coordinates[axis]) *
                    static_cast<long double>(input_coordinates[axis]) /
                    static_cast<long double>(shape[axis]);
            }
            const long double angle = sign * 2.0L * pi * phase_fraction;
            const std::complex<long double> root(
                std::cos(angle), std::sin(angle));
            const std::complex<long double> value(
                fixed_coordinate_to_long_double(
                    input.value(input_flat).real_scaled(), input.precision()),
                fixed_coordinate_to_long_double(
                    input.value(input_flat).imag_scaled(), input.precision()));
            expected += root * value;
        }
        expected /= static_cast<long double>(input.size());
        const std::complex<long double> observed(
            fixed_coordinate_to_long_double(
                actual.value(output_flat).real_scaled(), actual.precision()),
            fixed_coordinate_to_long_double(
                actual.value(output_flat).imag_scaled(), actual.precision()));
        PNM_CHECK(std::abs(observed - expected) < error_limit);
    }
}

void test_complex_dft_theorem_3_1() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 28U;
    std::mt19937_64 rng(0x5448454f52454d31ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-1'500'000, 1'500'000);

    for (const std::vector<std::size_t>& shape :
         {std::vector<std::size_t>{2U, 4U},
          std::vector<std::size_t>{2U, 2U, 4U}}) {
        std::size_t total = 1U;
        for (const std::size_t extent : shape) {
            total *= extent;
        }
        for (const bool inverse : {false, true}) {
            for (int iteration = 0; iteration < 6; ++iteration) {
                std::vector<pnm::FixedComplex> values;
                values.reserve(total);
                for (std::size_t index = 0U; index < total; ++index) {
                    values.emplace_back(
                        precision,
                        pnm::SignedBigInt(distribution(rng)),
                        pnm::SignedBigInt(distribution(rng)));
                    PNM_CHECK(values.back().is_in_closed_unit_disk(backend));
                }
                const pnm::ComplexTensor input(shape, std::move(values));
                pnm::CostCounters counters;
                pnm::ComplexDftTrace trace;
                const auto actual = pnm::complex_dft_normalized(
                    input, backend, inverse, &counters, &trace);
                check_complex_dft_against_direct(input, actual, inverse, trace);

                PNM_CHECK(trace.total_points == total);
                PNM_CHECK(trace.ring_dimension == shape.back());
                PNM_CHECK(trace.precision == precision);
                PNM_CHECK(trace.inverse == inverse);
                PNM_CHECK(trace.chirp_entries == total);
                PNM_CHECK(trace.pre_multiplications == total);
                PNM_CHECK(trace.post_multiplications == total);
                PNM_CHECK(trace.chirp_modular_steps > 0U);
                PNM_CHECK(trace.intermediate_bound_holds);
                PNM_CHECK(trace.theorem_error_bound_holds);
                PNM_CHECK(trace.recursive_product_budget ==
                          4U * total / shape.back());
                PNM_CHECK(trace.recursive_products <=
                          trace.recursive_product_budget);
                PNM_CHECK(trace.recursive_budget_holds);
                PNM_CHECK(trace.maximum_recursive_operand_bits <=
                          3U * shape.back() * precision);
                PNM_CHECK(trace.recursive_operand_bound_holds);
                PNM_CHECK(counters.multiplication_calls > 0U);
                for (const auto& value : actual.values()) {
                    PNM_CHECK(value.is_in_closed_unit_disk(backend));
                }
            }
        }
    }
}

void test_complex_convolution_proposition_3_5() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 28U;
    std::mt19937_64 rng(0x50524f50335f3543ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-2'000'000, 2'000'000);

    for (const std::vector<std::size_t>& shape :
         {std::vector<std::size_t>{2U, 4U},
          std::vector<std::size_t>{2U, 2U, 4U}}) {
        std::size_t total = 1U;
        for (const std::size_t extent : shape) {
            total *= extent;
        }
        for (int iteration = 0; iteration < 12; ++iteration) {
            std::vector<pnm::FixedComplex> left;
            std::vector<pnm::FixedComplex> right;
            left.reserve(total);
            right.reserve(total);
            for (std::size_t index = 0U; index < total; ++index) {
                left.emplace_back(
                    precision,
                    pnm::SignedBigInt(distribution(rng)),
                    pnm::SignedBigInt(distribution(rng)));
                right.emplace_back(
                    precision,
                    pnm::SignedBigInt(distribution(rng)),
                    pnm::SignedBigInt(distribution(rng)));
                PNM_CHECK(left.back().is_in_closed_unit_disk(backend));
                PNM_CHECK(right.back().is_in_closed_unit_disk(backend));
            }
            const pnm::ComplexTensor lhs(shape, std::move(left));
            const pnm::ComplexTensor rhs(shape, std::move(right));
            pnm::CostCounters counters;
            pnm::ComplexConvolutionTrace trace;
            const auto actual = pnm::complex_tensor_convolution_normalized(
                lhs, rhs, backend, &counters, &trace);
            check_complex_convolution_against_direct(lhs, rhs, actual, trace);

            const std::size_t r = shape.back();
            PNM_CHECK(trace.total_points == total);
            PNM_CHECK(trace.ring_dimension == r);
            PNM_CHECK(trace.prefix_points == total / r);
            PNM_CHECK(trace.root_multiplications == 2U * total);
            PNM_CHECK(trace.inverse_root_multiplications == total);
            PNM_CHECK(trace.recursive_product_budget == 4U * total / r);
            PNM_CHECK(trace.recursive_products <= trace.recursive_product_budget);
            PNM_CHECK(trace.recursive_budget_holds);
            PNM_CHECK(trace.maximum_recursive_operand_bits <=
                      3U * r * precision);
            PNM_CHECK(trace.recursive_operand_bound_holds);
            PNM_CHECK(trace.output_bound_implies_paper_bound);
            PNM_CHECK(trace.roots.guard_bound_holds);
            PNM_CHECK(trace.roots.all_outputs_in_unit_disk);
            for (const auto& value : actual.values()) {
                PNM_CHECK(value.is_in_closed_unit_disk(backend));
            }
            PNM_CHECK(counters.multiplication_calls > 0U);
        }
    }
}

pnm::SyntheticRingElement naive_synthetic_product(
    const pnm::SyntheticRingElement& lhs,
    const pnm::SyntheticRingElement& rhs) {
    const std::size_t r = lhs.dimension();
    const std::size_t p = lhs.precision();
    const std::int64_t denominator =
        static_cast<std::int64_t>(std::uint64_t{1} << p) * static_cast<std::int64_t>(r);
    std::vector<std::int64_t> real(r, 0);
    std::vector<std::int64_t> imag(r, 0);
    for (std::size_t i = 0U; i < r; ++i) {
        const auto ar = std::stoll(lhs.coefficient(i).real_scaled().to_decimal());
        const auto ai = std::stoll(lhs.coefficient(i).imag_scaled().to_decimal());
        for (std::size_t j = 0U; j < r; ++j) {
            const auto br = std::stoll(rhs.coefficient(j).real_scaled().to_decimal());
            const auto bi = std::stoll(rhs.coefficient(j).imag_scaled().to_decimal());
            std::size_t index = i + j;
            std::int64_t sign = 1;
            if (index >= r) {
                index -= r;
                sign = -1;
            }
            real[index] += sign * (ar * br - ai * bi);
            imag[index] += sign * (ar * bi + ai * br);
        }
    }

    std::vector<pnm::FixedComplex> output;
    output.reserve(r);
    for (std::size_t index = 0U; index < r; ++index) {
        output.emplace_back(p,
                            pnm::SignedBigInt(real[index] / denominator),
                            pnm::SignedBigInt(imag[index] / denominator));
    }
    return pnm::SyntheticRingElement(p, std::move(output));
}

pnm::SyntheticRingElement make_synthetic_element(
    std::size_t precision,
    const std::vector<std::pair<std::int64_t, std::int64_t>>& scaled_coefficients) {
    std::vector<pnm::FixedComplex> coefficients;
    coefficients.reserve(scaled_coefficients.size());
    for (const auto& [real, imag] : scaled_coefficients) {
        coefficients.emplace_back(
            precision, pnm::SignedBigInt(real), pnm::SignedBigInt(imag));
    }
    return pnm::SyntheticRingElement(precision, std::move(coefficients));
}

long double fixed_coordinate_to_long_double(const pnm::SignedBigInt& value,
                                            std::size_t precision) {
    return std::stold(value.to_decimal()) / std::ldexp(1.0L, static_cast<int>(precision));
}


void test_certified_real_exponentials() {
    pnm::SchoolbookBackend backend;
    pnm::CostCounters counters;
    pnm::CertifiedRealExponential evaluator(backend, &counters);

    pnm::PiIntervalTrace pi_trace;
    const auto pi = evaluator.pi_interval(96U, &pi_trace);
    PNM_CHECK(pi.valid());
    PNM_CHECK(pi_trace.remainder_bounds_hold);
    PNM_CHECK(pi_trace.machin_interval_positive);
    PNM_CHECK(pi_trace.arctan_five_terms > pi_trace.arctan_239_terms);
    PNM_CHECK(pi_trace.interval_width_units == pi.width_units());

    constexpr std::size_t precision = 48U;
    const long double scale = std::ldexp(1.0L, static_cast<int>(precision));
    const long double pi_host = std::acos(-1.0L);
    for (const std::uint64_t numerator : {1U, 2U, 10U, 64U}) {
        pnm::RealExpTrace trace;
        const auto value = evaluator.negative_pi_ratio(
            pnm::BigUInt(numerator), pnm::BigUInt(5U), precision, &trace);
        const long double observed = fixed_coordinate_to_long_double(
            value.real_scaled(), precision);
        const long double expected = std::exp(
            -pi_host * static_cast<long double>(numerator) / 5.0L);
        PNM_CHECK(std::abs(observed - expected) < 2.0L / scale);
        PNM_CHECK(trace.interval_certificate_holds);
        PNM_CHECK(trace.unit_disk_holds);
        PNM_CHECK(trace.output_error.units == pnm::BigUInt(2U));
        PNM_CHECK(value.imag_scaled().is_zero());
    }

    pnm::RealExpTrace positive_trace;
    const auto positive = evaluator.positive_pi_ratio_scaled(
        pnm::BigUInt(1U), pnm::BigUInt(5U), 4U, precision, &positive_trace);
    const long double positive_observed = fixed_coordinate_to_long_double(
        positive.real_scaled(), precision);
    const long double positive_expected = std::exp(pi_host / 5.0L) / 16.0L;
    PNM_CHECK(std::abs(positive_observed - positive_expected) < 2.0L / scale);
    PNM_CHECK(positive_trace.positive_scaled);
    PNM_CHECK(positive_trace.interval_certificate_holds);
    PNM_CHECK(positive_trace.unit_disk_holds);

    // The paper's j > kp shortcut is exact at the requested error scale.
    pnm::RealExpTrace zero_trace;
    const auto zero = evaluator.negative_pi_ratio(
        pnm::BigUInt(10'000U), pnm::BigUInt(3U), precision, &zero_trace);
    PNM_CHECK(zero.real_scaled().is_zero());
    PNM_CHECK(zero_trace.zero_shortcut);
}


pnm::FixedComplex fixed_from_long_double(
    const std::complex<long double>& value,
    std::size_t precision) {
    const auto coordinate = [precision](long double input) {
        if (input == 0.0L) {
            return pnm::SignedBigInt{};
        }
        int exponent = 0;
        const long double mantissa = std::frexp(std::abs(input), &exponent);
        constexpr int mantissa_bits = 62;
        const auto integer_mantissa = static_cast<std::uint64_t>(
            std::llround(std::ldexp(mantissa, mantissa_bits)));
        pnm::BigUInt magnitude(integer_mantissa);
        const long shift = static_cast<long>(precision) + exponent - mantissa_bits;
        if (shift >= 0) {
            magnitude <<= static_cast<std::size_t>(shift);
        } else {
            magnitude >>= static_cast<std::size_t>(-shift);
        }
        return pnm::SignedBigInt(input < 0.0L ? -1 : 1, std::move(magnitude));
    };
    return pnm::FixedComplex(
        precision, coordinate(value.real()), coordinate(value.imag()));
}

std::vector<std::complex<long double>> direct_tensor_dft(
    const std::vector<std::complex<long double>>& input,
    const std::vector<std::size_t>& shape) {
    const std::size_t total = pnm::tensor_size_checked(shape);
    PNM_CHECK(input.size() == total);
    const long double pi = std::acos(-1.0L);
    std::vector<std::complex<long double>> output(total);
    for (std::size_t output_flat = 0U; output_flat < total; ++output_flat) {
        const auto output_coordinates = decode_tensor_index(output_flat, shape);
        for (std::size_t input_flat = 0U; input_flat < total; ++input_flat) {
            const auto input_coordinates = decode_tensor_index(input_flat, shape);
            long double phase = 0.0L;
            for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
                phase += static_cast<long double>(output_coordinates[axis]) *
                         static_cast<long double>(input_coordinates[axis]) /
                         static_cast<long double>(shape[axis]);
            }
            output[output_flat] += input[input_flat] *
                std::exp(std::complex<long double>(0.0L, -2.0L * pi * phase));
        }
        output[output_flat] /= static_cast<long double>(total);
    }
    return output;
}

void test_gaussian_resampling_theorem_4_1() {
    pnm::SchoolbookBackend backend;
    pnm::CostCounters counters;
    constexpr std::size_t precision = 104U;
    const std::vector<std::size_t> source_shape{3U, 5U};
    const std::vector<std::size_t> target_shape{8U, 8U};
    pnm::GaussianTensorResampler resampler(
        source_shape, target_shape, 4U, precision, backend, &counters);
    PNM_CHECK(resampler.gamma() == 64U);

    std::vector<pnm::FixedComplex> fixed_values;
    std::vector<std::complex<long double>> oracle_values;
    fixed_values.reserve(15U);
    oracle_values.reserve(15U);
    for (std::size_t index = 0U; index < 15U; ++index) {
        const std::complex<long double> value(
            static_cast<long double>(static_cast<int>(index) - 7) / 1000.0L,
            static_cast<long double>(static_cast<int>(index % 5U) - 2) / 1200.0L);
        fixed_values.push_back(fixed_from_long_double(value, precision));
        oracle_values.push_back(value);
    }
    const pnm::ComplexTensor input(source_shape, std::move(fixed_values));

    pnm::GaussianTensorTrace a_trace;
    const auto embedded = resampler.apply_A(input, &a_trace);
    PNM_CHECK(embedded.shape() == target_shape);
    PNM_CHECK(a_trace.layout_bound_holds);
    PNM_CHECK(a_trace.all_axis_certificates_hold);
    PNM_CHECK(a_trace.all_outputs_in_unit_disk);
    PNM_CHECK(a_trace.output_error.units == pnm::BigUInt(21'632U));

    pnm::ComplexDftTrace dft_trace;
    const auto transformed = pnm::complex_dft_normalized(
        embedded, backend, false, &counters, &dft_trace);
    PNM_CHECK(dft_trace.theorem_error_bound_holds);

    pnm::GaussianTensorTrace b_trace;
    const auto contracted = resampler.apply_B(transformed, &b_trace);
    PNM_CHECK(contracted.shape() == source_shape);
    PNM_CHECK(b_trace.layout_bound_holds);
    PNM_CHECK(b_trace.all_axis_certificates_hold);
    PNM_CHECK(b_trace.all_outputs_in_unit_disk);

    const auto expected = direct_tensor_dft(oracle_values, source_shape);
    long double maximum_error = 0.0L;
    const pnm::BigUInt recovery_scale = pnm::BigUInt::power_of_two(resampler.gamma());
    for (std::size_t index = 0U; index < contracted.size(); ++index) {
        pnm::ScaleProjectTrace scale_trace;
        const auto recovered = contracted.value(index).scale_and_project(
            recovery_scale, backend, &counters, &scale_trace);
        const std::complex<long double> observed(
            fixed_coordinate_to_long_double(recovered.real_scaled(), precision),
            fixed_coordinate_to_long_double(recovered.imag_scaled(), precision));
        maximum_error = std::max(maximum_error, std::abs(observed - expected[index]));
        PNM_CHECK(scale_trace.output_in_unit_disk);
    }
    // This numerical oracle is only a smoke test; the executable integer
    // certificates above carry the theorem's p-bit error proof.  The margin is
    // dominated by the long-double oracle after the 2^64 recovery scaling.
    PNM_CHECK(maximum_error < 1.0e-10L);
}


std::vector<std::complex<long double>> direct_tensor_cyclic_convolution_normalized(
    const std::vector<std::complex<long double>>& lhs,
    const std::vector<std::complex<long double>>& rhs,
    const std::vector<std::size_t>& shape) {
    const std::size_t total = pnm::tensor_size_checked(shape);
    PNM_CHECK(lhs.size() == total);
    PNM_CHECK(rhs.size() == total);
    std::vector<std::complex<long double>> output(total);
    for (std::size_t left = 0U; left < total; ++left) {
        const auto left_coordinates = decode_tensor_index(left, shape);
        for (std::size_t right = 0U; right < total; ++right) {
            const auto right_coordinates = decode_tensor_index(right, shape);
            std::vector<std::size_t> target_coordinates(shape.size());
            for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
                target_coordinates[axis] =
                    (left_coordinates[axis] + right_coordinates[axis]) % shape[axis];
            }
            const std::size_t target =
                encode_tensor_index(target_coordinates, shape);
            output[target] += lhs[left] * rhs[right];
        }
    }
    for (auto& value : output) {
        value /= static_cast<long double>(total);
    }
    return output;
}

void test_coprime_dft_proposition_5_2() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<std::size_t> source_shape{3U, 5U};
    const std::vector<std::size_t> target_shape{8U, 8U};

    std::vector<pnm::FixedComplex> fixed_values;
    std::vector<std::complex<long double>> oracle_values;
    for (std::size_t index = 0U; index < 15U; ++index) {
        const std::complex<long double> value(
            static_cast<long double>(static_cast<int>(index) - 7) / 1200.0L,
            static_cast<long double>(static_cast<int>(index % 3U) - 1) / 1600.0L);
        fixed_values.push_back(fixed_from_long_double(value, precision));
        oracle_values.push_back(value);
    }
    const pnm::ComplexTensor input(source_shape, std::move(fixed_values));

    pnm::CostCounters counters;
    pnm::CoprimeDftTrace trace;
    const auto actual = pnm::coprime_dft_normalized(
        input, target_shape, 4U, backend, false, &counters, &trace);
    const auto expected = direct_tensor_dft(oracle_values, source_shape);
    long double maximum_error = 0.0L;
    for (std::size_t index = 0U; index < actual.size(); ++index) {
        const std::complex<long double> observed(
            fixed_coordinate_to_long_double(actual.value(index).real_scaled(), precision),
            fixed_coordinate_to_long_double(actual.value(index).imag_scaled(), precision));
        maximum_error = std::max(maximum_error, std::abs(observed - expected[index]));
    }
    PNM_CHECK(maximum_error < 1.0e-10L);
    PNM_CHECK(trace.source_points == 15U);
    PNM_CHECK(trace.target_points == 64U);
    PNM_CHECK(trace.ring_dimension == 8U);
    PNM_CHECK(trace.gamma == 64U);
    PNM_CHECK(trace.scale_and_project_calls == 15U);
    PNM_CHECK(trace.all_outputs_in_unit_disk);
    PNM_CHECK(trace.recursive_product_budget == 32U);
    PNM_CHECK(trace.recursive_products <= trace.recursive_product_budget);
    PNM_CHECK(trace.recursive_budget_holds);
    PNM_CHECK(trace.recursive_operand_bound_holds);
    PNM_CHECK(!trace.dimension_term_absorbed);
    PNM_CHECK(!trace.proposition_error_bound_holds);
    PNM_CHECK(counters.multiplication_calls > 0U);

    pnm::CoprimeDftTrace inverse_trace;
    const auto inverse = pnm::coprime_dft_normalized(
        actual, target_shape, 4U, backend, true, nullptr, &inverse_trace);
    long double round_trip_error = 0.0L;
    for (std::size_t index = 0U; index < inverse.size(); ++index) {
        const std::complex<long double> observed(
            fixed_coordinate_to_long_double(inverse.value(index).real_scaled(), precision),
            fixed_coordinate_to_long_double(inverse.value(index).imag_scaled(), precision));
        round_trip_error = std::max(
            round_trip_error,
            std::abs(observed - oracle_values[index] / 15.0L));
    }
    PNM_CHECK(round_trip_error < 2.0e-10L);
    PNM_CHECK(inverse_trace.inverse);
}

void test_coprime_convolution_proposition_5_3() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 104U;
    const std::vector<std::size_t> source_shape{3U, 5U};
    const std::vector<std::size_t> target_shape{8U, 8U};
    std::vector<pnm::FixedComplex> lhs_fixed;
    std::vector<pnm::FixedComplex> rhs_fixed;
    std::vector<std::complex<long double>> lhs_oracle;
    std::vector<std::complex<long double>> rhs_oracle;
    for (std::size_t index = 0U; index < 15U; ++index) {
        const std::complex<long double> left(
            static_cast<long double>(static_cast<int>(index % 5U) - 2) / 100.0L,
            static_cast<long double>(static_cast<int>(index % 3U) - 1) / 120.0L);
        const std::complex<long double> right(
            static_cast<long double>(static_cast<int>(index % 7U) - 3) / 110.0L,
            static_cast<long double>(static_cast<int>(index % 4U) - 2) / 140.0L);
        lhs_fixed.push_back(fixed_from_long_double(left, precision));
        rhs_fixed.push_back(fixed_from_long_double(right, precision));
        lhs_oracle.push_back(left);
        rhs_oracle.push_back(right);
    }
    const pnm::ComplexTensor lhs(source_shape, std::move(lhs_fixed));
    const pnm::ComplexTensor rhs(source_shape, std::move(rhs_fixed));

    pnm::CoprimeConvolutionTrace trace;
    const auto actual = pnm::coprime_tensor_convolution_normalized(
        lhs, rhs, target_shape, 4U, backend, nullptr, &trace);
    const auto expected = direct_tensor_cyclic_convolution_normalized(
        lhs_oracle, rhs_oracle, source_shape);
    long double maximum_error = 0.0L;
    for (std::size_t index = 0U; index < actual.size(); ++index) {
        const std::complex<long double> observed(
            fixed_coordinate_to_long_double(actual.value(index).real_scaled(), precision),
            fixed_coordinate_to_long_double(actual.value(index).imag_scaled(), precision));
        maximum_error = std::max(maximum_error, std::abs(observed - expected[index]));
    }
    PNM_CHECK(maximum_error < 5.0e-10L);
    PNM_CHECK(trace.pointwise_products == 15U);
    PNM_CHECK(trace.scale_and_project_calls == 15U);
    PNM_CHECK(trace.all_outputs_in_unit_disk);
    PNM_CHECK(trace.recursive_product_budget == 96U);
    PNM_CHECK(trace.recursive_products <= trace.recursive_product_budget);
    PNM_CHECK(trace.recursive_budget_holds);
    PNM_CHECK(trace.recursive_operand_bound_holds);
}


void test_integer_multiplication_proposition_5_4() {
    pnm::SchoolbookBackend backend;
    const auto profile = pnm::executable_section_5_profile();
    const auto lhs = pnm::BigUInt::from_hex(
        "d5b1a9c77f034ae28619bc55a04d72f1");
    const auto rhs = pnm::BigUInt::from_hex(
        "8c02e59b73ad1145f76c20891be6d3a7");

    pnm::CostCounters counters;
    pnm::IntegerReductionTrace trace;
    const auto actual = pnm::multiply_via_section_5(
        lhs, rhs, profile, backend, &counters, &trace);
    const auto expected = pnm::BigUInt::multiply_schoolbook(lhs, rhs);
    PNM_CHECK_EQ(actual, expected);
    PNM_CHECK(trace.profile_hypotheses_hold);
    PNM_CHECK(trace.pairwise_coprime_source);
    PNM_CHECK(trace.input_bits == 128U);
    PNM_CHECK(trace.chunks == 16U);
    PNM_CHECK(trace.source_points == 35U);
    PNM_CHECK(trace.target_points == 64U);
    PNM_CHECK(trace.ring_dimension == 8U);
    PNM_CHECK(trace.polynomial_degree_bound == 30U);
    PNM_CHECK(trace.no_cyclic_wrap);
    PNM_CHECK(trace.quarter_error_certificate_holds);
    PNM_CHECK(trace.all_imaginary_coordinates_round_to_zero);
    PNM_CHECK(trace.all_coefficients_nonnegative);
    PNM_CHECK(trace.maximum_recovered_coefficient_bits <= 24U);
    PNM_CHECK(trace.three_b_coefficient_bound_holds);
    PNM_CHECK(trace.reconstruction_certificate_holds);
    PNM_CHECK(trace.convolution.recursive_product_budget == 96U);
    PNM_CHECK(trace.convolution.recursive_products <=
              trace.convolution.recursive_product_budget);
    PNM_CHECK(trace.forward_layout_comparisons > 0U);
    PNM_CHECK(trace.inverse_layout_comparisons > 0U);
    PNM_CHECK(counters.multiplication_calls > 0U);
}

void test_gaussian_resampling_rejects_invalid_parameters() {
    pnm::SchoolbookBackend backend;

    bool rejected_small_precision = false;
    try {
        pnm::GaussianResampler1D invalid({5U, 8U, 4U, 64U}, backend);
        (void)invalid;
    } catch (const std::invalid_argument&) {
        rejected_small_precision = true;
    }
    PNM_CHECK(rejected_small_precision);

    bool rejected_non_coprime_sizes = false;
    try {
        pnm::GaussianResampler1D invalid({4U, 8U, 4U, 104U}, backend);
        (void)invalid;
    } catch (const std::invalid_argument&) {
        rejected_non_coprime_sizes = true;
    }
    PNM_CHECK(rejected_non_coprime_sizes);
}

void test_power_of_two_root_tables() {
    pnm::SchoolbookBackend backend;
    constexpr std::size_t precision = 44U;
    const long double pi = std::acos(-1.0L);
    for (std::size_t order : {4U, 8U, 16U, 32U, 64U}) {
        pnm::RootTableTrace trace;
        const auto roots = pnm::power_of_two_root_table(
            order, precision, backend, nullptr, &trace);
        PNM_CHECK(roots.size() == order);
        PNM_CHECK(trace.order == order);
        PNM_CHECK(trace.precision == precision);
        PNM_CHECK(trace.work_precision > precision);
        PNM_CHECK(trace.guard_bound_holds);
        PNM_CHECK(trace.all_outputs_in_unit_disk);
        PNM_CHECK_EQ(trace.output_error.units, pnm::BigUInt(2U));
        PNM_CHECK(trace.output_error.strict);

        const long double tolerance = 2.0L * std::ldexp(1.0L, -static_cast<int>(precision));
        for (std::size_t exponent = 0U; exponent < order; ++exponent) {
            const long double angle =
                2.0L * pi * static_cast<long double>(exponent) /
                static_cast<long double>(order);
            const long double actual_real = fixed_coordinate_to_long_double(
                roots[exponent].real_scaled(), precision);
            const long double actual_imag = fixed_coordinate_to_long_double(
                roots[exponent].imag_scaled(), precision);
            const long double error = std::hypotl(
                actual_real - std::cos(angle), actual_imag - std::sin(angle));
            PNM_CHECK(error < tolerance);
            PNM_CHECK(roots[exponent].is_in_closed_unit_disk(backend));
        }

        PNM_CHECK_EQ(roots.front().real_scaled(),
                     pnm::SignedBigInt(1, pnm::BigUInt::power_of_two(precision)));
        PNM_CHECK(roots.front().imag_scaled().is_zero());
    }
}

void test_synthetic_ring_kronecker() {
    constexpr std::size_t precision = 8U;
    const auto lhs = make_synthetic_element(
        precision, {{37, -21}, {-13, 11}, {52, 7}, {-29, -31}});
    const auto rhs = make_synthetic_element(
        precision, {{19, 23}, {41, -17}, {-9, 33}, {27, 5}});

    pnm::SchoolbookBackend backend;
    pnm::CostCounters counters;
    pnm::KroneckerTrace trace;
    const auto actual = pnm::SyntheticRingElement::multiply_normalized_kronecker(
        lhs, rhs, backend, &counters, &trace);
    const auto expected = naive_synthetic_product(lhs, rhs);
    PNM_CHECK_EQ(actual, expected);
    PNM_CHECK(counters.multiplication_calls == 4U);
    PNM_CHECK(counters.fixed_point_rounds == lhs.dimension());
    PNM_CHECK(trace.operand_bound_holds);
    for (const auto bits : trace.packed_operand_bits) {
        PNM_CHECK(bits <= 3U * precision * lhs.dimension());
    }

    std::mt19937_64 rng(0x4b524f4e45434b45ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-200, 200);
    for (int iteration = 0; iteration < 500; ++iteration) {
        std::vector<std::pair<std::int64_t, std::int64_t>> left_coefficients;
        std::vector<std::pair<std::int64_t, std::int64_t>> right_coefficients;
        for (std::size_t index = 0U; index < 8U; ++index) {
            left_coefficients.emplace_back(distribution(rng), distribution(rng));
            right_coefficients.emplace_back(distribution(rng), distribution(rng));
        }
        const auto left = make_synthetic_element(10U, left_coefficients);
        const auto right = make_synthetic_element(10U, right_coefficients);
        const auto kronecker =
            pnm::SyntheticRingElement::multiply_normalized_kronecker(left, right, backend);
        PNM_CHECK_EQ(kronecker, naive_synthetic_product(left, right));
    }
}



struct SmallComplex {
    std::int64_t real = 0;
    std::int64_t imag = 0;
};

std::vector<std::vector<SmallComplex>> direct_synthetic_transform_numerators(
    const std::vector<pnm::SyntheticRingElement>& input,
    bool inverse) {
    const std::size_t t = input.size();
    const std::size_t r = input.front().dimension();
    const std::size_t two_r = 2U * r;
    const std::size_t step = two_r / t;
    std::vector<std::vector<SmallComplex>> output(
        t, std::vector<SmallComplex>(r));

    for (std::size_t j = 0U; j < t; ++j) {
        for (std::size_t k = 0U; k < t; ++k) {
            const std::size_t positive = (step * j * k) % two_r;
            const std::size_t exponent =
                inverse || positive == 0U ? positive : two_r - positive;
            for (std::size_t source = 0U; source < r; ++source) {
                std::size_t target = (source + exponent) % two_r;
                std::int64_t sign = 1;
                if (target >= r) {
                    target -= r;
                    sign = -1;
                }
                output[j][target].real += sign * std::stoll(
                    input[k].coefficient(source).real_scaled().to_decimal());
                output[j][target].imag += sign * std::stoll(
                    input[k].coefficient(source).imag_scaled().to_decimal());
            }
        }
    }
    return output;
}

void check_synthetic_transform_error(
    const std::vector<pnm::SyntheticRingElement>& input,
    const std::vector<pnm::SyntheticRingElement>& actual,
    bool inverse) {
    const auto exact_numerators = direct_synthetic_transform_numerators(input, inverse);
    const std::int64_t t = static_cast<std::int64_t>(input.size());
    const std::int64_t stages = static_cast<std::int64_t>(std::countr_zero(input.size()));
    const std::int64_t bound_numerator = stages * t;
    const std::int64_t bound_squared = bound_numerator * bound_numerator;

    for (std::size_t j = 0U; j < input.size(); ++j) {
        for (std::size_t coefficient = 0U; coefficient < input.front().dimension();
             ++coefficient) {
            const auto actual_real =
                std::stoll(actual[j].coefficient(coefficient).real_scaled().to_decimal());
            const auto actual_imag =
                std::stoll(actual[j].coefficient(coefficient).imag_scaled().to_decimal());
            const std::int64_t real_error =
                actual_real * t - exact_numerators[j][coefficient].real;
            const std::int64_t imag_error =
                actual_imag * t - exact_numerators[j][coefficient].imag;
            PNM_CHECK(real_error * real_error + imag_error * imag_error <= bound_squared);
        }
    }
}

void test_synthetic_fft_lemma_3_2() {
    pnm::SchoolbookBackend backend;
    std::mt19937_64 rng(0x53594e5448464654ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-64, 64);

    for (const std::size_t r : {4U, 8U}) {
        for (std::size_t t = 1U; t <= 2U * r; t *= 2U) {
            for (const bool inverse : {false, true}) {
                std::vector<pnm::SyntheticRingElement> input;
                input.reserve(t);
                for (std::size_t vector_index = 0U; vector_index < t; ++vector_index) {
                    std::vector<std::pair<std::int64_t, std::int64_t>> coefficients;
                    coefficients.reserve(r);
                    for (std::size_t coefficient = 0U; coefficient < r; ++coefficient) {
                        coefficients.emplace_back(distribution(rng), distribution(rng));
                    }
                    input.push_back(make_synthetic_element(10U, coefficients));
                }

                pnm::CostCounters counters;
                pnm::SyntheticFftTrace trace;
                const auto actual =
                    pnm::synthetic_fft_normalized(input, inverse, &counters, &trace);
                check_synthetic_transform_error(input, actual, inverse);

                const std::size_t stages = static_cast<std::size_t>(std::countr_zero(t));
                PNM_CHECK(trace.stages == stages);
                PNM_CHECK(trace.butterflies == (t / 2U) * stages);
                PNM_CHECK(trace.ring_half_operations == t * stages);
                PNM_CHECK(trace.coordinate_half_rounds == t * r * stages);
                PNM_CHECK(trace.twiddle_rotations == (t / 2U) * stages);
                PNM_CHECK(trace.twiddle_coefficient_moves ==
                          (t * r / 2U) * stages);
                PNM_CHECK(trace.interleave_ring_moves == t * stages);
                PNM_CHECK_EQ(trace.error_bound.units,
                             pnm::BigUInt(static_cast<std::uint64_t>(stages)));
                PNM_CHECK(counters.multiplication_calls == 0U);
                PNM_CHECK(counters.fixed_point_rounds == t * stages * r);
                for (const auto& ring_value : actual) {
                    for (const auto& coefficient : ring_value.coefficients()) {
                        PNM_CHECK(coefficient.is_in_closed_unit_disk(backend));
                    }
                }
            }
        }
    }
}

void test_synthetic_fft_rejects_invalid_shapes() {
    auto expect_invalid_argument = [](auto&& operation) {
        bool rejected = false;
        try {
            operation();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        PNM_CHECK(rejected);
    };

    expect_invalid_argument([] {
        const std::vector<pnm::SyntheticRingElement> empty;
        (void)pnm::synthetic_fft_normalized(empty);
    });

    const auto ring4 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> length_three = {ring4, ring4, ring4};
        (void)pnm::synthetic_fft_normalized(length_three);
    });

    const auto ring2 = make_synthetic_element(8U, {{1, 0}, {0, 1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> too_long(8U, ring2);
        (void)pnm::synthetic_fft_normalized(too_long);
    });

    const auto ring8 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {-1, 1}, {1, -1}, {-1, -1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> mismatched = {ring4, ring8};
        (void)pnm::synthetic_fft_normalized(mismatched);
    });

    const auto ring4_other_precision = make_synthetic_element(
        9U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> mismatched = {
            ring4, ring4_other_precision};
        (void)pnm::synthetic_fft_normalized(mismatched);
    });

    const auto ring3 = make_synthetic_element(8U, {{1, 0}, {0, 1}, {-1, 0}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> invalid_ring_dimension = {ring3, ring3};
        (void)pnm::synthetic_fft_normalized(invalid_ring_dimension);
    });
}

std::vector<std::size_t> decode_row_major_index(
    std::size_t flat_index,
    const std::vector<std::size_t>& shape) {
    std::vector<std::size_t> coordinates(shape.size(), 0U);
    for (std::size_t axis = shape.size(); axis-- > 0U;) {
        coordinates[axis] = flat_index % shape[axis];
        flat_index /= shape[axis];
    }
    PNM_CHECK(flat_index == 0U);
    return coordinates;
}

std::vector<std::vector<SmallComplex>> direct_synthetic_tensor_transform_numerators(
    const pnm::SyntheticTensor& input,
    bool inverse) {
    const std::size_t total = input.size();
    const std::size_t r = input.ring_dimension();
    const std::size_t two_r = 2U * r;
    std::vector<std::vector<SmallComplex>> output(
        total, std::vector<SmallComplex>(r));

    std::vector<std::vector<std::size_t>> coordinates;
    coordinates.reserve(total);
    for (std::size_t index = 0U; index < total; ++index) {
        coordinates.push_back(decode_row_major_index(index, input.shape()));
    }

    for (std::size_t output_index = 0U; output_index < total; ++output_index) {
        for (std::size_t input_index = 0U; input_index < total; ++input_index) {
            std::size_t positive_exponent = 0U;
            for (std::size_t axis = 0U; axis < input.rank(); ++axis) {
                const std::size_t step = two_r / input.shape()[axis];
                const std::size_t term =
                    (step * coordinates[output_index][axis] *
                     coordinates[input_index][axis]) %
                    two_r;
                positive_exponent = (positive_exponent + term) % two_r;
            }
            const std::size_t exponent =
                (inverse || positive_exponent == 0U)
                    ? positive_exponent
                    : two_r - positive_exponent;

            for (std::size_t source = 0U; source < r; ++source) {
                std::size_t target = (source + exponent) % two_r;
                std::int64_t sign = 1;
                if (target >= r) {
                    target -= r;
                    sign = -1;
                }
                output[output_index][target].real +=
                    sign * std::stoll(input.value(input_index)
                                           .coefficient(source)
                                           .real_scaled()
                                           .to_decimal());
                output[output_index][target].imag +=
                    sign * std::stoll(input.value(input_index)
                                           .coefficient(source)
                                           .imag_scaled()
                                           .to_decimal());
            }
        }
    }
    return output;
}

void check_synthetic_tensor_transform_error(const pnm::SyntheticTensor& input,
                                            const pnm::SyntheticTensor& actual,
                                            bool inverse) {
    const auto exact_numerators =
        direct_synthetic_tensor_transform_numerators(input, inverse);
    const std::int64_t total = static_cast<std::int64_t>(input.size());
    std::int64_t axis_log_sum = 0;
    for (const std::size_t extent : input.shape()) {
        axis_log_sum += static_cast<std::int64_t>(std::countr_zero(extent));
    }
    const std::int64_t bound_numerator = total * axis_log_sum;
    const std::int64_t bound_squared = bound_numerator * bound_numerator;

    PNM_CHECK_EQ(actual.shape(), input.shape());
    for (std::size_t point = 0U; point < input.size(); ++point) {
        for (std::size_t coefficient = 0U; coefficient < input.ring_dimension();
             ++coefficient) {
            const auto actual_real = std::stoll(
                actual.value(point).coefficient(coefficient).real_scaled().to_decimal());
            const auto actual_imag = std::stoll(
                actual.value(point).coefficient(coefficient).imag_scaled().to_decimal());
            const std::int64_t real_error =
                actual_real * total - exact_numerators[point][coefficient].real;
            const std::int64_t imag_error =
                actual_imag * total - exact_numerators[point][coefficient].imag;
            PNM_CHECK(real_error * real_error + imag_error * imag_error <= bound_squared);
        }
    }
}

void test_synthetic_tensor_fft_proposition_3_3() {
    constexpr std::size_t precision = 10U;
    constexpr std::size_t r = 4U;
    pnm::SchoolbookBackend backend;
    std::mt19937_64 rng(0x50524f50335f3346ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-24, 24);

    const std::vector<std::vector<std::size_t>> shapes = {
        {2U, 2U}, {2U, 4U}, {4U, 2U}, {2U, 2U, 2U}};
    for (const auto& shape : shapes) {
        std::size_t total = 1U;
        std::size_t axis_log_sum = 0U;
        std::size_t expected_axis_calls = 0U;
        for (const std::size_t extent : shape) {
            total *= extent;
            axis_log_sum += static_cast<std::size_t>(std::countr_zero(extent));
        }
        for (const std::size_t extent : shape) {
            expected_axis_calls += total / extent;
        }

        for (const bool inverse : {false, true}) {
            for (int iteration = 0; iteration < 50; ++iteration) {
                std::vector<pnm::SyntheticRingElement> values;
                values.reserve(total);
                for (std::size_t point = 0U; point < total; ++point) {
                    std::vector<std::pair<std::int64_t, std::int64_t>> coefficients;
                    coefficients.reserve(r);
                    for (std::size_t coefficient = 0U; coefficient < r; ++coefficient) {
                        coefficients.emplace_back(distribution(rng), distribution(rng));
                    }
                    values.push_back(make_synthetic_element(precision, coefficients));
                }
                const pnm::SyntheticTensor input(shape, std::move(values));

                pnm::CostCounters counters;
                pnm::SyntheticTensorFftTrace trace;
                const auto actual =
                    pnm::synthetic_tensor_fft_normalized(input, inverse, &counters, &trace);
                check_synthetic_tensor_transform_error(input, actual, inverse);

                PNM_CHECK(trace.axes == shape.size());
                PNM_CHECK(trace.total_points == total);
                PNM_CHECK(trace.ring_dimension == r);
                PNM_CHECK(trace.precision == precision);
                PNM_CHECK(trace.axis_log_sum == axis_log_sum);
                PNM_CHECK(trace.axis_transform_calls == expected_axis_calls);
                PNM_CHECK(trace.input_ring_copies == total);
                PNM_CHECK(trace.line_input_ring_copies == total * shape.size());
                PNM_CHECK(trace.line_output_ring_moves == total * shape.size());
                PNM_CHECK(trace.gather_ring_copies == trace.line_input_ring_copies);
                PNM_CHECK(trace.scatter_ring_moves == trace.line_output_ring_moves);
                PNM_CHECK(trace.transpose_forward_ring_moves ==
                          total * (axis_log_sum + shape.size()));
                PNM_CHECK(trace.transpose_inverse_ring_moves ==
                          total * (2U * axis_log_sum + shape.size()));
                PNM_CHECK(trace.transpose_ring_move_bound ==
                          total * (3U * axis_log_sum + 2U * shape.size()));
                PNM_CHECK(trace.transpose_bound_holds);
                PNM_CHECK(trace.butterflies == (total / 2U) * axis_log_sum);
                PNM_CHECK(trace.ring_half_operations == total * axis_log_sum);
                PNM_CHECK(trace.coordinate_half_rounds == total * r * axis_log_sum);
                PNM_CHECK(trace.twiddle_rotations == (total / 2U) * axis_log_sum);
                PNM_CHECK(trace.twiddle_coefficient_moves ==
                          (total * r / 2U) * axis_log_sum);
                PNM_CHECK(trace.interleave_ring_moves == total * axis_log_sum);
                PNM_CHECK_EQ(trace.error_bound.units,
                             pnm::BigUInt(static_cast<std::uint64_t>(axis_log_sum)));
                PNM_CHECK(counters.multiplication_calls == 0U);
                PNM_CHECK(counters.fixed_point_rounds == total * r * axis_log_sum);

                for (const auto& ring_value : actual.values()) {
                    for (const auto& coefficient : ring_value.coefficients()) {
                        PNM_CHECK(coefficient.is_in_closed_unit_disk(backend));
                    }
                }
            }
        }
    }
}

void test_synthetic_tensor_rejects_invalid_shapes() {
    auto expect_invalid_argument = [](auto&& operation) {
        bool rejected = false;
        try {
            operation();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        PNM_CHECK(rejected);
    };

    expect_invalid_argument([] {
        const std::vector<std::size_t> shape;
        const std::vector<pnm::SyntheticRingElement> values;
        (void)pnm::SyntheticTensor(shape, values);
    });

    const auto ring4 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values = {ring4};
        (void)pnm::SyntheticTensor({2U}, values);
    });

    const auto ring8 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {-1, 1}, {1, -1}, {-1, -1}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values = {ring4, ring8};
        (void)pnm::SyntheticTensor({2U}, values);
    });

    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values = {ring4};
        const pnm::SyntheticTensor tensor({1U}, values);
        (void)pnm::synthetic_tensor_fft_normalized(tensor);
    });

    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values(3U, ring4);
        const pnm::SyntheticTensor tensor({3U}, values);
        (void)pnm::synthetic_tensor_fft_normalized(tensor);
    });

    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values(16U, ring4);
        const pnm::SyntheticTensor tensor({16U}, values);
        (void)pnm::synthetic_tensor_fft_normalized(tensor);
    });
}

std::size_t encode_row_major_index(
    const std::vector<std::size_t>& coordinates,
    const std::vector<std::size_t>& shape) {
    PNM_CHECK_EQ(coordinates.size(), shape.size());
    std::size_t index = 0U;
    for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
        PNM_CHECK(coordinates[axis] < shape[axis]);
        index = index * shape[axis] + coordinates[axis];
    }
    return index;
}

std::vector<std::vector<SmallComplex>> direct_synthetic_convolution_numerators(
    const pnm::SyntheticTensor& lhs,
    const pnm::SyntheticTensor& rhs) {
    PNM_CHECK_EQ(lhs.shape(), rhs.shape());
    const std::size_t total = lhs.size();
    const std::size_t r = lhs.ring_dimension();
    std::vector<std::vector<SmallComplex>> output(
        total, std::vector<SmallComplex>(r));

    std::vector<std::vector<std::size_t>> coordinates;
    coordinates.reserve(total);
    for (std::size_t index = 0U; index < total; ++index) {
        coordinates.push_back(decode_row_major_index(index, lhs.shape()));
    }

    for (std::size_t output_index = 0U; output_index < total; ++output_index) {
        for (std::size_t left_index = 0U; left_index < total; ++left_index) {
            std::vector<std::size_t> right_coordinates(lhs.rank(), 0U);
            for (std::size_t axis = 0U; axis < lhs.rank(); ++axis) {
                right_coordinates[axis] =
                    (coordinates[output_index][axis] + lhs.shape()[axis] -
                     coordinates[left_index][axis]) %
                    lhs.shape()[axis];
            }
            const std::size_t right_index =
                encode_row_major_index(right_coordinates, lhs.shape());

            for (std::size_t left_coefficient = 0U; left_coefficient < r;
                 ++left_coefficient) {
                const auto ar = std::stoll(lhs.value(left_index)
                                               .coefficient(left_coefficient)
                                               .real_scaled()
                                               .to_decimal());
                const auto ai = std::stoll(lhs.value(left_index)
                                               .coefficient(left_coefficient)
                                               .imag_scaled()
                                               .to_decimal());
                for (std::size_t right_coefficient = 0U; right_coefficient < r;
                     ++right_coefficient) {
                    const auto br = std::stoll(rhs.value(right_index)
                                                   .coefficient(right_coefficient)
                                                   .real_scaled()
                                                   .to_decimal());
                    const auto bi = std::stoll(rhs.value(right_index)
                                                   .coefficient(right_coefficient)
                                                   .imag_scaled()
                                                   .to_decimal());
                    std::size_t target = left_coefficient + right_coefficient;
                    std::int64_t sign = 1;
                    if (target >= r) {
                        target -= r;
                        sign = -1;
                    }
                    output[output_index][target].real += sign * (ar * br - ai * bi);
                    output[output_index][target].imag += sign * (ar * bi + ai * br);
                }
            }
        }
    }
    return output;
}

void check_synthetic_convolution_error(const pnm::SyntheticTensor& lhs,
                                       const pnm::SyntheticTensor& rhs,
                                       const pnm::SyntheticTensor& actual,
                                       const pnm::SyntheticConvolutionTrace& trace) {
    const auto exact_numerators = direct_synthetic_convolution_numerators(lhs, rhs);
    const std::int64_t precision_scale =
        std::int64_t{1} << static_cast<unsigned>(lhs.precision());
    const std::int64_t denominator =
        precision_scale * static_cast<std::int64_t>(trace.total_transform_size);
    const std::int64_t error_units = std::stoll(trace.output_error.units.to_decimal());
    const std::int64_t bound_numerator = error_units * denominator;
    const std::int64_t bound_squared = bound_numerator * bound_numerator;

    for (std::size_t point = 0U; point < lhs.size(); ++point) {
        for (std::size_t coefficient = 0U; coefficient < lhs.ring_dimension();
             ++coefficient) {
            const auto actual_real = std::stoll(
                actual.value(point).coefficient(coefficient).real_scaled().to_decimal());
            const auto actual_imag = std::stoll(
                actual.value(point).coefficient(coefficient).imag_scaled().to_decimal());
            const std::int64_t real_error =
                actual_real * denominator - exact_numerators[point][coefficient].real;
            const std::int64_t imag_error =
                actual_imag * denominator - exact_numerators[point][coefficient].imag;
            PNM_CHECK(real_error * real_error + imag_error * imag_error <= bound_squared);
        }
    }
}

void test_synthetic_convolution_proposition_3_4() {
    constexpr std::size_t precision = 10U;
    constexpr std::size_t r = 4U;
    pnm::SchoolbookBackend backend;
    std::mt19937_64 rng(0x50524f50335f3443ULL);
    std::uniform_int_distribution<std::int64_t> distribution(-220, 220);

    for (const std::vector<std::size_t>& shape :
         std::vector<std::vector<std::size_t>>{{2U, 2U}, {2U, 4U}}) {
        std::size_t total = 1U;
        std::size_t axis_log_sum = 0U;
        for (const std::size_t extent : shape) {
            total *= extent;
            axis_log_sum += static_cast<std::size_t>(std::countr_zero(extent));
        }
        const std::size_t transform_size = total * r;
        const std::size_t log2_transform =
            static_cast<std::size_t>(std::countr_zero(transform_size));
        const std::size_t expected_output_error =
            6U * total * axis_log_sum + 4U * total + 3U;
        const std::size_t expected_paper_error =
            3U * transform_size * log2_transform + 2U * transform_size + 3U;

        for (int iteration = 0; iteration < 40; ++iteration) {
            std::vector<pnm::SyntheticRingElement> left_values;
            std::vector<pnm::SyntheticRingElement> right_values;
            left_values.reserve(total);
            right_values.reserve(total);
            for (std::size_t point = 0U; point < total; ++point) {
                std::vector<std::pair<std::int64_t, std::int64_t>> left_coefficients;
                std::vector<std::pair<std::int64_t, std::int64_t>> right_coefficients;
                left_coefficients.reserve(r);
                right_coefficients.reserve(r);
                for (std::size_t coefficient = 0U; coefficient < r; ++coefficient) {
                    left_coefficients.emplace_back(distribution(rng), distribution(rng));
                    right_coefficients.emplace_back(distribution(rng), distribution(rng));
                }
                left_values.push_back(
                    make_synthetic_element(precision, left_coefficients));
                right_values.push_back(
                    make_synthetic_element(precision, right_coefficients));
            }
            const pnm::SyntheticTensor lhs(shape, std::move(left_values));
            const pnm::SyntheticTensor rhs(shape, std::move(right_values));

            pnm::CostCounters counters;
            pnm::SyntheticConvolutionTrace trace;
            const auto actual = pnm::synthetic_tensor_convolution_normalized(
                lhs, rhs, backend, &counters, &trace);
            check_synthetic_convolution_error(lhs, rhs, actual, trace);

            PNM_CHECK(trace.tensor_points == total);
            PNM_CHECK(trace.ring_dimension == r);
            PNM_CHECK(trace.total_transform_size == transform_size);
            PNM_CHECK(trace.precision == precision);
            PNM_CHECK(trace.axis_log_sum == axis_log_sum);
            PNM_CHECK(trace.normalization_scale == total);
            PNM_CHECK(trace.pointwise_ring_products == total);
            PNM_CHECK(trace.pointwise_backend_product_budget == 4U * total);
            PNM_CHECK(trace.pointwise_backend_products <= 4U * total);
            PNM_CHECK(trace.pointwise_backend_budget_holds);
            PNM_CHECK(trace.maximum_packed_operand_bits <= 3U * r * precision);
            PNM_CHECK(trace.all_kronecker_operand_bounds_hold);
            PNM_CHECK(trace.scaled_complex_coordinates == total * r);
            PNM_CHECK_EQ(trace.pointwise_error.units,
                         pnm::BigUInt(static_cast<std::uint64_t>(2U * axis_log_sum + 2U)));
            PNM_CHECK_EQ(trace.inverse_error.units,
                         pnm::BigUInt(static_cast<std::uint64_t>(3U * axis_log_sum + 2U)));
            PNM_CHECK_EQ(trace.output_error.units,
                         pnm::BigUInt(static_cast<std::uint64_t>(expected_output_error)));
            PNM_CHECK(trace.output_error.strict);
            PNM_CHECK_EQ(trace.paper_error_bound,
                         pnm::BigUInt(static_cast<std::uint64_t>(expected_paper_error)));
            PNM_CHECK(trace.output_bound_implies_paper_bound);
            PNM_CHECK(trace.pointwise_counters.multiplication_calls <= 4U * total);

            pnm::CostCounters phase_total;
            phase_total += trace.lhs_forward_counters;
            phase_total += trace.rhs_forward_counters;
            phase_total += trace.pointwise_counters;
            phase_total += trace.inverse_counters;
            phase_total += trace.scaling_counters;
            PNM_CHECK(phase_total.multiplication_calls == counters.multiplication_calls);
            PNM_CHECK(phase_total.fixed_point_rounds == counters.fixed_point_rounds);

            for (const auto& ring_value : actual.values()) {
                for (const auto& coefficient : ring_value.coefficients()) {
                    PNM_CHECK(coefficient.is_in_closed_unit_disk(backend));
                }
            }
        }
    }

    const auto zero_ring = make_synthetic_element(
        precision, {{0, 0}, {0, 0}, {0, 0}, {0, 0}});
    const std::vector<pnm::SyntheticRingElement> zero_values(4U, zero_ring);
    const pnm::SyntheticTensor zero_tensor({2U, 2U}, zero_values);
    pnm::SyntheticConvolutionTrace zero_trace;
    const auto zero_output = pnm::synthetic_tensor_convolution_normalized(
        zero_tensor, zero_tensor, backend, nullptr, &zero_trace);
    PNM_CHECK(zero_trace.pointwise_backend_product_budget == 16U);
    PNM_CHECK(zero_trace.pointwise_backend_products == 0U);
    PNM_CHECK(zero_trace.pointwise_backend_budget_holds);
    for (const auto& ring_value : zero_output.values()) {
        for (const auto& coefficient : ring_value.coefficients()) {
            PNM_CHECK(coefficient.real_scaled().is_zero());
            PNM_CHECK(coefficient.imag_scaled().is_zero());
        }
    }
}

void test_synthetic_convolution_rejects_invalid_inputs() {
    auto expect_invalid_argument = [](auto&& operation) {
        bool rejected = false;
        try {
            operation();
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        PNM_CHECK(rejected);
    };

    pnm::SchoolbookBackend backend;
    const auto ring4 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}});
    const auto ring4_p9 = make_synthetic_element(
        9U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}});
    const auto ring8 = make_synthetic_element(
        8U, {{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 1}, {-1, 1}, {1, -1}, {-1, -1}});

    expect_invalid_argument([&] {
        const pnm::SyntheticTensor lhs({2U}, {ring4, ring4});
        const pnm::SyntheticTensor rhs({2U, 2U}, {ring4, ring4, ring4, ring4});
        (void)pnm::synthetic_tensor_convolution_normalized(lhs, rhs, backend);
    });

    expect_invalid_argument([&] {
        const pnm::SyntheticTensor lhs({2U}, {ring4, ring4});
        const pnm::SyntheticTensor rhs({2U}, {ring4_p9, ring4_p9});
        (void)pnm::synthetic_tensor_convolution_normalized(lhs, rhs, backend);
    });

    expect_invalid_argument([&] {
        const pnm::SyntheticTensor lhs({2U}, {ring4, ring4});
        const pnm::SyntheticTensor rhs({2U}, {ring8, ring8});
        (void)pnm::synthetic_tensor_convolution_normalized(lhs, rhs, backend);
    });

    const auto ring4_p2 = make_synthetic_element(
        2U, {{0, 0}, {0, 0}, {0, 0}, {0, 0}});
    expect_invalid_argument([&] {
        const std::vector<pnm::SyntheticRingElement> values(8U, ring4_p2);
        const pnm::SyntheticTensor tensor({8U}, values);
        (void)pnm::synthetic_tensor_convolution_normalized(
            tensor, tensor, backend);
    });
}


void test_section_5_parameter_selection() {
    constexpr std::size_t n_bits = std::size_t{1} << 36U;
    constexpr std::size_t dimension = 2U;
    const auto plan = pnm::select_section_5_parameters(n_bits, dimension);

    PNM_CHECK(plan.n_bits == n_bits);
    PNM_CHECK(plan.dimension == dimension);
    PNM_CHECK(plan.certificate.all_checked);
    PNM_CHECK(plan.certificate.chunk_bits == 36U);
    PNM_CHECK(plan.certificate.precision == 216U);
    PNM_CHECK(plan.certificate.alpha == 7U);
    PNM_CHECK(plan.certificate.gamma == 196U);
    PNM_CHECK(plan.target_points == (std::size_t{1} << 33U));
    PNM_CHECK(plan.ring_dimension == (std::size_t{1} << 17U));
    PNM_CHECK(plan.multiplication_profile.target_shape.size() == dimension);
    PNM_CHECK(plan.multiplication_profile.source_shape.size() == dimension);
    PNM_CHECK(plan.multiplication_profile.target_shape[0] == (std::size_t{1} << 16U));
    PNM_CHECK(plan.multiplication_profile.target_shape[1] == (std::size_t{1} << 17U));
    PNM_CHECK(plan.recursive_operand_bits == 3U * plan.ring_dimension * 216U);
    PNM_CHECK(plan.recursive_operand_bits < n_bits);

    const auto theorem = pnm::verify_section_5_theorem_profile();
    PNM_CHECK(theorem.dimension == pnm::PaperConstants::kBaselineDimension);
    PNM_CHECK(theorem.all_checked);
    PNM_CHECK(theorem.chunk_threshold_holds);
    PNM_CHECK(theorem.alpha_bound_holds);
    PNM_CHECK(theorem.gamma_bound_holds);
    PNM_CHECK(theorem.prime_interval_threshold_holds);
    PNM_CHECK(theorem.prime_count_holds);
    PNM_CHECK(theorem.source_expansion_bound_holds);
    PNM_CHECK(theorem.recurrence_contraction_holds);
    PNM_CHECK(theorem.recursive_operand_smaller);
    PNM_CHECK_EQ(theorem.log2_base_threshold,
                 pnm::PaperConstants::log2_base_case_threshold());
    PNM_CHECK_EQ(theorem.recurrence_numerator, pnm::BigUInt(3456U));
    PNM_CHECK_EQ(theorem.recurrence_denominator, pnm::BigUInt(3457U));
}

void test_paper_constant_certificate() {
    PNM_CHECK_EQ(pnm::PaperConstants::log2_base_case_threshold().to_decimal(),
                 "713739807325663489766475852620783120641");
    const auto contraction = pnm::PaperConstants::normalized_contraction();
    PNM_CHECK(contraction.numerator == 3456U);
    PNM_CHECK(contraction.denominator == 3457U);
    const auto report = pnm::PaperConstants::verify_baseline();
    PNM_CHECK(report.all_checked);
    PNM_CHECK(report.text.find("baseline certificate: PASS") != std::string::npos);
}

using Test = std::pair<std::string_view, std::function<void()>>;

}  // namespace

int main() {
    const std::vector<Test> tests = {
        {"BigUInt parsing/formatting", test_big_uint_parsing_and_formatting},
        {"BigUInt add/subtract/shift", test_big_uint_add_subtract_and_shift},
        {"schoolbook multiplication", test_schoolbook_multiplication},
        {"division", test_division},
        {"Newton division", test_newton_division},
        {"square root", test_square_root},
        {"Newton square root", test_newton_square_root},
        {"signed bigint", test_signed_bigint},
        {"fixed-complex Section 2 primitives", test_fixed_complex_section_2_primitives},
        {"certified power-of-two roots", test_power_of_two_root_tables},
        {"certified real exponentials", test_certified_real_exponentials},
        {"Gaussian resampling Theorem 4.1", test_gaussian_resampling_theorem_4_1},
        {"Gaussian resampling invalid parameters",
         test_gaussian_resampling_rejects_invalid_parameters},
        {"coprime DFT Proposition 5.2", test_coprime_dft_proposition_5_2},
        {"coprime convolution Proposition 5.3",
         test_coprime_convolution_proposition_5_3},
        {"integer multiplication Proposition 5.4",
         test_integer_multiplication_proposition_5_4},
        {"complex convolution Proposition 3.5", test_complex_convolution_proposition_3_5},
        {"complex DFT Theorem 3.1", test_complex_dft_theorem_3_1},
        {"synthetic-ring Kronecker multiplication", test_synthetic_ring_kronecker},
        {"synthetic FFT Lemma 3.2", test_synthetic_fft_lemma_3_2},
        {"synthetic FFT invalid shapes", test_synthetic_fft_rejects_invalid_shapes},
        {"synthetic tensor FFT Proposition 3.3",
         test_synthetic_tensor_fft_proposition_3_3},
        {"synthetic tensor invalid shapes", test_synthetic_tensor_rejects_invalid_shapes},
        {"synthetic convolution Proposition 3.4",
         test_synthetic_convolution_proposition_3_4},
        {"synthetic convolution invalid inputs",
         test_synthetic_convolution_rejects_invalid_inputs},
        {"Section 5 parameter selection", test_section_5_parameter_selection},
        {"paper constant certificate", test_paper_constant_certificate},
    };

    std::size_t failures = 0U;
    for (const auto& [name, test] : tests) {
        try {
            test();
            std::cout << "[PASS] " << name << '\n';
        } catch (const std::exception& error) {
            ++failures;
            std::cerr << "[FAIL] " << name << ": " << error.what() << '\n';
        }
    }

    if (failures != 0U) {
        std::cerr << failures << " test group(s) failed\n";
        return 1;
    }
    std::cout << tests.size() << " test groups passed\n";
    return 0;
}
