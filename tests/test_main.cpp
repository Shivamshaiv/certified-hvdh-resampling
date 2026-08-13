#include "pnm/big_uint.hpp"
#include "pnm/fixed_complex.hpp"
#include "pnm/multiplier.hpp"
#include "pnm/paper_constants.hpp"
#include "pnm/signed_bigint.hpp"
#include "pnm/synthetic_ring.hpp"

#include <cmath>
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
    const auto doubled = inside.scale_and_project(pnm::BigUInt(2U), backend);
    PNM_CHECK_EQ(doubled.real_scaled().to_decimal(), "128");
    PNM_CHECK_EQ(doubled.imag_scaled().to_decimal(), "0");

    // Exercise the projection branch.  This input is for implementation testing;
    // it is not presented as satisfying Lemma 2.2's mathematical preconditions.
    const pnm::FixedComplex outside(
        precision, pnm::SignedBigInt(200), pnm::SignedBigInt(200));
    const auto projected = outside.scale_and_project(pnm::BigUInt(2U), backend);
    PNM_CHECK(projected.is_in_closed_unit_disk(backend));

    const auto scaling_error =
        pnm::FixedComplex::scaling_error(pnm::BigUInt(3U), pnm::ErrorBound::less_than(5U));
    PNM_CHECK_EQ(scaling_error.units, pnm::BigUInt(33U));
    PNM_CHECK(scaling_error.strict);

    PNM_CHECK_EQ(pnm::FixedComplex::half_add_error().units, pnm::BigUInt(1U));
    PNM_CHECK_EQ(pnm::FixedComplex::product_rounding_error().units, pnm::BigUInt(2U));
    PNM_CHECK(counters.fixed_point_rounds == 2U);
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
        {"square root", test_square_root},
        {"signed bigint", test_signed_bigint},
        {"fixed-complex Section 2 primitives", test_fixed_complex_section_2_primitives},
        {"synthetic-ring Kronecker multiplication", test_synthetic_ring_kronecker},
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
