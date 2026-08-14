#include "pnm/section5_parameters.hpp"

#include "pnm/paper_constants.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] std::size_t ceil_log2(std::size_t value) {
    if (value == 0U) {
        throw std::invalid_argument("ceil(log2(0)) is undefined");
    }
    return value <= 1U ? 0U : static_cast<std::size_t>(std::bit_width(value - 1U));
}

[[nodiscard]] std::size_t ceil_divide(std::size_t numerator,
                                      std::size_t denominator) {
    if (denominator == 0U) {
        throw std::invalid_argument("division by zero in Section 5 parameters");
    }
    return numerator / denominator + (numerator % denominator == 0U ? 0U : 1U);
}

[[nodiscard]] bool power_leq(std::size_t base,
                             std::size_t exponent,
                             std::size_t limit) {
    std::size_t result = 1U;
    for (std::size_t i = 0U; i < exponent; ++i) {
        if (base != 0U && result > limit / base) {
            return false;
        }
        result *= base;
    }
    return result <= limit;
}

[[nodiscard]] std::size_t power_checked(std::size_t base,
                                        std::size_t exponent,
                                        const char* message) {
    std::size_t result = 1U;
    for (std::size_t i = 0U; i < exponent; ++i) {
        result = checked_multiply(result, base, message);
    }
    return result;
}

[[nodiscard]] std::size_t ceil_fourth_root(std::size_t value) {
    std::size_t low = 0U;
    std::size_t high = 1U;
    while (power_leq(high, 4U, value)) {
        if (high > std::numeric_limits<std::size_t>::max() / 2U) {
            throw std::overflow_error("fourth-root search overflow");
        }
        high *= 2U;
    }
    while (high - low > 1U) {
        const std::size_t middle = low + (high - low) / 2U;
        if (power_leq(middle, 4U, value)) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return power_checked(low, 4U, "fourth-root verification overflow") == value
        ? low
        : high;
}

[[nodiscard]] std::size_t smallest_power_two_for_ratio(
    std::size_t numerator,
    std::size_t denominator) {
    std::size_t value = 1U;
    while (value <= std::numeric_limits<std::size_t>::max() / denominator &&
           value * denominator < numerator) {
        if (value > std::numeric_limits<std::size_t>::max() / 2U) {
            throw std::overflow_error("power-of-two ratio selection overflow");
        }
        value *= 2U;
    }
    if (value > std::numeric_limits<std::size_t>::max() / denominator) {
        throw std::overflow_error("power-of-two ratio comparison overflow");
    }
    return value;
}

[[nodiscard]] std::size_t smallest_power_two_root(
    std::size_t target,
    std::size_t dimension) {
    std::size_t value = 1U;
    while (power_leq(value, dimension, target - 1U)) {
        if (value > std::numeric_limits<std::size_t>::max() / 2U) {
            throw std::overflow_error("power-of-two root selection overflow");
        }
        value *= 2U;
    }
    return value;
}

[[nodiscard]] std::vector<bool> sieve(std::size_t limit) {
    std::vector<bool> prime(limit + 1U, true);
    if (!prime.empty()) {
        prime[0] = false;
    }
    if (prime.size() > 1U) {
        prime[1] = false;
    }
    for (std::size_t candidate = 2U;
         candidate <= limit / candidate;
         ++candidate) {
        if (!prime[candidate]) {
            continue;
        }
        for (std::size_t multiple = candidate * candidate;
             multiple <= limit;
             multiple += candidate) {
            prime[multiple] = false;
        }
    }
    return prime;
}

[[nodiscard]] bool in_prime_interval(std::size_t prime,
                                     std::size_t target,
                                     std::size_t dimension) {
    const std::size_t two_d = checked_multiply(2U, dimension, "2d overflow");
    const std::size_t four_d = checked_multiply(4U, dimension, "4d overflow");
    const bool above_lower =
        checked_multiply(prime, two_d, "prime interval overflow") >
        checked_multiply(two_d - 1U, target, "prime interval overflow");
    const bool below_upper =
        checked_multiply(prime, four_d, "prime interval overflow") <=
        checked_multiply(four_d - 1U, target, "prime interval overflow");
    return above_lower && below_upper;
}

[[nodiscard]] std::vector<std::size_t> select_primes(
    const std::vector<std::size_t>& targets,
    std::size_t dimension,
    std::size_t& examined) {
    const std::size_t limit = *std::max_element(targets.begin(), targets.end());
    const auto prime = sieve(limit);
    std::vector<std::size_t> selected;
    selected.reserve(targets.size());
    for (const std::size_t target : targets) {
        std::size_t choice = 0U;
        for (std::size_t candidate = target; candidate-- > 2U;) {
            ++examined;
            if (prime[candidate] &&
                in_prime_interval(candidate, target, dimension) &&
                std::find(selected.begin(), selected.end(), candidate) == selected.end()) {
                choice = candidate;
                break;
            }
        }
        if (choice == 0U) {
            throw std::runtime_error("prime interval contains too few distinct primes");
        }
        selected.push_back(choice);
    }
    return selected;
}

[[nodiscard]] BigUInt power_big(BigUInt base, std::size_t exponent) {
    BigUInt result(1U);
    while (exponent != 0U) {
        if ((exponent & 1U) != 0U) {
            result = BigUInt::multiply_schoolbook(result, base);
        }
        exponent >>= 1U;
        if (exponent != 0U) {
            base = BigUInt::multiply_schoolbook(base, base);
        }
    }
    return result;
}

[[nodiscard]] BigUInt power_small(std::size_t base, std::size_t exponent) {
    return power_big(BigUInt(static_cast<std::uint64_t>(base)), exponent);
}

}  // namespace

std::string Section5ParameterTrace::summary() const {
    std::ostringstream out;
    out << "n=" << n_bits << ", d=" << dimension << ", b=" << chunk_bits
        << ", p=" << precision << ", alpha=" << alpha
        << ", gamma=" << gamma << ", T=" << target_points
        << ", r=" << ring_dimension << ", S=" << source_points
        << ", primes_examined=" << primes_examined
        << ", certificate=" << (all_checked ? "PASS" : "FAIL");
    return out.str();
}

Section5ParameterPlan select_section_5_parameters(
    std::size_t n_bits,
    std::size_t dimension) {
    if (n_bits < 4U || dimension < 2U) {
        throw std::invalid_argument("Section 5 requires n >= 4 and d >= 2");
    }
    const std::size_t b = ceil_log2(n_bits);
    const std::size_t p = checked_multiply(6U, b, "working precision overflow");
    const std::size_t alpha_argument = checked_multiply(
        checked_multiply(
            checked_multiply(12U, dimension, "alpha argument overflow"),
            dimension,
            "alpha argument overflow"),
        b,
        "alpha argument overflow");
    const std::size_t alpha = ceil_fourth_root(alpha_argument);
    const std::size_t alpha_square = checked_multiply(
        alpha, alpha, "alpha square overflow");
    const std::size_t gamma = checked_multiply(
        checked_multiply(2U, dimension, "gamma overflow"),
        alpha_square,
        "gamma overflow");

    const std::size_t four_n = checked_multiply(4U, n_bits, "4n overflow");
    const std::size_t target_points = smallest_power_two_for_ratio(four_n, b);
    const std::size_t ring_dimension = smallest_power_two_root(
        target_points, dimension);
    const std::size_t log_target = static_cast<std::size_t>(
        std::countr_zero(target_points));
    const std::size_t log_ring = static_cast<std::size_t>(
        std::countr_zero(ring_dimension));
    const std::size_t half_axes = checked_multiply(
        dimension, log_ring, "d log r overflow") - log_target;
    if (half_axes >= dimension || ring_dimension < 4U) {
        throw std::logic_error("Section 5 target factorization failed");
    }
    std::vector<std::size_t> target_shape(
        half_axes, ring_dimension / 2U);
    target_shape.insert(
        target_shape.end(), dimension - half_axes, ring_dimension);
    if (tensor_size_checked(target_shape) != target_points) {
        throw std::logic_error("Section 5 target product does not equal T");
    }

    std::size_t examined = 0U;
    std::vector<std::size_t> source_shape = select_primes(
        target_shape, dimension, examined);
    const std::size_t source_points = tensor_size_checked(source_shape);
    const std::size_t recursive_operand = checked_multiply(
        checked_multiply(3U, ring_dimension, "3r overflow"),
        p,
        "3rp overflow");

    bool prime_intervals = true;
    for (std::size_t axis = 0U; axis < dimension; ++axis) {
        prime_intervals = prime_intervals && in_prime_interval(
            source_shape[axis], target_shape[axis], dimension);
    }
    bool distinct = true;
    for (std::size_t i = 0U; i < source_shape.size(); ++i) {
        for (std::size_t j = i + 1U; j < source_shape.size(); ++j) {
            distinct = distinct && source_shape[i] != source_shape[j];
        }
    }
    const bool target_interval =
        checked_multiply(target_points, b, "Tb overflow") >= four_n &&
        checked_multiply(target_points, b, "Tb overflow") <
            checked_multiply(8U, n_bits, "8n overflow");
    const std::size_t ring_power = power_checked(
        ring_dimension, dimension, "r^d overflow");
    const bool ring_interval = ring_power >= target_points &&
        power_checked(ring_dimension / 2U, dimension, "(r/2)^d overflow") <
            target_points;
    const bool target_factorization = tensor_size_checked(target_shape) == target_points;
    const bool expansion = source_points < target_points &&
        checked_multiply(2U, source_points, "2S overflow") > target_points;
    bool gaussian = alpha >= 2U && alpha_square < p && gamma <= p;
    for (std::size_t axis = 0U; axis < dimension; ++axis) {
        BigUInt alpha_fourth(static_cast<std::uint64_t>(alpha_square));
        alpha_fourth = BigUInt::multiply_schoolbook(alpha_fourth, alpha_fourth);
        BigUInt gap = BigUInt::multiply_schoolbook(
            alpha_fourth,
            BigUInt(static_cast<std::uint64_t>(
                target_shape[axis] - source_shape[axis])));
        BigUInt required = BigUInt::multiply_schoolbook(
            BigUInt(static_cast<std::uint64_t>(p)),
            BigUInt(static_cast<std::uint64_t>(source_shape[axis])));
        gaussian = gaussian && gap > required;
    }
    const std::size_t chunks = ceil_divide(n_bits, b);
    const bool no_wrap = 2U * chunks - 2U < source_points;
    const bool recursive_smaller = recursive_operand < n_bits;
    const bool all = target_interval && ring_interval && target_factorization &&
        prime_intervals && distinct && expansion && gaussian && no_wrap &&
        recursive_smaller;

    Section5ParameterTrace certificate{
        .n_bits = n_bits,
        .dimension = dimension,
        .chunk_bits = b,
        .precision = p,
        .alpha = alpha,
        .gamma = gamma,
        .target_points = target_points,
        .ring_dimension = ring_dimension,
        .half_axes = half_axes,
        .source_points = source_points,
        .sieve_limit = ring_dimension,
        .primes_examined = examined,
        .target_interval_holds = target_interval,
        .ring_interval_holds = ring_interval,
        .target_factorization_holds = target_factorization,
        .prime_intervals_hold = prime_intervals,
        .primes_distinct = distinct,
        .source_expansion_bound_holds = expansion,
        .gaussian_hypotheses_hold = gaussian,
        .no_wrap_bound_holds = no_wrap,
        .recursive_operand_smaller = recursive_smaller,
        .all_checked = all,
    };
    return Section5ParameterPlan{
        .multiplication_profile = IntegerMultiplicationProfile{
            .source_shape = std::move(source_shape),
            .target_shape = std::move(target_shape),
            .alpha = alpha,
            .precision = p,
            .chunk_bits = b,
            .theorem_profile = false,
            .name = "runtime-section-5-parameters",
        },
        .n_bits = n_bits,
        .dimension = dimension,
        .target_points = target_points,
        .ring_dimension = ring_dimension,
        .source_points = source_points,
        .recursive_operand_bits = recursive_operand,
        .certificate = std::move(certificate),
    };
}

std::string Section5TheoremCertificate::summary() const {
    std::ostringstream out;
    out << "d=" << dimension
        << ", log2(n0)=" << log2_base_threshold.to_decimal()
        << ", b0=" << minimum_chunk_bits.to_decimal()
        << ", p0=" << minimum_precision.to_decimal()
        << ", recurrence=" << recurrence_numerator.to_decimal() << "/"
        << recurrence_denominator.to_decimal()
        << ", certificate=" << (all_checked ? "PASS" : "FAIL");
    return out.str();
}

Section5TheoremCertificate verify_section_5_theorem_profile() {
    constexpr std::size_t d = PaperConstants::kBaselineDimension;
    const BigUInt d12 = power_small(d, 12U);
    BigUInt p0 = d12;
    p0.multiply_small(6U);
    const BigUInt d10 = power_small(d, 10U);

    const bool chunk_threshold = d12 > BigUInt(4096U);

    // Exact lower-threshold checks supporting (5.4).  The paper's analytic
    // inequality is monotone for b >= d^12; here we verify its integer endpoint
    // consequences: d^12 <= b and 12^6 d^12 < 2^24 b^(7/4) after clearing the
    // fractional exponents.  At b=d^12 this reduces to a finite integer check.
    BigUInt alpha_lhs = power_small(12U, 6U);
    alpha_lhs = BigUInt::multiply_schoolbook(alpha_lhs, power_small(d, 12U));
    BigUInt alpha_rhs = BigUInt::power_of_two(24U);
    alpha_rhs = BigUInt::multiply_schoolbook(alpha_rhs, power_small(d, 21U));
    const bool alpha_bound = alpha_lhs < alpha_rhs;

    // 8 b^(2/3) < b-13, cubed to eliminate radicals, at b=d^12.
    BigUInt gamma_lhs = BigUInt::multiply_schoolbook(d12, d12);
    gamma_lhs.multiply_small(512U);
    BigUInt b_minus_13 = d12 - BigUInt(13U);
    const BigUInt gamma_rhs = power_big(b_minus_13, 3U);
    const bool gamma_bound = gamma_lhs < gamma_rhs;

    // r/2 > 2^(d^10-1) > e^(8d).  We use e<3<4, hence it is enough that
    // d^10-1 > 16d.
    BigUInt threshold_exponent = d10 - BigUInt(1U);
    BigUInt sixteen_d(static_cast<std::uint64_t>(16U * d));
    const bool prime_threshold = threshold_exponent > sixteen_d;

    // The paper's lower count exceeds d once 2^(d^10) > 16 d^12.
    BigUInt prime_count_rhs = d12;
    prime_count_rhs.multiply_small(16U);
    const bool prime_count = d10 > BigUInt(
        static_cast<std::uint64_t>(prime_count_rhs.bit_length()));

    // 2(2d-1)^d > (2d)^d, i.e. (1-1/(2d))^d > 1/2.
    BigUInt expansion_lhs = power_small(2U * d - 1U, d);
    expansion_lhs.multiply_small(2U);
    const BigUInt expansion_rhs = power_small(2U * d, d);
    const bool expansion = expansion_lhs > expansion_rhs;

    const BigUInt recurrence_numerator(3456U);
    const BigUInt recurrence_denominator(3457U);
    BigUInt contraction_lhs = recurrence_numerator;
    contraction_lhs.multiply_small(5000U);
    BigUInt contraction_rhs = recurrence_denominator;
    contraction_rhs.multiply_small(4999U);
    const bool contraction = contraction_lhs < contraction_rhs;

    // At n0=2^(d^12), 36 n0^(1/d) log2(n0) < n0 becomes
    // 36 d^12 < 2^(d^12-d^11).  Comparing bit lengths proves the inequality.
    const BigUInt d11 = power_small(d, 11U);
    const BigUInt shrink_exponent = d12 - d11;
    BigUInt shrink_lhs = d12;
    shrink_lhs.multiply_small(36U);
    const bool shrink = shrink_exponent > BigUInt(
        static_cast<std::uint64_t>(shrink_lhs.bit_length()));

    const bool all = chunk_threshold && alpha_bound && gamma_bound &&
        prime_threshold && prime_count && expansion && contraction && shrink;
    return Section5TheoremCertificate{
        .dimension = d,
        .log2_base_threshold = d12,
        .minimum_chunk_bits = d12,
        .minimum_precision = std::move(p0),
        .prime_scale_exponent = d10,
        .recurrence_numerator = recurrence_numerator,
        .recurrence_denominator = recurrence_denominator,
        .chunk_threshold_holds = chunk_threshold,
        .alpha_bound_holds = alpha_bound,
        .gamma_bound_holds = gamma_bound,
        .prime_interval_threshold_holds = prime_threshold,
        .prime_count_holds = prime_count,
        .source_expansion_bound_holds = expansion,
        .recurrence_contraction_holds = contraction,
        .recursive_operand_smaller = shrink,
        .all_checked = all,
    };
}

}  // namespace pnm
