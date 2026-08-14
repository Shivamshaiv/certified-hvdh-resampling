#include "pnm/real_exp.hpp"

#include "pnm/fast_arithmetic.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* message) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(message);
    }
    return lhs + rhs;
}

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] BigUInt size_as_big(std::size_t value) {
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<std::uint64_t>::max())) {
            throw std::overflow_error("size_t does not fit BigUInt constructor");
        }
    }
    return BigUInt(static_cast<std::uint64_t>(value));
}

void note_bits(std::size_t& maximum, const BigUInt& value) {
    maximum = std::max(maximum, value.bit_length());
}


[[nodiscard]] SignedBigInt multiply_signed_unsigned(
    const SignedBigInt& lhs,
    const BigUInt& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* maximum_bits = nullptr) {
    if (lhs.is_zero() || rhs.is_zero()) {
        return SignedBigInt{};
    }
    BigUInt magnitude = backend.multiply(lhs.magnitude(), rhs, counters);
    if (maximum_bits != nullptr) {
        note_bits(*maximum_bits, magnitude);
    }
    return SignedBigInt(lhs.sign(), std::move(magnitude));
}

[[nodiscard]] BigUInt ceil_div(
    const BigUInt& numerator,
    const BigUInt& denominator,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    auto [quotient, remainder] = div_mod_newton(
        numerator, denominator, backend, counters);
    if (!remainder.is_zero()) {
        quotient.add_small(1U);
    }
    return quotient;
}

struct BinarySplit {
    SignedBigInt p;
    BigUInt q;
    SignedBigInt t;
    std::size_t nodes = 0U;
    std::size_t maximum_bits = 0U;
};

[[nodiscard]] BinarySplit combine(
    BinarySplit left,
    BinarySplit right,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    BinarySplit result;
    result.p = SignedBigInt::multiply(left.p, right.p, backend, counters);
    result.q = backend.multiply(left.q, right.q, counters);
    SignedBigInt first = multiply_signed_unsigned(
        left.t, right.q, backend, counters, &result.maximum_bits);
    SignedBigInt second = SignedBigInt::multiply(
        left.p, right.t, backend, counters);
    result.t = first + second;
    result.nodes = checked_add(
        checked_add(left.nodes, right.nodes, "binary-split node count overflow"),
        1U,
        "binary-split node count overflow");
    result.maximum_bits = std::max({result.maximum_bits,
                                    left.maximum_bits,
                                    right.maximum_bits,
                                    result.p.bit_length(),
                                    result.q.bit_length(),
                                    result.t.bit_length()});
    return result;
}

// Relative hypergeometric sum
//   1 + p(a)/q(a) + p(a)p(a+1)/(q(a)q(a+1)) + ...
// over [a,b).  The returned exact value is T/Q.
template <typename TermBuilder>
[[nodiscard]] BinarySplit binary_split(
    std::size_t a,
    std::size_t b,
    const TermBuilder& term,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    if (a >= b) {
        throw std::invalid_argument("binary-split interval must be nonempty");
    }
    if (b - a == 1U) {
        auto [p, q] = term(a);
        BinarySplit result{
            .p = std::move(p),
            .q = std::move(q),
            .t = SignedBigInt(1, BigUInt{}),
            .nodes = 1U,
            .maximum_bits = 0U,
        };
        // The one-term relative sum is exactly 1, hence T=Q.
        result.t = SignedBigInt(1, result.q);
        result.maximum_bits = std::max(result.p.bit_length(), result.q.bit_length());
        return result;
    }
    const std::size_t middle = a + (b - a) / 2U;
    return combine(binary_split(a, middle, term, backend, counters),
                   binary_split(middle, b, term, backend, counters),
                   backend,
                   counters);
}

[[nodiscard]] std::pair<BigUInt, BigUInt> positive_rational_to_dyadic(
    const SignedBigInt& numerator,
    const BigUInt& denominator,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    if (numerator.sign() <= 0 || denominator.is_zero()) {
        throw std::logic_error("expected a positive rational interval endpoint");
    }
    BigUInt scaled = numerator.magnitude().shifted_left(precision);
    auto [floor_value, remainder] = div_mod_newton(
        scaled, denominator, backend, counters);
    BigUInt ceil_value = floor_value;
    if (!remainder.is_zero()) {
        ceil_value.add_small(1U);
    }
    return {std::move(floor_value), std::move(ceil_value)};
}

[[nodiscard]] std::size_t arctan_term_count(
    std::uint32_t reciprocal,
    std::size_t precision) {
    const std::uint32_t square = reciprocal * reciprocal;
    BigUInt denominator(reciprocal);
    const BigUInt threshold = BigUInt::power_of_two(
        checked_add(precision, 4U, "arctan precision overflow"));
    std::size_t terms = 0U;
    while (denominator <= threshold) {
        denominator.multiply_small(square);
        ++terms;
    }
    // denominator now corresponds to q^(2*terms+1), so terms terms make the
    // first omitted term smaller than 2^-(precision+4), even before the
    // additional factor 2*terms+1.
    return std::max<std::size_t>(terms, 1U);
}

[[nodiscard]] DyadicInterval arctan_reciprocal_interval(
    std::uint32_t reciprocal,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t& terms,
    std::size_t& nodes,
    std::size_t& maximum_bits,
    bool& remainder_bound_holds) {
    if (reciprocal < 2U) {
        throw std::invalid_argument("arctan reciprocal must be at least two");
    }
    terms = arctan_term_count(reciprocal, precision);
    const std::uint64_t reciprocal_square =
        static_cast<std::uint64_t>(reciprocal) * reciprocal;
    const auto builder = [reciprocal_square](std::size_t n) {
        if (n > (std::numeric_limits<std::uint64_t>::max() - 3U) / 2U) {
            throw std::overflow_error("arctan term index overflow");
        }
        const std::uint64_t odd = 2U * static_cast<std::uint64_t>(n) + 1U;
        const std::uint64_t next_odd = odd + 2U;
        BigUInt q(next_odd);
        if (reciprocal_square > std::numeric_limits<std::uint32_t>::max()) {
            q = BigUInt::multiply_schoolbook(q, BigUInt(reciprocal_square));
        } else {
            q.multiply_small(static_cast<std::uint32_t>(reciprocal_square));
        }
        return std::pair<SignedBigInt, BigUInt>{
            SignedBigInt(-1, BigUInt(odd)), std::move(q)};
    };
    BinarySplit split = binary_split(
        0U, terms, builder, backend, counters);
    nodes = split.nodes;
    maximum_bits = split.maximum_bits;
    BigUInt denominator = split.q;
    denominator.multiply_small(reciprocal);
    auto [lower, upper] = positive_rational_to_dyadic(
        split.t, denominator, precision, backend, counters);

    // The alternating-series remainder has the sign of term `terms` and is
    // smaller than one output ULP by construction.
    if ((terms & 1U) == 0U) {
        upper.add_small(1U);
    } else {
        if (!lower.is_zero()) {
            lower -= BigUInt(1U);
        }
    }
    remainder_bound_holds = true;
    return DyadicInterval{
        .precision = precision,
        .lower = std::move(lower),
        .upper = std::move(upper),
    };
}

[[nodiscard]] DyadicInterval multiply_intervals(
    const DyadicInterval& lhs,
    const DyadicInterval& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* maximum_bits = nullptr) {
    if (lhs.precision != rhs.precision || !lhs.valid() || !rhs.valid()) {
        throw std::invalid_argument("invalid dyadic interval multiplication");
    }
    BigUInt lower_product = backend.multiply(lhs.lower, rhs.lower, counters);
    BigUInt upper_product = backend.multiply(lhs.upper, rhs.upper, counters);
    if (maximum_bits != nullptr) {
        note_bits(*maximum_bits, lower_product);
        note_bits(*maximum_bits, upper_product);
    }
    BigUInt lower = lower_product.shifted_right(lhs.precision);
    BigUInt upper = upper_product.shifted_right(lhs.precision);
    if (upper_product.any_bits_from(0U) &&
        !upper_product.extract_bits(0U, lhs.precision).is_zero()) {
        upper.add_small(1U);
    }
    return DyadicInterval{
        .precision = lhs.precision,
        .lower = std::move(lower),
        .upper = std::move(upper),
    };
}

[[nodiscard]] DyadicInterval rational_argument_interval(
    const DyadicInterval& pi,
    const BigUInt& j,
    const BigUInt& k,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* maximum_bits) {
    if (k.is_zero()) {
        throw std::invalid_argument("real exponential denominator must be positive");
    }
    if (j.is_zero()) {
        return DyadicInterval{
            .precision = pi.precision,
            .lower = BigUInt{},
            .upper = BigUInt{},
        };
    }
    BigUInt lower_product = backend.multiply(pi.lower, j, counters);
    BigUInt upper_product = backend.multiply(pi.upper, j, counters);
    if (maximum_bits != nullptr) {
        note_bits(*maximum_bits, lower_product);
        note_bits(*maximum_bits, upper_product);
    }
    BigUInt lower = div_mod_newton(
        lower_product, k, backend, counters).first;
    BigUInt upper = ceil_div(
        upper_product, k, backend, counters);
    return DyadicInterval{
        .precision = pi.precision,
        .lower = std::move(lower),
        .upper = std::move(upper),
    };
}

[[nodiscard]] std::size_t range_reduction_count(
    const BigUInt& upper,
    std::size_t precision) {
    std::size_t squarings = 0U;
    for (;;) {
        if (precision + squarings < 3U) {
            throw std::overflow_error("range-reduction precision underflow");
        }
        const std::size_t threshold_bit = precision + squarings - 3U;
        if (upper <= BigUInt::power_of_two(threshold_bit)) {
            return squarings;
        }
        squarings = checked_add(
            squarings, 1U, "range-reduction count overflow");
    }
}

[[nodiscard]] DyadicInterval taylor_exp_negative_chunk(
    const BigUInt& chunk,
    std::size_t denominator_bits,
    std::size_t leading_zero_bits,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    RealExpTrace& trace) {
    if (chunk.is_zero()) {
        const BigUInt one = BigUInt::power_of_two(precision);
        return DyadicInterval{precision, one, one};
    }
    if (leading_zero_bits < 2U) {
        throw std::logic_error("bit-burst chunk is too large for alternating Taylor");
    }
    const std::size_t target = checked_add(
        precision, 4U, "Taylor target precision overflow");
    std::size_t terms = target / leading_zero_bits;
    if (target % leading_zero_bits != 0U) {
        ++terms;
    }
    terms = checked_add(terms, 1U, "Taylor term count overflow");
    const auto builder = [&chunk, denominator_bits](std::size_t n) {
        BigUInt q = BigUInt::power_of_two(denominator_bits);
        q = BigUInt::multiply_schoolbook(q, size_as_big(n + 1U));
        return std::pair<SignedBigInt, BigUInt>{
            SignedBigInt(-1, chunk), std::move(q)};
    };
    BinarySplit split = binary_split(
        0U, terms, builder, backend, counters);
    trace.taylor_terms = checked_add(
        trace.taylor_terms, terms, "Taylor term trace overflow");
    trace.product_tree_nodes = checked_add(
        trace.product_tree_nodes, split.nodes, "product-tree trace overflow");
    trace.maximum_integer_bits = std::max(
        trace.maximum_integer_bits, split.maximum_bits);

    auto [lower, upper] = positive_rational_to_dyadic(
        split.t, split.q, precision, backend, counters);
    if ((terms & 1U) == 0U) {
        upper.add_small(1U);
    } else if (!lower.is_zero()) {
        lower -= BigUInt(1U);
    }
    return DyadicInterval{precision, std::move(lower), std::move(upper)};
}

[[nodiscard]] DyadicInterval bit_burst_exp_negative_exact(
    const BigUInt& numerator,
    std::size_t denominator_bits,
    std::size_t output_precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    RealExpTrace& trace) {
    const BigUInt one = BigUInt::power_of_two(output_precision);
    if (numerator.is_zero()) {
        return DyadicInterval{output_precision, one, one};
    }
    if (numerator.bit_length() + 2U > denominator_bits) {
        throw std::invalid_argument("bit-burst input must have magnitude at most one quarter");
    }

    DyadicInterval product{output_precision, one, one};
    std::size_t start = denominator_bits - numerator.bit_length();
    while (start < denominator_bits) {
        const std::size_t doubled = start > denominator_bits / 2U
                                        ? denominator_bits
                                        : 2U * start;
        const std::size_t end = std::max(start + 1U, doubled);
        const std::size_t bounded_end = std::min(end, denominator_bits);
        const std::size_t width = bounded_end - start;
        const std::size_t offset = denominator_bits - bounded_end;
        BigUInt chunk = numerator.extract_bits(offset, width);
        if (!chunk.is_zero()) {
            DyadicInterval factor = taylor_exp_negative_chunk(
                chunk,
                bounded_end,
                start,
                output_precision,
                backend,
                counters,
                trace);
            product = multiply_intervals(
                product,
                factor,
                backend,
                counters,
                &trace.maximum_integer_bits);
            ++trace.bit_burst_chunks;
        }
        start = bounded_end;
    }
    return product;
}

[[nodiscard]] DyadicInterval exp_negative_argument_interval(
    const DyadicInterval& argument,
    std::size_t output_precision,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    RealExpTrace& trace) {
    if (!argument.valid()) {
        throw std::invalid_argument("invalid exponential argument interval");
    }
    const std::size_t squarings = range_reduction_count(
        argument.upper, argument.precision);
    trace.range_reduction_squarings = squarings;
    const std::size_t reduced_denominator_bits = checked_add(
        argument.precision, squarings, "reduced denominator overflow");

    // exp(-x) is decreasing: the upper argument gives the lower endpoint.
    DyadicInterval lower_eval = bit_burst_exp_negative_exact(
        argument.upper,
        reduced_denominator_bits,
        output_precision,
        backend,
        counters,
        trace);
    DyadicInterval upper_eval = bit_burst_exp_negative_exact(
        argument.lower,
        reduced_denominator_bits,
        output_precision,
        backend,
        counters,
        trace);
    DyadicInterval result{
        output_precision,
        std::move(lower_eval.lower),
        std::move(upper_eval.upper)};
    for (std::size_t index = 0U; index < squarings; ++index) {
        result = multiply_intervals(
            result,
            result,
            backend,
            counters,
            &trace.maximum_integer_bits);
    }
    if (!result.valid()) {
        throw std::logic_error("negative exponential interval inverted");
    }
    return result;
}

[[nodiscard]] BigUInt midpoint(const BigUInt& lower, const BigUInt& upper) {
    BigUInt sum = lower + upper;
    sum >>= 1U;
    return sum;
}

[[nodiscard]] std::pair<BigUInt, BigUInt> choose_target_value(
    const DyadicInterval& interval,
    std::size_t target_precision,
    bool clamp_unit) {
    if (interval.precision < target_precision || !interval.valid()) {
        throw std::invalid_argument("invalid target interval reduction");
    }
    const std::size_t guard = interval.precision - target_precision;
    BigUInt candidate = midpoint(interval.lower, interval.upper).shifted_right(guard);
    const BigUInt target_one = BigUInt::power_of_two(target_precision);
    if (clamp_unit && candidate > target_one) {
        candidate = target_one;
    }
    BigUInt candidate_work = candidate.shifted_left(guard);
    BigUInt left_error = candidate_work >= interval.lower
                             ? candidate_work - interval.lower
                             : interval.lower - candidate_work;
    BigUInt right_error = candidate_work >= interval.upper
                              ? candidate_work - interval.upper
                              : interval.upper - candidate_work;
    BigUInt maximum_error = std::max(std::move(left_error), std::move(right_error));
    return {std::move(candidate), std::move(maximum_error)};
}

[[nodiscard]] DyadicInterval reciprocal_scaled_interval(
    const DyadicInterval& negative,
    std::size_t sigma,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    std::size_t* maximum_bits) {
    if (!negative.valid() || negative.lower.is_zero()) {
        throw std::invalid_argument("cannot invert an interval containing zero");
    }
    const std::size_t twice_precision = checked_multiply(
        2U, negative.precision, "reciprocal precision overflow");
    if (sigma > twice_precision) {
        throw std::invalid_argument("scaled reciprocal exponent exceeds precision envelope");
    }
    BigUInt numerator = BigUInt::power_of_two(twice_precision - sigma);
    BigUInt lower = div_mod_newton(
        numerator, negative.upper, backend, counters).first;
    BigUInt upper = ceil_div(
        numerator, negative.lower, backend, counters);
    if (maximum_bits != nullptr) {
        note_bits(*maximum_bits, numerator);
        note_bits(*maximum_bits, lower);
        note_bits(*maximum_bits, upper);
    }
    return DyadicInterval{
        .precision = negative.precision,
        .lower = std::move(lower),
        .upper = std::move(upper),
    };
}

}  // namespace

std::string PiIntervalTrace::summary() const {
    std::ostringstream out;
    out << "p=" << precision
        << ", terms=(" << arctan_five_terms << "," << arctan_239_terms << ")"
        << ", tree_nodes=" << product_tree_nodes
        << ", max_bits=" << maximum_integer_bits
        << ", width=" << interval_width_units.to_decimal()
        << ", remainder=" << (remainder_bounds_hold ? "PASS" : "FAIL")
        << ", positive=" << (machin_interval_positive ? "PASS" : "FAIL");
    return out.str();
}

std::string RealExpTrace::summary() const {
    std::ostringstream out;
    out << "p=" << precision << ", work_p=" << work_precision
        << ", arg_p=" << argument_precision
        << ", guard=" << guard_bits
        << ", attempts=" << guard_attempts
        << ", squarings=" << range_reduction_squarings
        << ", chunks=" << bit_burst_chunks
        << ", Taylor_terms=" << taylor_terms
        << ", tree_nodes=" << product_tree_nodes
        << ", max_bits=" << maximum_integer_bits
        << ", positive=" << (positive_scaled ? "yes" : "no")
        << ", zero=" << (zero_shortcut ? "yes" : "no")
        << ", interval=" << (interval_certificate_holds ? "PASS" : "FAIL")
        << ", unit_disk=" << (unit_disk_holds ? "PASS" : "FAIL")
        << ", width=" << final_interval_width_work_units.to_decimal()
        << ", max_error=" << maximum_error_work_units.to_decimal();
    return out.str();
}

DyadicInterval CertifiedRealExponential::pi_interval(
    std::size_t precision,
    PiIntervalTrace* trace,
    bool* cache_hit) {
    if (precision < 16U) {
        throw std::invalid_argument("pi interval precision must be at least 16 bits");
    }
    const auto found = pi_cache_.find(precision);
    if (found != pi_cache_.end()) {
        if (trace != nullptr) {
            *trace = found->second.second;
        }
        if (cache_hit != nullptr) {
            *cache_hit = true;
        }
        return found->second.first;
    }

    PiIntervalTrace local;
    local.precision = precision;
    bool five_remainder = false;
    bool two39_remainder = false;
    std::size_t five_nodes = 0U;
    std::size_t two39_nodes = 0U;
    std::size_t five_bits = 0U;
    std::size_t two39_bits = 0U;
    DyadicInterval five = arctan_reciprocal_interval(
        5U,
        precision,
        backend_,
        counters_,
        local.arctan_five_terms,
        five_nodes,
        five_bits,
        five_remainder);
    DyadicInterval two39 = arctan_reciprocal_interval(
        239U,
        precision,
        backend_,
        counters_,
        local.arctan_239_terms,
        two39_nodes,
        two39_bits,
        two39_remainder);

    BigUInt lower = five.lower.shifted_left(4U);
    BigUInt subtract_upper = two39.upper.shifted_left(2U);
    if (lower <= subtract_upper) {
        throw std::logic_error("Machin lower endpoint is not positive");
    }
    lower -= subtract_upper;
    BigUInt upper = five.upper.shifted_left(4U);
    BigUInt subtract_lower = two39.lower.shifted_left(2U);
    upper -= subtract_lower;

    local.product_tree_nodes = checked_add(
        five_nodes, two39_nodes, "pi tree-node count overflow");
    local.maximum_integer_bits = std::max(five_bits, two39_bits);
    local.interval_width_units = upper - lower;
    local.remainder_bounds_hold = five_remainder && two39_remainder;
    local.machin_interval_positive = !lower.is_zero() && lower < upper;
    if (!local.remainder_bounds_hold || !local.machin_interval_positive) {
        throw std::logic_error("pi interval certificate failed: " + local.summary());
    }

    DyadicInterval result{precision, std::move(lower), std::move(upper)};
    pi_cache_.emplace(precision, std::make_pair(result, local));
    if (trace != nullptr) {
        *trace = local;
    }
    if (cache_hit != nullptr) {
        *cache_hit = false;
    }
    return result;
}

DyadicInterval CertifiedRealExponential::negative_interval(
    const BigUInt& j,
    const BigUInt& k,
    std::size_t output_precision,
    RealExpTrace& trace) {
    const std::size_t argument_precision = trace.argument_precision;
    DyadicInterval pi = pi_interval(
        argument_precision, &trace.pi, &trace.pi_cache_hit);
    trace.product_tree_nodes = checked_add(
        trace.product_tree_nodes,
        trace.pi.product_tree_nodes,
        "real-exp tree-node trace overflow");
    trace.maximum_integer_bits = std::max(
        trace.maximum_integer_bits, trace.pi.maximum_integer_bits);
    DyadicInterval argument = rational_argument_interval(
        pi, j, k, backend_, counters_, &trace.maximum_integer_bits);
    return exp_negative_argument_interval(
        argument,
        output_precision,
        backend_,
        counters_,
        trace);
}

FixedComplex CertifiedRealExponential::negative_pi_ratio(
    const BigUInt& j,
    const BigUInt& k,
    std::size_t precision,
    RealExpTrace* trace) {
    if (k <= BigUInt(1U)) {
        throw std::invalid_argument("Lemma 2.13 requires k > 1");
    }
    if (precision < 16U) {
        throw std::invalid_argument("real exponential precision must be at least 16 bits");
    }
    if (j.is_zero()) {
        RealExpTrace local;
        local.precision = precision;
        local.work_precision = precision;
        local.argument_precision = precision;
        local.interval_certificate_holds = true;
        local.unit_disk_holds = true;
        local.final_interval_width_work_units = BigUInt{};
        local.maximum_error_work_units = BigUInt{};
        if (trace != nullptr) {
            *trace = local;
        }
        return FixedComplex(
            precision,
            SignedBigInt(1, BigUInt::power_of_two(precision)),
            SignedBigInt{});
    }

    BigUInt threshold = backend_.multiply(k, size_as_big(precision), counters_);
    if (j > threshold) {
        RealExpTrace local;
        local.precision = precision;
        local.work_precision = precision;
        local.argument_precision = precision;
        local.zero_shortcut = true;
        local.interval_certificate_holds = true;
        local.unit_disk_holds = true;
        local.final_interval_width_work_units = BigUInt(1U);
        local.maximum_error_work_units = BigUInt(1U);
        if (trace != nullptr) {
            *trace = local;
        }
        return FixedComplex(precision, SignedBigInt{}, SignedBigInt{});
    }

    std::size_t guard = checked_add(
        std::bit_width(precision), 18U, "real exponential guard overflow");
    for (std::size_t attempt = 1U; attempt <= 8U; ++attempt) {
        RealExpTrace local;
        local.precision = precision;
        local.guard_bits = guard;
        local.guard_attempts = attempt;
        local.work_precision = checked_add(
            precision, guard, "real exponential work precision overflow");
        local.argument_precision = checked_add(
            local.work_precision, guard, "real exponential argument precision overflow");
        DyadicInterval interval = negative_interval(
            j, k, local.work_precision, local);
        local.final_interval_width_work_units = interval.width_units();
        auto [candidate, maximum_error] = choose_target_value(
            interval, precision, true);
        local.maximum_error_work_units = maximum_error;
        const BigUInt error_threshold = BigUInt::power_of_two(
            checked_add(guard, 1U, "real exponential error threshold overflow"));
        local.interval_certificate_holds = maximum_error < error_threshold;
        local.unit_disk_holds = candidate <= BigUInt::power_of_two(precision);
        if (local.interval_certificate_holds && local.unit_disk_holds) {
            if (trace != nullptr) {
                *trace = local;
            }
            return FixedComplex(
                precision,
                SignedBigInt(1, std::move(candidate)),
                SignedBigInt{});
        }
        guard = checked_add(guard, 16U, "real exponential guard overflow");
    }
    throw std::logic_error("failed to certify negative real exponential");
}

FixedComplex CertifiedRealExponential::positive_pi_ratio_scaled(
    const BigUInt& j,
    const BigUInt& k,
    std::size_t sigma,
    std::size_t precision,
    RealExpTrace* trace) {
    if (k <= BigUInt(1U)) {
        throw std::invalid_argument("Lemma 2.14 requires k > 1");
    }
    if (sigma == 0U || sigma > 2U * precision) {
        throw std::invalid_argument("Lemma 2.14 requires 0 < sigma <= 2p");
    }
    if (precision < 16U) {
        throw std::invalid_argument("real exponential precision must be at least 16 bits");
    }

    std::size_t guard = checked_add(
        std::bit_width(precision), 20U, "positive exponential guard overflow");
    for (std::size_t attempt = 1U; attempt <= 8U; ++attempt) {
        RealExpTrace local;
        local.precision = precision;
        local.positive_scaled = true;
        local.guard_bits = guard;
        local.guard_attempts = attempt;
        local.work_precision = checked_add(
            precision, guard, "positive exponential work precision overflow");
        local.argument_precision = checked_add(
            local.work_precision, guard, "positive exponential argument precision overflow");
        DyadicInterval negative = negative_interval(
            j, k, local.work_precision, local);
        DyadicInterval interval = reciprocal_scaled_interval(
            negative,
            sigma,
            backend_,
            counters_,
            &local.maximum_integer_bits);
        local.final_interval_width_work_units = interval.width_units();
        auto [candidate, maximum_error] = choose_target_value(
            interval, precision, true);
        local.maximum_error_work_units = maximum_error;
        const BigUInt error_threshold = BigUInt::power_of_two(
            checked_add(guard, 1U, "positive exponential error threshold overflow"));
        local.interval_certificate_holds = maximum_error < error_threshold;
        local.unit_disk_holds = candidate <= BigUInt::power_of_two(precision);
        if (local.interval_certificate_holds && local.unit_disk_holds) {
            if (trace != nullptr) {
                *trace = local;
            }
            return FixedComplex(
                precision,
                SignedBigInt(1, std::move(candidate)),
                SignedBigInt{});
        }
        guard = checked_add(guard, 16U, "positive exponential guard overflow");
    }
    throw std::logic_error("failed to certify positive scaled real exponential");
}

}  // namespace pnm
