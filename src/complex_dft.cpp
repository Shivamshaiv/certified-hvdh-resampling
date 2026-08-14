#include "pnm/complex_dft.hpp"

#include <bit>
#include <limits>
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

void verify_shape(const ComplexTensor& input) {
    if (input.rank() < 2U) {
        throw std::invalid_argument("Theorem 3.1 requires at least two axes");
    }
    const std::size_t r = input.shape().back();
    if (r < 4U || !std::has_single_bit(r)) {
        throw std::invalid_argument("Theorem 3.1 final axis must be power-of-two >= 4");
    }
    for (const std::size_t extent : input.shape()) {
        if (extent < 2U || !std::has_single_bit(extent) || extent > r || r % extent != 0U) {
            throw std::invalid_argument(
                "Theorem 3.1 axes must be power-of-two divisors of the final axis");
        }
    }
    if (BigUInt(static_cast<std::uint64_t>(input.size())) >=
        BigUInt::power_of_two(input.precision())) {
        throw std::invalid_argument("Theorem 3.1 requires T < 2^p");
    }
}

[[nodiscard]] std::size_t add_mod(std::size_t lhs,
                                  std::size_t rhs,
                                  std::size_t modulus) {
    // lhs,rhs < modulus.  Written without an overflowing lhs+rhs.
    return lhs >= modulus - rhs ? lhs - (modulus - rhs) : lhs + rhs;
}

[[nodiscard]] std::size_t multiply_mod(std::size_t lhs,
                                       std::size_t rhs,
                                       std::size_t modulus,
                                       std::size_t& steps) {
    std::size_t result = 0U;
    lhs %= modulus;
    while (rhs != 0U) {
        if ((rhs & 1U) != 0U) {
            result = add_mod(result, lhs, modulus);
        }
        rhs >>= 1U;
        if (rhs != 0U) {
            lhs = add_mod(lhs, lhs, modulus);
        }
        ++steps;
    }
    return result;
}

[[nodiscard]] std::vector<std::size_t> decode_index(
    std::size_t flat,
    const std::vector<std::size_t>& shape) {
    std::vector<std::size_t> coordinates(shape.size());
    for (std::size_t axis = shape.size(); axis-- > 0U;) {
        coordinates[axis] = flat % shape[axis];
        flat /= shape[axis];
    }
    return coordinates;
}

[[nodiscard]] std::size_t chirp_exponent(
    const std::vector<std::size_t>& coordinates,
    const std::vector<std::size_t>& shape,
    std::size_t r,
    std::size_t& modular_steps) {
    const std::size_t modulus = checked_multiply(2U, r, "chirp modulus overflow");
    std::size_t exponent = 0U;
    for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
        const std::size_t square = multiply_mod(
            coordinates[axis], coordinates[axis], modulus, modular_steps);
        const std::size_t term = multiply_mod(
            r / shape[axis], square, modulus, modular_steps);
        exponent = add_mod(exponent, term, modulus);
    }
    return exponent;
}

[[nodiscard]] BigUInt intermediate_bound(std::size_t total_points) {
    const std::size_t log_total = static_cast<std::size_t>(
        std::countr_zero(total_points));
    BigUInt result = BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(total_points)),
        BigUInt(static_cast<std::uint64_t>(log_total)));
    result.multiply_small(3U);
    BigUInt linear(static_cast<std::uint64_t>(total_points));
    linear.multiply_small(2U);
    result += linear;
    result.add_small(25U);
    return result;
}

[[nodiscard]] BigUInt theorem_bound(std::size_t total_points) {
    const std::size_t log_total = static_cast<std::size_t>(
        std::countr_zero(total_points));
    BigUInt result = BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(total_points)),
        BigUInt(static_cast<std::uint64_t>(log_total)));
    result.multiply_small(8U);
    return result;
}

void accumulate(CostCounters* destination,
                const CostCounters& roots,
                const CostCounters& pre,
                const CostCounters& convolution,
                const CostCounters& post) {
    if (destination == nullptr) {
        return;
    }
    *destination += roots;
    *destination += pre;
    *destination += convolution;
    *destination += post;
}

[[nodiscard]] ComplexTensor forward_dft(
    const ComplexTensor& input,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    ComplexDftTrace* trace) {
    verify_shape(input);
    const std::size_t r = input.shape().back();
    const std::size_t root_order = checked_multiply(2U, r, "chirp root order overflow");

    CostCounters root_counters;
    CostCounters pre_counters;
    CostCounters convolution_counters;
    CostCounters post_counters;
    RootTableTrace root_trace;
    const auto roots = power_of_two_root_table(
        root_order,
        input.precision(),
        backend,
        &root_counters,
        &root_trace);

    std::size_t modular_steps = 0U;
    std::vector<FixedComplex> chirp_values;
    chirp_values.reserve(input.size());
    for (std::size_t flat = 0U; flat < input.size(); ++flat) {
        const auto coordinates = decode_index(flat, input.shape());
        const std::size_t exponent = chirp_exponent(
            coordinates, input.shape(), r, modular_steps);
        chirp_values.push_back(roots[exponent]);
    }
    const ComplexTensor chirp(input.shape(), std::move(chirp_values));

    std::vector<FixedComplex> pre_values;
    pre_values.reserve(input.size());
    for (std::size_t index = 0U; index < input.size(); ++index) {
        pre_values.push_back(conjugate(chirp.value(index)).multiply_round(
            input.value(index), backend, &pre_counters));
    }
    const ComplexTensor pre(input.shape(), std::move(pre_values));

    ComplexConvolutionTrace convolution_trace;
    const ComplexTensor convolved = complex_tensor_convolution_normalized(
        chirp,
        pre,
        backend,
        &convolution_counters,
        &convolution_trace);

    std::vector<FixedComplex> output_values;
    output_values.reserve(input.size());
    for (std::size_t index = 0U; index < input.size(); ++index) {
        output_values.push_back(conjugate(chirp.value(index)).multiply_round(
            convolved.value(index), backend, &post_counters));
    }
    ComplexTensor output(input.shape(), std::move(output_values));

    ErrorBound output_error = convolution_trace.output_error;
    output_error.units.add_small(10U);
    output_error.strict = true;
    const BigUInt middle_bound = intermediate_bound(input.size());
    const BigUInt final_bound = theorem_bound(input.size());
    const bool middle_holds = output_error.units <= middle_bound;
    const bool final_holds = output_error.units < final_bound;
    if (!middle_holds || !final_holds) {
        throw std::logic_error("Theorem 3.1 Bluestein error certificate failed");
    }

    const std::size_t recursive_product_budget =
        convolution_trace.recursive_product_budget;
    const std::size_t recursive_products =
        convolution_trace.recursive_products;
    const std::size_t maximum_recursive_operand_bits =
        convolution_trace.maximum_recursive_operand_bits;
    const bool recursive_budget_holds =
        convolution_trace.recursive_budget_holds;
    const bool recursive_operand_bound_holds =
        convolution_trace.recursive_operand_bound_holds;

    accumulate(counters,
               root_counters,
               pre_counters,
               convolution_counters,
               post_counters);

    if (trace != nullptr) {
        *trace = ComplexDftTrace{
            .total_points = input.size(),
            .ring_dimension = r,
            .precision = input.precision(),
            .axis_log_sum = static_cast<std::size_t>(
                std::countr_zero(input.size())),
            .inverse = false,
            .chirp_entries = input.size(),
            .chirp_modular_steps = modular_steps,
            .pre_multiplications = input.size(),
            .post_multiplications = input.size(),
            .roots = std::move(root_trace),
            .convolution = std::move(convolution_trace),
            .root_counters = root_counters,
            .pre_counters = pre_counters,
            .convolution_counters = convolution_counters,
            .post_counters = post_counters,
            .chirp_error = ErrorBound::less_than(2U),
            .pre_error = ErrorBound::less_than(4U),
            .output_error = output_error,
            .bluestein_intermediate_bound = middle_bound,
            .theorem_error_bound = final_bound,
            .intermediate_bound_holds = middle_holds,
            .theorem_error_bound_holds = final_holds,
            .recursive_product_budget = recursive_product_budget,
            .recursive_products = recursive_products,
            .maximum_recursive_operand_bits = maximum_recursive_operand_bits,
            .recursive_budget_holds = recursive_budget_holds,
            .recursive_operand_bound_holds = recursive_operand_bound_holds,
        };
    }
    return output;
}

}  // namespace

std::string ComplexDftTrace::summary() const {
    std::ostringstream out;
    out << "T=" << total_points << ", r=" << ring_dimension
        << ", p=" << precision << ", inverse=" << (inverse ? "yes" : "no")
        << ", chirp_entries=" << chirp_entries
        << ", modular_steps=" << chirp_modular_steps
        << ", recursive_products=" << recursive_products << "/"
        << recursive_product_budget
        << ", output_error=" << output_error.to_string()
        << ", theorem_bound="
        << (theorem_error_bound_holds ? "PASS" : "FAIL");
    return out.str();
}

ComplexTensor complex_dft_normalized(
    const ComplexTensor& input,
    const MultiplicationBackend& backend,
    bool inverse,
    CostCounters* counters,
    ComplexDftTrace* trace) {
    if (!inverse) {
        return forward_dft(input, backend, counters, trace);
    }
    ComplexDftTrace local;
    ComplexTensor output = conjugate(forward_dft(
        conjugate(input), backend, counters, &local));
    local.inverse = true;
    if (trace != nullptr) {
        *trace = std::move(local);
    }
    return output;
}

}  // namespace pnm
