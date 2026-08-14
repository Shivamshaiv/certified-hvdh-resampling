#include "pnm/complex_convolution.hpp"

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

void verify_inputs(const ComplexTensor& lhs, const ComplexTensor& rhs) {
    if (lhs.shape() != rhs.shape()) {
        throw std::invalid_argument("complex convolution tensor shapes do not match");
    }
    if (lhs.precision() != rhs.precision()) {
        throw std::invalid_argument("complex convolution precisions do not match");
    }
    if (lhs.rank() < 2U) {
        throw std::invalid_argument("Proposition 3.5 requires at least two axes");
    }
    const std::size_t r = lhs.shape().back();
    if (r < 4U || !std::has_single_bit(r)) {
        throw std::invalid_argument("final complex convolution axis must be power-of-two >= 4");
    }
    for (const std::size_t extent : lhs.shape()) {
        if (extent < 2U || !std::has_single_bit(extent) || extent > r || r % extent != 0U) {
            throw std::invalid_argument(
                "complex convolution axes must be power-of-two divisors of the final axis");
        }
    }
    if (!std::has_single_bit(lhs.size())) {
        throw std::logic_error("complex convolution size must be a power of two");
    }
    if (BigUInt(static_cast<std::uint64_t>(lhs.size())) >
        BigUInt::power_of_two(lhs.precision())) {
        throw std::invalid_argument("complex convolution requires T <= 2^p");
    }
}

[[nodiscard]] SyntheticTensor twist_to_synthetic(
    const ComplexTensor& input,
    const std::vector<FixedComplex>& roots,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    const std::size_t r = input.shape().back();
    const std::size_t prefix_points = input.size() / r;
    std::vector<std::size_t> prefix_shape(input.shape().begin(), input.shape().end() - 1);
    std::vector<SyntheticRingElement> values;
    values.reserve(prefix_points);
    for (std::size_t prefix = 0U; prefix < prefix_points; ++prefix) {
        std::vector<FixedComplex> coefficients;
        coefficients.reserve(r);
        const std::size_t base = checked_multiply(prefix, r, "twist offset overflow");
        for (std::size_t exponent = 0U; exponent < r; ++exponent) {
            coefficients.push_back(input.value(base + exponent).multiply_round(
                roots[exponent], backend, counters));
        }
        values.emplace_back(input.precision(), std::move(coefficients));
    }
    return SyntheticTensor(std::move(prefix_shape), std::move(values));
}

[[nodiscard]] ComplexTensor untwist_from_synthetic(
    const SyntheticTensor& input,
    const std::vector<std::size_t>& output_shape,
    const std::vector<FixedComplex>& roots,
    const MultiplicationBackend& backend,
    CostCounters* counters) {
    const std::size_t r = output_shape.back();
    std::vector<FixedComplex> values;
    values.reserve(checked_multiply(input.size(), r, "inverse twist size overflow"));
    for (const auto& ring : input.values()) {
        for (std::size_t exponent = 0U; exponent < r; ++exponent) {
            values.push_back(ring.coefficient(exponent).multiply_round(
                conjugate(roots[exponent]), backend, counters));
        }
    }
    return ComplexTensor(output_shape, std::move(values));
}

[[nodiscard]] BigUInt proposition_bound(std::size_t total_points) {
    const std::size_t log_total = static_cast<std::size_t>(
        std::countr_zero(total_points));
    BigUInt result = BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(total_points)),
        BigUInt(static_cast<std::uint64_t>(log_total)));
    result.multiply_small(3U);
    BigUInt linear(static_cast<std::uint64_t>(total_points));
    linear.multiply_small(2U);
    result += linear;
    result.add_small(15U);
    return result;
}

void accumulate(CostCounters* destination,
                const CostCounters& roots,
                const CostCounters& lhs_twist,
                const CostCounters& rhs_twist,
                const CostCounters& synthetic,
                const CostCounters& inverse_twist) {
    if (destination == nullptr) {
        return;
    }
    *destination += roots;
    *destination += lhs_twist;
    *destination += rhs_twist;
    *destination += synthetic;
    *destination += inverse_twist;
}

}  // namespace

std::string ComplexConvolutionTrace::summary() const {
    std::ostringstream out;
    out << "T=" << total_points << ", r=" << ring_dimension
        << ", p=" << precision << ", log2(T)=" << axis_log_sum
        << ", root_products=" << root_multiplications
        << ", inverse_root_products=" << inverse_root_multiplications
        << ", recursive_products=" << recursive_products << "/"
        << recursive_product_budget
        << ", max_recursive_bits=" << maximum_recursive_operand_bits
        << ", output_error=" << output_error.to_string()
        << ", paper_bound="
        << (output_bound_implies_paper_bound ? "PASS" : "FAIL");
    return out.str();
}

ComplexTensor complex_tensor_convolution_normalized(
    const ComplexTensor& lhs,
    const ComplexTensor& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    ComplexConvolutionTrace* trace) {
    verify_inputs(lhs, rhs);
    const std::size_t r = lhs.shape().back();
    const std::size_t prefix_points = lhs.size() / r;

    CostCounters root_counters;
    CostCounters lhs_twist_counters;
    CostCounters rhs_twist_counters;
    CostCounters synthetic_counters;
    CostCounters inverse_twist_counters;
    RootTableTrace root_trace;
    const std::vector<FixedComplex> roots = power_of_two_root_table(
        checked_multiply(2U, r, "2r root order overflow"),
        lhs.precision(),
        backend,
        &root_counters,
        &root_trace);

    const SyntheticTensor lhs_synthetic = twist_to_synthetic(
        lhs, roots, backend, &lhs_twist_counters);
    const SyntheticTensor rhs_synthetic = twist_to_synthetic(
        rhs, roots, backend, &rhs_twist_counters);
    SyntheticConvolutionTrace synthetic_trace;
    const SyntheticTensor product = synthetic_tensor_convolution_normalized(
        lhs_synthetic,
        rhs_synthetic,
        backend,
        &synthetic_counters,
        &synthetic_trace);
    ComplexTensor output = untwist_from_synthetic(
        product, lhs.shape(), roots, backend, &inverse_twist_counters);

    ErrorBound output_error = synthetic_trace.output_error;
    output_error.units.add_small(12U);
    output_error.strict = true;
    const BigUInt paper_bound = proposition_bound(lhs.size());
    const bool paper_bound_holds = output_error.units <= paper_bound;
    if (!paper_bound_holds) {
        throw std::logic_error("Proposition 3.5 error certificate failed");
    }

    const std::size_t recursive_budget = checked_multiply(
        4U, prefix_points, "recursive product budget overflow");
    const std::size_t recursive_products =
        synthetic_trace.pointwise_backend_products;
    const std::size_t maximum_recursive_operand_bits =
        synthetic_trace.maximum_packed_operand_bits;
    const std::size_t recursive_operand_limit = checked_multiply(
        checked_multiply(3U, r, "3r overflow"),
        lhs.precision(),
        "3rp overflow");
    const bool recursive_budget_holds =
        synthetic_trace.pointwise_backend_budget_holds &&
        recursive_products <= recursive_budget;
    const bool recursive_operand_holds =
        synthetic_trace.all_kronecker_operand_bounds_hold &&
        maximum_recursive_operand_bits <= recursive_operand_limit;
    if (!recursive_budget_holds || !recursive_operand_holds) {
        throw std::logic_error("Proposition 3.5 recursive-product certificate failed");
    }

    accumulate(counters,
               root_counters,
               lhs_twist_counters,
               rhs_twist_counters,
               synthetic_counters,
               inverse_twist_counters);

    if (trace != nullptr) {
        *trace = ComplexConvolutionTrace{
            .total_points = lhs.size(),
            .ring_dimension = r,
            .prefix_points = prefix_points,
            .precision = lhs.precision(),
            .axis_log_sum = static_cast<std::size_t>(std::countr_zero(lhs.size())),
            .root_multiplications = checked_multiply(
                2U, lhs.size(), "twist multiplication count overflow"),
            .inverse_root_multiplications = lhs.size(),
            .roots = std::move(root_trace),
            .synthetic = std::move(synthetic_trace),
            .root_counters = root_counters,
            .lhs_twist_counters = lhs_twist_counters,
            .rhs_twist_counters = rhs_twist_counters,
            .synthetic_counters = synthetic_counters,
            .inverse_twist_counters = inverse_twist_counters,
            .twist_error = ErrorBound::less_than(4U),
            .inverse_twist_error = ErrorBound::less_than(4U),
            .output_error = output_error,
            .paper_error_bound = paper_bound,
            .output_bound_implies_paper_bound = paper_bound_holds,
            .recursive_product_budget = recursive_budget,
            .recursive_products = recursive_products,
            .maximum_recursive_operand_bits = maximum_recursive_operand_bits,
            .recursive_budget_holds = recursive_budget_holds,
            .recursive_operand_bound_holds = recursive_operand_holds,
        };
    }
    return output;
}

}  // namespace pnm
