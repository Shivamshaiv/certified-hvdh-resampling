#include "pnm/synthetic_convolution.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* description) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(description);
    }
    return lhs + rhs;
}

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* description) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(description);
    }
    return lhs * rhs;
}

void verify_compatible_inputs(const SyntheticTensor& lhs,
                              const SyntheticTensor& rhs) {
    if (lhs.shape() != rhs.shape()) {
        throw std::invalid_argument("synthetic convolution tensor shapes do not match");
    }
    if (lhs.precision() != rhs.precision() ||
        lhs.ring_dimension() != rhs.ring_dimension()) {
        throw std::invalid_argument("synthetic convolution coefficient shapes do not match");
    }

    const BigUInt scale(static_cast<std::uint64_t>(lhs.size()));
    if (scale > BigUInt::power_of_two(lhs.precision())) {
        throw std::invalid_argument(
            "synthetic convolution final scale exceeds the Lemma 2.2 bound 2^p");
    }
}

[[nodiscard]] ErrorBound pointwise_error_bound(std::size_t axis_log_sum) {
    const std::size_t doubled = checked_multiply(
        2U, axis_log_sum, "pointwise error coefficient overflows size_t");
    const std::size_t units = checked_add(
        doubled, 2U, "pointwise error coefficient overflows size_t");
    return {BigUInt(static_cast<std::uint64_t>(units)), true};
}

[[nodiscard]] ErrorBound inverse_error_bound(std::size_t axis_log_sum) {
    const std::size_t tripled = checked_multiply(
        3U, axis_log_sum, "inverse error coefficient overflows size_t");
    const std::size_t units = checked_add(
        tripled, 2U, "inverse error coefficient overflows size_t");
    return {BigUInt(static_cast<std::uint64_t>(units)), true};
}

[[nodiscard]] BigUInt paper_error_bound(std::size_t total_transform_size) {
    const std::size_t log2_total =
        static_cast<std::size_t>(std::countr_zero(total_transform_size));
    BigUInt result(static_cast<std::uint64_t>(total_transform_size));
    result = BigUInt::multiply_schoolbook(
        result, BigUInt(static_cast<std::uint64_t>(log2_total)));
    result.multiply_small(3U);

    BigUInt linear(static_cast<std::uint64_t>(total_transform_size));
    linear.multiply_small(2U);
    result += linear;
    result.add_small(3U);
    return result;
}

void add_phase_counters(CostCounters* destination,
                        const CostCounters& lhs_forward,
                        const CostCounters& rhs_forward,
                        const CostCounters& pointwise,
                        const CostCounters& inverse,
                        const CostCounters& scaling) {
    if (destination == nullptr) {
        return;
    }
    *destination += lhs_forward;
    *destination += rhs_forward;
    *destination += pointwise;
    *destination += inverse;
    *destination += scaling;
}

}  // namespace

std::string SyntheticConvolutionTrace::summary() const {
    std::ostringstream out;
    out << "N=" << tensor_points << ", r=" << ring_dimension
        << ", T=" << total_transform_size << ", p=" << precision
        << ", log2(N)=" << axis_log_sum
        << ", pointwise_ring_products=" << pointwise_ring_products
        << ", pointwise_backend_product_budget="
        << pointwise_backend_product_budget
        << ", pointwise_backend_products=" << pointwise_backend_products
        << ", backend_budget="
        << (pointwise_backend_budget_holds ? "PASS" : "FAIL")
        << ", max_packed_operand_bits=" << maximum_packed_operand_bits
        << ", operand_bounds="
        << (all_kronecker_operand_bounds_hold ? "PASS" : "FAIL")
        << ", scaled_complex_coordinates=" << scaled_complex_coordinates
        << ", output_error=" << output_error.to_string()
        << ", paper_bound_check="
        << (output_bound_implies_paper_bound ? "PASS" : "FAIL");
    return out.str();
}

SyntheticTensor synthetic_tensor_convolution_normalized(
    const SyntheticTensor& lhs,
    const SyntheticTensor& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    SyntheticConvolutionTrace* trace) {
    verify_compatible_inputs(lhs, rhs);

    CostCounters lhs_forward_counters;
    CostCounters rhs_forward_counters;
    CostCounters pointwise_counters;
    CostCounters inverse_counters;
    CostCounters scaling_counters;
    SyntheticTensorFftTrace lhs_forward_trace;
    SyntheticTensorFftTrace rhs_forward_trace;
    SyntheticTensorFftTrace inverse_trace;

    const SyntheticTensor lhs_frequency = synthetic_tensor_fft_normalized(
        lhs, false, &lhs_forward_counters, &lhs_forward_trace);
    const SyntheticTensor rhs_frequency = synthetic_tensor_fft_normalized(
        rhs, false, &rhs_forward_counters, &rhs_forward_trace);

    std::vector<SyntheticRingElement> pointwise_values;
    pointwise_values.reserve(lhs.size());
    std::size_t maximum_packed_operand_bits = 0U;
    bool all_operand_bounds_hold = true;
    for (std::size_t index = 0U; index < lhs.size(); ++index) {
        KroneckerTrace product_trace;
        pointwise_values.push_back(
            SyntheticRingElement::multiply_normalized_kronecker(
                lhs_frequency.value(index),
                rhs_frequency.value(index),
                backend,
                &pointwise_counters,
                &product_trace));
        all_operand_bounds_hold =
            all_operand_bounds_hold && product_trace.operand_bound_holds;
        for (const std::size_t bits : product_trace.packed_operand_bits) {
            maximum_packed_operand_bits = std::max(maximum_packed_operand_bits, bits);
        }
    }

    const SyntheticTensor pointwise(lhs.shape(), std::move(pointwise_values));
    const SyntheticTensor inverse_frequency = synthetic_tensor_fft_normalized(
        pointwise, true, &inverse_counters, &inverse_trace);

    const BigUInt scale(static_cast<std::uint64_t>(lhs.size()));
    std::vector<SyntheticRingElement> output_values;
    output_values.reserve(lhs.size());
    for (const auto& ring_value : inverse_frequency.values()) {
        std::vector<FixedComplex> coefficients;
        coefficients.reserve(ring_value.dimension());
        for (const auto& coefficient : ring_value.coefficients()) {
            coefficients.push_back(
                coefficient.scale_and_project(scale, backend, &scaling_counters));
        }
        output_values.emplace_back(lhs.precision(), std::move(coefficients));
    }

    const std::size_t total_transform_size = checked_multiply(
        lhs.size(), lhs.ring_dimension(), "T = Nr overflows size_t");
    if (!std::has_single_bit(total_transform_size)) {
        throw std::logic_error("paper transform size T must be a power of two");
    }
    const std::size_t pointwise_backend_budget = checked_multiply(
        4U, lhs.size(), "pointwise backend-product budget overflows size_t");
    const std::size_t pointwise_backend_products = static_cast<std::size_t>(
        pointwise_counters.multiplication_calls);
    const bool pointwise_budget_holds =
        pointwise_backend_products <= pointwise_backend_budget;
    if (!pointwise_budget_holds) {
        throw std::logic_error("pointwise products exceed the Proposition 3.4 budget");
    }

    const ErrorBound pointwise_error = pointwise_error_bound(lhs_forward_trace.axis_log_sum);
    const ErrorBound inverse_error = inverse_error_bound(lhs_forward_trace.axis_log_sum);
    const ErrorBound output_error = FixedComplex::scaling_error(scale, inverse_error);
    const BigUInt published_bound = paper_error_bound(total_transform_size);
    const bool implies_paper_bound = output_error.units <= published_bound;

    add_phase_counters(counters,
                       lhs_forward_counters,
                       rhs_forward_counters,
                       pointwise_counters,
                       inverse_counters,
                       scaling_counters);

    if (trace != nullptr) {
        *trace = SyntheticConvolutionTrace{
            .tensor_points = lhs.size(),
            .ring_dimension = lhs.ring_dimension(),
            .total_transform_size = total_transform_size,
            .precision = lhs.precision(),
            .axis_log_sum = lhs_forward_trace.axis_log_sum,
            .normalization_scale = lhs.size(),
            .lhs_forward = std::move(lhs_forward_trace),
            .rhs_forward = std::move(rhs_forward_trace),
            .inverse = std::move(inverse_trace),
            .pointwise_ring_products = lhs.size(),
            .pointwise_backend_product_budget = pointwise_backend_budget,
            .pointwise_backend_products = pointwise_backend_products,
            .pointwise_backend_budget_holds = pointwise_budget_holds,
            .maximum_packed_operand_bits = maximum_packed_operand_bits,
            .all_kronecker_operand_bounds_hold = all_operand_bounds_hold,
            .scaled_complex_coordinates = checked_multiply(
                lhs.size(),
                lhs.ring_dimension(),
                "scaled coordinate count overflows size_t"),
            .lhs_forward_counters = lhs_forward_counters,
            .rhs_forward_counters = rhs_forward_counters,
            .pointwise_counters = pointwise_counters,
            .inverse_counters = inverse_counters,
            .scaling_counters = scaling_counters,
            .pointwise_error = pointwise_error,
            .inverse_error = inverse_error,
            .output_error = output_error,
            .paper_error_bound = published_bound,
            .output_bound_implies_paper_bound = implies_paper_bound,
        };
    }

    return SyntheticTensor(lhs.shape(), std::move(output_values));
}

}  // namespace pnm
