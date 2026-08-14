#include "pnm/coprime_transform.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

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

[[nodiscard]] BigUInt multiply_small_values(std::size_t lhs,
                                            std::size_t rhs) {
    return BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(lhs)),
        BigUInt(static_cast<std::uint64_t>(rhs)));
}

[[nodiscard]] BigUInt proposition_5_2_bound(std::size_t gamma,
                                            std::size_t target_points) {
    if (!std::has_single_bit(target_points)) {
        throw std::invalid_argument("Proposition 5.2 target size is not a power of two");
    }
    const std::size_t log_target = static_cast<std::size_t>(
        std::countr_zero(target_points));
    BigUInt bound = multiply_small_values(target_points, log_target);
    bound <<= checked_add(gamma, 5U, "Proposition 5.2 error exponent overflow");
    return bound;
}

[[nodiscard]] BigUInt proposition_5_3_bound(std::size_t gamma,
                                            std::size_t target_points) {
    if (!std::has_single_bit(target_points)) {
        throw std::invalid_argument("Proposition 5.3 target size is not a power of two");
    }
    const std::size_t log_target = static_cast<std::size_t>(
        std::countr_zero(target_points));
    BigUInt bound = multiply_small_values(target_points, target_points);
    bound = BigUInt::multiply_schoolbook(
        bound, BigUInt(static_cast<std::uint64_t>(log_target)));
    bound <<= checked_add(gamma, 8U, "Proposition 5.3 error exponent overflow");
    return bound;
}

[[nodiscard]] bool dimension_absorption_holds(std::size_t dimensions,
                                              std::size_t precision,
                                              std::size_t target_points) {
    if (!std::has_single_bit(target_points)) {
        return false;
    }
    const std::size_t log_target = static_cast<std::size_t>(
        std::countr_zero(target_points));
    BigUInt lhs = BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(precision)),
        BigUInt(static_cast<std::uint64_t>(precision)));
    lhs.multiply_small(3U);
    lhs = BigUInt::multiply_schoolbook(
        lhs, BigUInt(static_cast<std::uint64_t>(dimensions)));
    BigUInt rhs = multiply_small_values(target_points, log_target);
    rhs.multiply_small(8U);
    return lhs < rhs;
}

void verify_source_shape(const std::vector<std::size_t>& shape) {
    if (shape.size() < 2U) {
        throw std::invalid_argument("Proposition 5.2 requires at least two dimensions");
    }
    for (const std::size_t extent : shape) {
        if (extent < 2U || (extent & 1U) == 0U) {
            throw std::invalid_argument(
                "Proposition 5.2 source dimensions must be odd and at least three");
        }
    }
    for (std::size_t i = 0U; i < shape.size(); ++i) {
        for (std::size_t j = i + 1U; j < shape.size(); ++j) {
            if (std::gcd(shape[i], shape[j]) != 1U) {
                throw std::invalid_argument(
                    "Proposition 5.2 source dimensions must be pairwise coprime");
            }
        }
    }
}

void accumulate(CostCounters* destination,
                const CostCounters& first,
                const CostCounters& second,
                const CostCounters& third,
                const CostCounters& fourth,
                const CostCounters& fifth = {}) {
    if (destination == nullptr) {
        return;
    }
    *destination += first;
    *destination += second;
    *destination += third;
    *destination += fourth;
    *destination += fifth;
}

[[nodiscard]] ComplexTensor forward_coprime_dft(
    const ComplexTensor& input,
    const std::vector<std::size_t>& target_shape,
    std::size_t alpha,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    CoprimeDftTrace* trace,
    const ResidualGaussianTensorOptions* residual_options) {
    verify_source_shape(input.shape());
    if (input.shape().size() != target_shape.size()) {
        throw std::invalid_argument("source and target DFT ranks differ");
    }

    CostCounters resampling_counters;
    CostCounters dft_counters;
    CostCounters scaling_counters;
    std::unique_ptr<GaussianTensorResampler> resampler;
    if (residual_options == nullptr) {
        resampler = std::make_unique<GaussianTensorResampler>(
            input.shape(),
            target_shape,
            alpha,
            input.precision(),
            backend,
            &resampling_counters);
    } else {
        resampler = std::make_unique<GaussianTensorResampler>(
            input.shape(),
            target_shape,
            alpha,
            input.precision(),
            *residual_options,
            backend,
            &resampling_counters);
    }

    GaussianTensorTrace a_trace;
    ComplexTensor embedded = resampler->apply_A(input, &a_trace);
    ComplexDftTrace dft_trace;
    ComplexTensor transformed = complex_dft_normalized(
        embedded, backend, false, &dft_counters, &dft_trace);
    GaussianTensorTrace b_trace;
    ComplexTensor contracted = resampler->apply_B(transformed, &b_trace);

    const std::size_t gamma = resampler->gamma();
    const BigUInt scaling_factor = BigUInt::power_of_two(gamma);
    std::vector<FixedComplex> output_values;
    output_values.reserve(contracted.size());
    std::size_t projections = 0U;
    bool all_in_disk = true;
    for (const auto& value : contracted.values()) {
        ScaleProjectTrace scale_trace;
        FixedComplex output = value.scale_and_project(
            scaling_factor, backend, &scaling_counters, &scale_trace);
        projections += scale_trace.projection_used ? 1U : 0U;
        all_in_disk = all_in_disk && scale_trace.output_in_unit_disk;
        output_values.push_back(std::move(output));
    }
    ComplexTensor output(input.shape(), std::move(output_values));

    ErrorBound unscaled_error = add(
        add(a_trace.output_error, dft_trace.output_error),
        b_trace.output_error);
    ErrorBound output_error = FixedComplex::scaling_error(
        scaling_factor, unscaled_error);
    const BigUInt paper_bound = proposition_5_2_bound(gamma, embedded.size());
    const bool absorbed = dimension_absorption_holds(
        input.rank(), input.precision(), embedded.size());
    const bool paper_holds = output_error.units < paper_bound;

    const std::size_t recursive_budget = dft_trace.recursive_product_budget;
    const std::size_t recursive_products = dft_trace.recursive_products;
    const bool recursive_budget_holds =
        dft_trace.recursive_budget_holds && recursive_products <= recursive_budget;
    const bool recursive_operand_holds = dft_trace.recursive_operand_bound_holds;
    if (!recursive_budget_holds || !recursive_operand_holds || !all_in_disk) {
        throw std::logic_error("Proposition 5.2 executable certificate failed");
    }

    accumulate(counters,
               resampling_counters,
               dft_counters,
               scaling_counters,
               CostCounters{});

    if (trace != nullptr) {
        *trace = CoprimeDftTrace{
            .source_shape = input.shape(),
            .target_shape = target_shape,
            .source_points = input.size(),
            .target_points = embedded.size(),
            .ring_dimension = target_shape.back(),
            .alpha = alpha,
            .precision = input.precision(),
            .gamma = gamma,
            .inverse = false,
            .residual_gaussian_inverse_used = residual_options != nullptr,
            .forward_resampling = std::move(a_trace),
            .power_of_two_dft = std::move(dft_trace),
            .inverse_resampling = std::move(b_trace),
            .resampling_counters = resampling_counters,
            .dft_counters = dft_counters,
            .scaling_counters = scaling_counters,
            .scale_and_project_calls = output.size(),
            .projection_calls = projections,
            .all_outputs_in_unit_disk = all_in_disk,
            .unscaled_error = std::move(unscaled_error),
            .output_error = std::move(output_error),
            .proposition_error_bound = paper_bound,
            .dimension_term_absorbed = absorbed,
            .proposition_error_bound_holds = paper_holds,
            .recursive_product_budget = recursive_budget,
            .recursive_products = recursive_products,
            .maximum_recursive_operand_bits = 0U,
            .recursive_budget_holds = recursive_budget_holds,
            .recursive_operand_bound_holds = recursive_operand_holds,
        };
        trace->maximum_recursive_operand_bits =
            trace->power_of_two_dft.maximum_recursive_operand_bits;
    }
    return output;
}

}  // namespace

std::string CoprimeDftTrace::summary() const {
    std::ostringstream out;
    out << "S=" << source_points << ", T=" << target_points
        << ", r=" << ring_dimension << ", p=" << precision
        << ", alpha=" << alpha << ", gamma=" << gamma
        << ", inverse=" << (inverse ? "yes" : "no")
        << ", recursive_products=" << recursive_products << "/"
        << recursive_product_budget
        << ", exact_error=" << output_error.to_string()
        << ", paper_bound="
        << (proposition_error_bound_holds ? "PASS" : "not-applicable");
    return out.str();
}

ComplexTensor coprime_dft_normalized(
    const ComplexTensor& input,
    const std::vector<std::size_t>& target_shape,
    std::size_t alpha,
    const MultiplicationBackend& backend,
    bool inverse,
    CostCounters* counters,
    CoprimeDftTrace* trace,
    const ResidualGaussianTensorOptions* residual_options) {
    if (!inverse) {
        return forward_coprime_dft(
            input,
            target_shape,
            alpha,
            backend,
            counters,
            trace,
            residual_options);
    }
    CoprimeDftTrace local;
    ComplexTensor output = conjugate(forward_coprime_dft(
        conjugate(input),
        target_shape,
        alpha,
        backend,
        counters,
        &local,
        residual_options));
    local.inverse = true;
    if (trace != nullptr) {
        *trace = std::move(local);
    }
    return output;
}

std::string CoprimeConvolutionTrace::summary() const {
    std::ostringstream out;
    out << "S=" << source_points << ", T=" << target_points
        << ", r=" << ring_dimension << ", p=" << precision
        << ", alpha=" << alpha << ", gamma=" << gamma
        << ", recursive_products=" << recursive_products << "/"
        << recursive_product_budget
        << ", exact_error=" << output_error.to_string()
        << ", paper_bound="
        << (proposition_error_bound_holds ? "PASS" : "not-applicable");
    return out.str();
}

ComplexTensor coprime_tensor_convolution_normalized(
    const ComplexTensor& lhs,
    const ComplexTensor& rhs,
    const std::vector<std::size_t>& target_shape,
    std::size_t alpha,
    const MultiplicationBackend& backend,
    CostCounters* counters,
    CoprimeConvolutionTrace* trace,
    const ResidualGaussianTensorOptions* residual_options) {
    if (lhs.shape() != rhs.shape() || lhs.precision() != rhs.precision()) {
        throw std::invalid_argument("Proposition 5.3 inputs do not match");
    }
    verify_source_shape(lhs.shape());

    CostCounters lhs_counters;
    CostCounters rhs_counters;
    CostCounters pointwise_counters;
    CostCounters inverse_counters;
    CostCounters scaling_counters;
    CoprimeDftTrace lhs_trace;
    CoprimeDftTrace rhs_trace;
    CoprimeDftTrace inverse_trace;
    ComplexTensor lhs_frequency = coprime_dft_normalized(
        lhs,
        target_shape,
        alpha,
        backend,
        false,
        &lhs_counters,
        &lhs_trace,
        residual_options);
    ComplexTensor rhs_frequency = coprime_dft_normalized(
        rhs,
        target_shape,
        alpha,
        backend,
        false,
        &rhs_counters,
        &rhs_trace,
        residual_options);

    std::vector<FixedComplex> products;
    products.reserve(lhs.size());
    for (std::size_t index = 0U; index < lhs.size(); ++index) {
        products.push_back(lhs_frequency.value(index).multiply_round(
            rhs_frequency.value(index), backend, &pointwise_counters));
    }
    ComplexTensor frequency_product(lhs.shape(), std::move(products));
    ComplexTensor inverse = coprime_dft_normalized(
        frequency_product,
        target_shape,
        alpha,
        backend,
        true,
        &inverse_counters,
        &inverse_trace,
        residual_options);

    const BigUInt source_scale(static_cast<std::uint64_t>(lhs.size()));
    std::vector<FixedComplex> output_values;
    output_values.reserve(lhs.size());
    std::size_t projections = 0U;
    bool all_in_disk = true;
    for (const auto& value : inverse.values()) {
        ScaleProjectTrace scale_trace;
        FixedComplex output = value.scale_and_project(
            source_scale, backend, &scaling_counters, &scale_trace);
        projections += scale_trace.projection_used ? 1U : 0U;
        all_in_disk = all_in_disk && scale_trace.output_in_unit_disk;
        output_values.push_back(std::move(output));
    }
    ComplexTensor output(lhs.shape(), std::move(output_values));

    ErrorBound inverse_input_error = add(
        add(lhs_trace.output_error, rhs_trace.output_error),
        inverse_trace.output_error);
    inverse_input_error.units.add_small(2U);
    inverse_input_error.strict = true;
    ErrorBound output_error = FixedComplex::scaling_error(
        source_scale, inverse_input_error);
    const BigUInt paper_bound = proposition_5_3_bound(
        lhs_trace.gamma, lhs_trace.target_points);
    const bool paper_holds = output_error.units < paper_bound;

    const std::size_t recursive_budget = checked_add(
        checked_add(lhs_trace.recursive_product_budget,
                    rhs_trace.recursive_product_budget,
                    "Proposition 5.3 recursive budget overflow"),
        inverse_trace.recursive_product_budget,
        "Proposition 5.3 recursive budget overflow");
    const std::size_t expected_budget = checked_multiply(
        12U,
        lhs_trace.target_points / lhs_trace.ring_dimension,
        "Proposition 5.3 12T/r budget overflow");
    const std::size_t recursive_products = checked_add(
        checked_add(lhs_trace.recursive_products,
                    rhs_trace.recursive_products,
                    "Proposition 5.3 recursive count overflow"),
        inverse_trace.recursive_products,
        "Proposition 5.3 recursive count overflow");
    const std::size_t max_operand = std::max({
        lhs_trace.maximum_recursive_operand_bits,
        rhs_trace.maximum_recursive_operand_bits,
        inverse_trace.maximum_recursive_operand_bits});
    const bool recursive_budget_holds =
        lhs_trace.recursive_budget_holds && rhs_trace.recursive_budget_holds &&
        inverse_trace.recursive_budget_holds &&
        recursive_budget == expected_budget &&
        recursive_products <= recursive_budget;
    const bool recursive_operand_holds =
        lhs_trace.recursive_operand_bound_holds &&
        rhs_trace.recursive_operand_bound_holds &&
        inverse_trace.recursive_operand_bound_holds;
    if (!recursive_budget_holds || !recursive_operand_holds || !all_in_disk) {
        throw std::logic_error("Proposition 5.3 executable certificate failed");
    }

    accumulate(counters,
               lhs_counters,
               rhs_counters,
               pointwise_counters,
               inverse_counters,
               scaling_counters);

    if (trace != nullptr) {
        *trace = CoprimeConvolutionTrace{
            .source_shape = lhs.shape(),
            .target_shape = target_shape,
            .source_points = lhs.size(),
            .target_points = lhs_trace.target_points,
            .ring_dimension = lhs_trace.ring_dimension,
            .alpha = alpha,
            .precision = lhs.precision(),
            .gamma = lhs_trace.gamma,
            .residual_gaussian_inverse_used = residual_options != nullptr,
            .lhs_forward = std::move(lhs_trace),
            .rhs_forward = std::move(rhs_trace),
            .inverse = std::move(inverse_trace),
            .lhs_forward_counters = lhs_counters,
            .rhs_forward_counters = rhs_counters,
            .pointwise_counters = pointwise_counters,
            .inverse_counters = inverse_counters,
            .scaling_counters = scaling_counters,
            .pointwise_products = lhs.size(),
            .scale_and_project_calls = output.size(),
            .projection_calls = projections,
            .all_outputs_in_unit_disk = all_in_disk,
            .inverse_input_error = std::move(inverse_input_error),
            .output_error = std::move(output_error),
            .proposition_error_bound = paper_bound,
            .proposition_error_bound_holds = paper_holds,
            .recursive_product_budget = recursive_budget,
            .recursive_products = recursive_products,
            .maximum_recursive_operand_bits = max_operand,
            .recursive_budget_holds = recursive_budget_holds,
            .recursive_operand_bound_holds = recursive_operand_holds,
        };
    }
    return output;
}

}  // namespace pnm
