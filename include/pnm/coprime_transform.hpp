#pragma once

#include "pnm/complex_dft.hpp"
#include "pnm/gaussian_resampling.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

struct CoprimeDftTrace {
    std::vector<std::size_t> source_shape;
    std::vector<std::size_t> target_shape;
    std::size_t source_points = 0U;
    std::size_t target_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;
    std::size_t gamma = 0U;
    bool inverse = false;
    bool residual_gaussian_inverse_used = false;

    GaussianTensorTrace forward_resampling;
    ComplexDftTrace power_of_two_dft;
    GaussianTensorTrace inverse_resampling;
    CostCounters resampling_counters;
    CostCounters dft_counters;
    CostCounters scaling_counters;

    std::size_t scale_and_project_calls = 0U;
    std::size_t projection_calls = 0U;
    bool all_outputs_in_unit_disk = false;
    ErrorBound unscaled_error = ErrorBound::exact_zero();
    ErrorBound output_error = ErrorBound::exact_zero();
    BigUInt proposition_error_bound;
    bool dimension_term_absorbed = false;
    bool proposition_error_bound_holds = false;

    std::size_t recursive_product_budget = 0U;
    std::size_t recursive_products = 0U;
    std::size_t maximum_recursive_operand_bits = 0U;
    bool recursive_budget_holds = false;
    bool recursive_operand_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Proposition 5.2.  Computes the normalized multidimensional DFT for pairwise
// coprime odd source dimensions by Gaussian resampling to power-of-two target
// dimensions.  The implementation always records the exact composed error
// bound; `proposition_error_bound_holds` records its direct exact comparison
// with 2^(gamma+5) T log_2 T.  `dimension_term_absorbed` separately records
// the paper's sufficient parameter simplification.
[[nodiscard]] ComplexTensor coprime_dft_normalized(
    const ComplexTensor& input,
    const std::vector<std::size_t>& target_shape,
    std::size_t alpha,
    const MultiplicationBackend& backend,
    bool inverse = false,
    CostCounters* counters = nullptr,
    CoprimeDftTrace* trace = nullptr,
    const ResidualGaussianTensorOptions* residual_options = nullptr);

struct CoprimeConvolutionTrace {
    std::vector<std::size_t> source_shape;
    std::vector<std::size_t> target_shape;
    std::size_t source_points = 0U;
    std::size_t target_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t alpha = 0U;
    std::size_t precision = 0U;
    std::size_t gamma = 0U;
    bool residual_gaussian_inverse_used = false;

    CoprimeDftTrace lhs_forward;
    CoprimeDftTrace rhs_forward;
    CoprimeDftTrace inverse;
    CostCounters lhs_forward_counters;
    CostCounters rhs_forward_counters;
    CostCounters pointwise_counters;
    CostCounters inverse_counters;
    CostCounters scaling_counters;

    std::size_t pointwise_products = 0U;
    std::size_t scale_and_project_calls = 0U;
    std::size_t projection_calls = 0U;
    bool all_outputs_in_unit_disk = false;
    ErrorBound inverse_input_error = ErrorBound::exact_zero();
    ErrorBound output_error = ErrorBound::exact_zero();
    BigUInt proposition_error_bound;
    bool proposition_error_bound_holds = false;

    std::size_t recursive_product_budget = 0U;
    std::size_t recursive_products = 0U;
    std::size_t maximum_recursive_operand_bits = 0U;
    bool recursive_budget_holds = false;
    bool recursive_operand_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Proposition 5.3.  Computes M(u,v)=(u*v)/S on the coprime source tensor.
[[nodiscard]] ComplexTensor coprime_tensor_convolution_normalized(
    const ComplexTensor& lhs,
    const ComplexTensor& rhs,
    const std::vector<std::size_t>& target_shape,
    std::size_t alpha,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    CoprimeConvolutionTrace* trace = nullptr,
    const ResidualGaussianTensorOptions* residual_options = nullptr);

}  // namespace pnm
