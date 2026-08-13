#pragma once

#include "pnm/synthetic_tensor.hpp"

#include <cstddef>
#include <string>

namespace pnm {

struct SyntheticConvolutionTrace {
    std::size_t tensor_points = 0U;       // N = t_1 ... t_m = T/r
    std::size_t ring_dimension = 0U;      // r = t_d
    std::size_t total_transform_size = 0U;  // T = N r
    std::size_t precision = 0U;
    std::size_t axis_log_sum = 0U;        // log2 N
    std::size_t normalization_scale = 0U; // N = T/r

    SyntheticTensorFftTrace lhs_forward;
    SyntheticTensorFftTrace rhs_forward;
    SyntheticTensorFftTrace inverse;

    std::size_t pointwise_ring_products = 0U;
    std::size_t pointwise_backend_product_budget = 0U;
    std::size_t pointwise_backend_products = 0U;
    bool pointwise_backend_budget_holds = false;
    std::size_t maximum_packed_operand_bits = 0U;
    bool all_kronecker_operand_bounds_hold = false;
    std::size_t scaled_complex_coordinates = 0U;

    CostCounters lhs_forward_counters;
    CostCounters rhs_forward_counters;
    CostCounters pointwise_counters;
    CostCounters inverse_counters;
    CostCounters scaling_counters;

    ErrorBound pointwise_error = ErrorBound::exact_zero();
    ErrorBound inverse_error = ErrorBound::exact_zero();
    ErrorBound output_error = ErrorBound::exact_zero();
    BigUInt paper_error_bound;
    bool output_bound_implies_paper_bound = false;

    [[nodiscard]] std::string summary() const;
};

// Proposition 3.4: numerical approximation to the normalized cyclic convolution
//
//     M_R(u,v) = (1/T) (u * v),   T = r * product(shape),
//
// over tensors with coefficients in R = C[y]/(y^r+1).  Pointwise products use
// Lemma 2.5 and therefore route all 3rp-bit products through the supplied backend.
// The final multiplication by product(shape) uses Lemma 2.2's scaling/projection
// construction.
[[nodiscard]] SyntheticTensor synthetic_tensor_convolution_normalized(
    const SyntheticTensor& lhs,
    const SyntheticTensor& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    SyntheticConvolutionTrace* trace = nullptr);

}  // namespace pnm
