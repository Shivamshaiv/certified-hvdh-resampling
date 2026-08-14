#pragma once

#include "pnm/complex_tensor.hpp"
#include "pnm/roots_of_unity.hpp"
#include "pnm/synthetic_convolution.hpp"

#include <cstddef>
#include <string>

namespace pnm {

struct ComplexConvolutionTrace {
    std::size_t total_points = 0U;       // T = t_1 ... t_d
    std::size_t ring_dimension = 0U;     // r = t_d
    std::size_t prefix_points = 0U;      // T/r
    std::size_t precision = 0U;
    std::size_t axis_log_sum = 0U;       // log2 T
    std::size_t root_multiplications = 0U;
    std::size_t inverse_root_multiplications = 0U;

    RootTableTrace roots;
    SyntheticConvolutionTrace synthetic;
    CostCounters root_counters;
    CostCounters lhs_twist_counters;
    CostCounters rhs_twist_counters;
    CostCounters synthetic_counters;
    CostCounters inverse_twist_counters;

    ErrorBound twist_error = ErrorBound::less_than(4U);
    ErrorBound inverse_twist_error = ErrorBound::less_than(4U);
    ErrorBound output_error = ErrorBound::exact_zero();
    BigUInt paper_error_bound;
    bool output_bound_implies_paper_bound = false;

    std::size_t recursive_product_budget = 0U;
    std::size_t recursive_products = 0U;
    std::size_t maximum_recursive_operand_bits = 0U;
    bool recursive_budget_holds = false;
    bool recursive_operand_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Proposition 3.5.  Computes an approximation to
//
//     M_C(u,v) = (u * v) / T
//
// for d-dimensional cyclic convolution.  The final tensor axis has length r and
// is transferred to C[y]/(y^r+1) by x_d -> exp(pi*i/r)y.  The only products
// charged to the 4T/r recursive budget are the pointwise Kronecker products
// inherited from Proposition 3.4.
[[nodiscard]] ComplexTensor complex_tensor_convolution_normalized(
    const ComplexTensor& lhs,
    const ComplexTensor& rhs,
    const MultiplicationBackend& backend,
    CostCounters* counters = nullptr,
    ComplexConvolutionTrace* trace = nullptr);

}  // namespace pnm
