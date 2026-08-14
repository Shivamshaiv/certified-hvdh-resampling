#pragma once

#include "pnm/complex_convolution.hpp"

#include <cstddef>
#include <string>

namespace pnm {

struct ComplexDftTrace {
    std::size_t total_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t precision = 0U;
    std::size_t axis_log_sum = 0U;
    bool inverse = false;

    std::size_t chirp_entries = 0U;
    std::size_t chirp_modular_steps = 0U;
    std::size_t pre_multiplications = 0U;
    std::size_t post_multiplications = 0U;

    RootTableTrace roots;
    ComplexConvolutionTrace convolution;
    CostCounters root_counters;
    CostCounters pre_counters;
    CostCounters convolution_counters;
    CostCounters post_counters;

    ErrorBound chirp_error = ErrorBound::less_than(2U);
    ErrorBound pre_error = ErrorBound::less_than(4U);
    ErrorBound output_error = ErrorBound::exact_zero();
    BigUInt bluestein_intermediate_bound;
    BigUInt theorem_error_bound;
    bool intermediate_bound_holds = false;
    bool theorem_error_bound_holds = false;

    std::size_t recursive_product_budget = 0U;
    std::size_t recursive_products = 0U;
    std::size_t maximum_recursive_operand_bits = 0U;
    bool recursive_budget_holds = false;
    bool recursive_operand_bound_holds = false;

    [[nodiscard]] std::string summary() const;
};

// Theorem 3.1: all-at-once multidimensional normalized DFT for power-of-two
// dimensions, evaluated through a single multidimensional Bluestein
// convolution.  `inverse=false` uses exp(-2*pi*i<j,k>); `inverse=true` uses the
// conjugate sign.  Both maps include the paper's 1/T normalization.
[[nodiscard]] ComplexTensor complex_dft_normalized(
    const ComplexTensor& input,
    const MultiplicationBackend& backend,
    bool inverse = false,
    CostCounters* counters = nullptr,
    ComplexDftTrace* trace = nullptr);

}  // namespace pnm
