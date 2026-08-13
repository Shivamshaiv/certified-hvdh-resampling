#include "pnm/fixed_complex.hpp"
#include "pnm/paper_constants.hpp"
#include "pnm/synthetic_convolution.hpp"
#include "pnm/synthetic_fft.hpp"
#include "pnm/synthetic_ring.hpp"
#include "pnm/synthetic_tensor.hpp"

#include <iostream>
#include <utility>
#include <vector>

namespace {

pnm::SyntheticRingElement make_ring_operand(
    std::size_t precision,
    const std::vector<std::pair<std::int64_t, std::int64_t>>& values) {
    std::vector<pnm::FixedComplex> coefficients;
    coefficients.reserve(values.size());
    for (const auto& [real, imag] : values) {
        coefficients.emplace_back(
            precision, pnm::SignedBigInt(real), pnm::SignedBigInt(imag));
    }
    return pnm::SyntheticRingElement(precision, std::move(coefficients));
}

}  // namespace

int main() {
    const auto report = pnm::PaperConstants::verify_baseline();
    std::cout << report.text;

    pnm::SchoolbookBackend backend;
    pnm::CostCounters complex_counters;
    constexpr std::size_t p = 16U;
    const pnm::FixedComplex u(
        p, pnm::SignedBigInt(1 << 15), pnm::SignedBigInt(1 << 14));
    const pnm::FixedComplex v(
        p, pnm::SignedBigInt(1 << 14), pnm::SignedBigInt(-(1 << 15)));
    const auto product = u.multiply_round(v, backend, &complex_counters);

    std::cout << "\nExecutable Section 2 complex smoke check\n"
              << "  u = " << u.debug_string() << "\n"
              << "  v = " << v.debug_string() << "\n"
              << "  rho(u*v) = " << product.debug_string() << "\n"
              << "  product rounding contract: "
              << pnm::FixedComplex::product_rounding_error().to_string() << "\n"
              << "  counters: " << complex_counters.summary() << "\n";

    const auto ring_lhs = make_ring_operand(
        8U, {{37, -21}, {-13, 11}, {52, 7}, {-29, -31}});
    const auto ring_rhs = make_ring_operand(
        8U, {{19, 23}, {41, -17}, {-9, 33}, {27, 5}});
    pnm::CostCounters ring_counters;
    pnm::KroneckerTrace trace;
    const auto ring_product = pnm::SyntheticRingElement::multiply_normalized_kronecker(
        ring_lhs, ring_rhs, backend, &ring_counters, &trace);

    std::cout << "\nExecutable Lemma 2.5 smoke check\n"
              << "  " << trace.summary() << "\n"
              << "  backend counters: " << ring_counters.summary() << "\n"
              << "  first output coefficient: "
              << ring_product.coefficient(0U).debug_string() << "\n";

    std::vector<pnm::SyntheticRingElement> fft_input;
    fft_input.push_back(make_ring_operand(
        8U, {{8, -3}, {4, 1}, {-2, 5}, {7, -6}}));
    fft_input.push_back(make_ring_operand(
        8U, {{-5, 2}, {3, -4}, {6, 1}, {-1, 3}}));
    fft_input.push_back(make_ring_operand(
        8U, {{2, 6}, {-7, 1}, {5, -2}, {4, 4}}));
    fft_input.push_back(make_ring_operand(
        8U, {{1, -5}, {6, 2}, {-3, -1}, {2, 7}}));
    pnm::CostCounters fft_counters;
    pnm::SyntheticFftTrace fft_trace;
    const auto fft_output =
        pnm::synthetic_fft_normalized(fft_input, false, &fft_counters, &fft_trace);

    std::cout << "\nExecutable Lemma 3.2 smoke check\n"
              << "  " << fft_trace.summary() << "\n"
              << "  backend counters: " << fft_counters.summary() << "\n"
              << "  first output coefficient: "
              << fft_output.front().coefficient(0U).debug_string() << "\n";

    const pnm::SyntheticTensor tensor_input({2U, 2U}, fft_input);
    pnm::CostCounters tensor_counters;
    pnm::SyntheticTensorFftTrace tensor_trace;
    const auto tensor_output = pnm::synthetic_tensor_fft_normalized(
        tensor_input, false, &tensor_counters, &tensor_trace);

    std::cout << "\nExecutable Proposition 3.3 smoke check\n"
              << "  " << tensor_trace.summary() << "\n"
              << "  backend counters: " << tensor_counters.summary() << "\n"
              << "  first output coefficient: "
              << tensor_output.value(0U).coefficient(0U).debug_string() << "\n";

    pnm::CostCounters convolution_counters;
    pnm::SyntheticConvolutionTrace convolution_trace;
    const auto convolution_output = pnm::synthetic_tensor_convolution_normalized(
        tensor_input,
        tensor_input,
        backend,
        &convolution_counters,
        &convolution_trace);

    std::cout << "\nExecutable Proposition 3.4 smoke check\n"
              << "  " << convolution_trace.summary() << "\n"
              << "  phase counters: " << convolution_counters.summary() << "\n"
              << "  first output coefficient: "
              << convolution_output.value(0U).coefficient(0U).debug_string() << "\n";

    std::cout << "\nClaim status\n"
              << "  M0 foundation and functional Section 3 synthetic path: PASS\n"
              << "  complete HvdH multiplier: NOT YET IMPLEMENTED\n";

    const bool fft_counts_hold =
        fft_trace.stages == 2U && fft_trace.butterflies == 4U &&
        fft_trace.coordinate_half_rounds == 32U &&
        fft_counters.multiplication_calls == 0U;
    const bool tensor_counts_hold =
        tensor_trace.axes == 2U && tensor_trace.axis_log_sum == 2U &&
        tensor_trace.axis_transform_calls == 4U &&
        tensor_trace.coordinate_half_rounds == 32U &&
        tensor_counters.multiplication_calls == 0U;
    const bool convolution_certificate_holds =
        convolution_trace.pointwise_ring_products == 4U &&
        convolution_trace.pointwise_backend_product_budget == 16U &&
        convolution_trace.pointwise_backend_budget_holds &&
        convolution_trace.all_kronecker_operand_bounds_hold &&
        convolution_trace.output_bound_implies_paper_bound;
    return report.all_checked && trace.operand_bound_holds && fft_counts_hold &&
                   tensor_counts_hold && convolution_certificate_holds
               ? 0
               : 1;
}
