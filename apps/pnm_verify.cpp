#include "pnm/fixed_complex.hpp"
#include "pnm/paper_constants.hpp"
#include "pnm/synthetic_ring.hpp"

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

    std::cout << "\nClaim status\n"
              << "  M0 arithmetic/proof harness: PASS\n"
              << "  complete HvdH multiplier: NOT YET IMPLEMENTED\n";

    return report.all_checked && trace.operand_bound_holds ? 0 : 1;
}
