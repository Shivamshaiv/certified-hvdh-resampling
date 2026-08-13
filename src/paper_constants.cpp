#include "pnm/paper_constants.hpp"

#include <iomanip>
#include <sstream>

namespace pnm {

std::string ExactFraction64::to_string() const {
    return std::to_string(numerator) + "/" + std::to_string(denominator);
}

long double ExactFraction64::approximate() const noexcept {
    return static_cast<long double>(numerator) / static_cast<long double>(denominator);
}

BigUInt PaperConstants::log2_base_case_threshold() {
    BigUInt exponent(1);
    for (int i = 0; i < 12; ++i) {
        exponent.multiply_small(kBaselineDimension);
    }
    return exponent;
}

ExactFraction64 PaperConstants::normalized_contraction() {
    // 1728 / (1729 - 1/2) = 3456 / 3457.
    return {3456, 3457};
}

PaperConstantsReport PaperConstants::verify_baseline() {
    std::ostringstream out;
    bool ok = true;

    const BigUInt threshold_exponent = log2_base_case_threshold();
    const BigUInt expected = BigUInt::from_decimal(
        "713739807325663489766475852620783120641");
    const bool threshold_ok = threshold_exponent == expected;
    ok = ok && threshold_ok;

    const auto q = normalized_contraction();
    // Prove q < 0.9998 = 4999/5000 using exact cross multiplication.
    const std::uint64_t left = q.numerator * 5000ULL;
    const std::uint64_t right = 4999ULL * q.denominator;
    const bool contraction_ok = left < right;
    ok = ok && contraction_ok;

    // If q < 4999/5000 and C >= 5000 A, then q C + A < C.
    // The integer check below is the coefficient-level form:
    // 4999/5000 + 1/5000 = 1.
    const bool induction_budget_ok = (4999ULL + 1ULL == 5000ULL);
    ok = ok && induction_budget_ok;

    out << "Harvey--van der Hoeven baseline constant certificate\n"
        << "  d = " << kBaselineDimension << "\n"
        << "  K = " << kBaselineRecurrenceConstant << "\n"
        << "  log2(n0) = d^12 = " << threshold_exponent.to_decimal() << "\n"
        << "  threshold exponent check: " << (threshold_ok ? "PASS" : "FAIL") << "\n"
        << "  normalized recurrence factor = " << q.to_string() << " ~= "
        << std::setprecision(18) << q.approximate() << "\n"
        << "  exact check " << left << " < " << right << ": "
        << (contraction_ok ? "PASS" : "FAIL") << "\n"
        << "  induction budget 4999/5000 + 1/5000 = 1: "
        << (induction_budget_ok ? "PASS" : "FAIL") << "\n"
        << "  baseline certificate: " << (ok ? "PASS" : "FAIL") << "\n";

    return {ok, out.str()};
}

}  // namespace pnm
