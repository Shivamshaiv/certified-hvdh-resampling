#include "pnm/recursive_section5_backend.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

#define PNM_RECURSIVE_CHECK(condition)                                         \
    do {                                                                       \
        if (!(condition)) {                                                    \
            throw std::runtime_error(                                          \
                std::string("check failed at line ") +                        \
                std::to_string(__LINE__) + ": " + #condition);               \
        }                                                                      \
    } while (false)

[[nodiscard]] pnm::IntegerMultiplicationProfile finite_recursive_profile() {
    return pnm::executable_recursive_section5_policy()
        .routes.at(0U).profile;
}

[[nodiscard]] pnm::BigUInt deterministic_value(std::size_t bits,
                                                std::uint64_t seed) {
    pnm::BigUInt value;
    if (bits == 0U) {
        return value;
    }
    value.set_bit(bits - 1U);
    for (std::size_t index = 0U; index + 1U < bits; ++index) {
        seed ^= seed << 13U;
        seed ^= seed >> 7U;
        seed ^= seed << 17U;
        if ((seed & 1U) != 0U) {
            value.set_bit(index);
        }
    }
    return value;
}

[[nodiscard]] pnm::RecursiveSection5Policy witness_policy() {
    return pnm::executable_recursive_section5_policy();
}

void check_exact(const pnm::RecursiveSection5Backend& backend,
                 const pnm::BigUInt& lhs,
                 const pnm::BigUInt& rhs) {
    const pnm::BigUInt expected = pnm::BigUInt::multiply_schoolbook(lhs, rhs);
    const pnm::BigUInt actual = backend.multiply(lhs, rhs);
    PNM_RECURSIVE_CHECK(actual == expected);
}

void test_route_certificate_and_theorem_refusal() {
    const pnm::RecursiveSection5Route route{
        .profile = finite_recursive_profile(),
        .residual_options = std::nullopt,
        .minimum_input_bits = 257U,
        .maximum_input_bits = 864U,
    };
    const auto certificate = pnm::certify_recursive_section5_route(route);
    PNM_RECURSIVE_CHECK(certificate.all_checked);
    PNM_RECURSIVE_CHECK(certificate.theorem_profile_is_false);
    PNM_RECURSIVE_CHECK(certificate.shape_and_arithmetic_hold);
    PNM_RECURSIVE_CHECK(certificate.gaussian_domain_holds);
    PNM_RECURSIVE_CHECK(certificate.source_points == 35U);
    PNM_RECURSIVE_CHECK(certificate.target_points == 64U);
    PNM_RECURSIVE_CHECK(certificate.no_wrap_chunk_capacity == 18U);
    PNM_RECURSIVE_CHECK(certificate.no_wrap_input_capacity_bits == 864U);

    auto theorem_profile = finite_recursive_profile();
    theorem_profile.theorem_profile = true;
    theorem_profile.name = "forbidden-theorem-labelled-profile";
    const pnm::RecursiveSection5Route forbidden{
        .profile = std::move(theorem_profile),
        .residual_options = std::nullopt,
        .minimum_input_bits = 1U,
        .maximum_input_bits = 864U,
    };
    const auto forbidden_certificate =
        pnm::certify_recursive_section5_route(forbidden);
    PNM_RECURSIVE_CHECK(!forbidden_certificate.all_checked);
    PNM_RECURSIVE_CHECK(!forbidden_certificate.theorem_profile_is_false);

    pnm::RecursiveSection5Policy policy = witness_policy();
    policy.routes = {forbidden};
    policy.base_case_bits = 0U;
    pnm::RecursiveSection5Backend backend(std::move(policy));
    check_exact(
        backend,
        deterministic_value(300U, 0x243f6a8885a308d3ULL),
        deterministic_value(299U, 0x13198a2e03707344ULL));
    const auto trace = backend.last_trace();
    PNM_RECURSIVE_CHECK(trace.section5_attempted == 0U);
    PNM_RECURSIVE_CHECK(trace.section5_accepted == 0U);
    PNM_RECURSIVE_CHECK(trace.fallback_calls == 1U);
    PNM_RECURSIVE_CHECK(trace.theorem_profile_fallbacks == 1U);
    PNM_RECURSIVE_CHECK(trace.recorded_fallback_events == 1U);
    PNM_RECURSIVE_CHECK(trace.mandatory_fallback_events == 1U);
    PNM_RECURSIVE_CHECK(trace.representative_fallback_events == 0U);
    PNM_RECURSIVE_CHECK(trace.all_accepted_profiles_non_theorem);

    // The public Gaussian constructor requires p>100.  The route preflight
    // must reject the endpoint instead of reporting all_checked and deferring
    // the failure to a recursive call.
    auto low_precision = finite_recursive_profile();
    low_precision.source_shape = {3U, 5U};
    low_precision.alpha = 5U;
    low_precision.precision = 100U;
    low_precision.chunk_bits = 8U;
    low_precision.name = "invalid-p-equals-100";
    const auto low_precision_certificate =
        pnm::certify_recursive_section5_route(
            pnm::RecursiveSection5Route{
                .profile = std::move(low_precision),
                .residual_options = std::nullopt,
                .minimum_input_bits = 1U,
                .maximum_input_bits = 64U,
            });
    PNM_RECURSIVE_CHECK(!low_precision_certificate.all_checked);
    PNM_RECURSIVE_CHECK(!low_precision_certificate.gaussian_domain_holds);
}

void test_deterministic_randomized_fallback_grid_and_edges() {
    pnm::RecursiveSection5Policy policy = witness_policy();
    // The route remains installed and certified, but this test isolates the
    // exact schoolbook fallback over zero, unbalanced, threshold, and
    // randomized inputs.
    policy.base_case_bits = 2000U;
    pnm::RecursiveSection5Backend backend(std::move(policy));

    const std::vector<std::size_t> widths = {
        0U, 1U, 2U, 31U, 32U, 33U, 127U, 255U, 256U, 257U,
        511U, 800U, 864U, 865U, 1024U,
    };
    std::uint64_t seed = 0x9e3779b97f4a7c15ULL;
    for (std::size_t i = 0U; i < widths.size(); ++i) {
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const pnm::BigUInt lhs = deterministic_value(widths[i], seed);
        seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
        const std::size_t rhs_width = widths[(i * 7U + 3U) % widths.size()];
        const pnm::BigUInt rhs = deterministic_value(rhs_width, seed);
        check_exact(backend, lhs, rhs);
        const auto trace = backend.last_trace();
        PNM_RECURSIVE_CHECK(trace.dispatch_calls == 1U);
        PNM_RECURSIVE_CHECK(trace.root_requests == 1U);
        PNM_RECURSIVE_CHECK(trace.section5_attempted == 0U);
        PNM_RECURSIVE_CHECK(trace.fallback_calls == 1U);
        PNM_RECURSIVE_CHECK(trace.base_case_fallbacks == 1U);
        PNM_RECURSIVE_CHECK(
            trace.schoolbook_leaf_counters.multiplication_calls == 1U);
    }

    // Above the certified 864-bit no-wrap interval, the reason is size rather
    // than a failed Section-5 runtime attempt.
    pnm::RecursiveSection5Backend bounded(witness_policy());
    check_exact(
        bounded,
        deterministic_value(865U, 0xa4093822299f31d0ULL),
        deterministic_value(861U, 0x082efa98ec4e6c89ULL));
    const auto bounded_trace = bounded.last_trace();
    PNM_RECURSIVE_CHECK(bounded_trace.section5_attempted == 0U);
    PNM_RECURSIVE_CHECK(bounded_trace.no_route_fallbacks == 1U);
}

void test_actual_strictly_descending_recursive_call() {
    pnm::RecursiveSection5Backend backend(witness_policy());
    const pnm::BigUInt lhs = deterministic_value(
        800U, 0x452821e638d01377ULL);
    const pnm::BigUInt rhs = deterministic_value(
        797U, 0xbe5466cf34e90c6cULL);

    pnm::CostCounters counters;
    const pnm::BigUInt actual = backend.multiply(lhs, rhs, &counters);
    const pnm::BigUInt expected = pnm::BigUInt::multiply_schoolbook(lhs, rhs);
    PNM_RECURSIVE_CHECK(actual == expected);

    const pnm::RecursiveSection5Trace trace = backend.last_trace();
    PNM_RECURSIVE_CHECK(trace.root_requests == 1U);
    PNM_RECURSIVE_CHECK(trace.section5_attempted == 2U);
    PNM_RECURSIVE_CHECK(trace.section5_accepted == 2U);
    PNM_RECURSIVE_CHECK(trace.root_section5_accepted == 1U);
    PNM_RECURSIVE_CHECK(trace.recursive_section5_accepted == 1U);
    PNM_RECURSIVE_CHECK(trace.maximum_depth == 2U);
    PNM_RECURSIVE_CHECK(trace.maximum_section5_input_bits == 800U);
    PNM_RECURSIVE_CHECK(trace.minimum_observed_descent_bits > 0U);
    PNM_RECURSIVE_CHECK(
        trace.all_recursive_section5_calls_strictly_smaller);
    PNM_RECURSIVE_CHECK(trace.all_accepted_profiles_non_theorem);
    PNM_RECURSIVE_CHECK(
        !backend.policy().fallback_on_runtime_certificate_rejection);
    PNM_RECURSIVE_CHECK(trace.fallback_calls > 0U);
    PNM_RECURSIVE_CHECK(trace.schoolbook_leaf_counters.multiplication_calls > 0U);
    PNM_RECURSIVE_CHECK(trace.nonshrinking_fallbacks > 0U);
    PNM_RECURSIVE_CHECK(
        trace.depth_limit_fallbacks + trace.attempt_limit_fallbacks > 0U);
    PNM_RECURSIVE_CHECK(counters.multiplication_calls == 1U);
    PNM_RECURSIVE_CHECK(counters.recursive_calls == 1U);
    PNM_RECURSIVE_CHECK(counters.limb_multiplications > 0U);

    bool found_recursive_accept = false;
    std::size_t nested_lhs_bits = 0U;
    std::size_t nested_rhs_bits = 0U;
    for (const auto& event : trace.events) {
        if (event.role ==
                pnm::RecursiveSection5Role::section5_child_request &&
            event.outcome ==
                pnm::RecursiveSection5Outcome::section5_accepted) {
            PNM_RECURSIVE_CHECK(event.input_bits < event.parent_input_bits);
            PNM_RECURSIVE_CHECK(event.lhs_bits > 256U);
            PNM_RECURSIVE_CHECK(event.rhs_bits > 256U);
            PNM_RECURSIVE_CHECK(event.strict_descent_holds);
            PNM_RECURSIVE_CHECK(event.route_certificate_holds);
            PNM_RECURSIVE_CHECK(!event.theorem_profile);
            nested_lhs_bits = event.lhs_bits;
            nested_rhs_bits = event.rhs_bits;
            found_recursive_accept = true;
        }
    }
    PNM_RECURSIVE_CHECK(found_recursive_accept);

    // The exact accounting identity is independent of how many child calls
    // were rejected by depth, attempt, base-case, or nonshrinking guards.
    PNM_RECURSIVE_CHECK(
        trace.dispatch_calls == trace.section5_accepted + trace.fallback_calls);
    PNM_RECURSIVE_CHECK(
        trace.section5_attempted == trace.section5_accepted +
            trace.runtime_certificate_fallbacks);
    PNM_RECURSIVE_CHECK(
        trace.fallback_calls == trace.recorded_fallback_events +
            trace.omitted_fallback_events);
    PNM_RECURSIVE_CHECK(
        trace.recorded_fallback_events == trace.mandatory_fallback_events +
            trace.representative_fallback_events);
    PNM_RECURSIVE_CHECK(
        trace.representative_fallback_events <=
            backend.policy().maximum_representative_fallback_events);
    PNM_RECURSIVE_CHECK(
        trace.schoolbook_leaf_counters.multiplication_calls ==
            trace.fallback_calls);
    PNM_RECURSIVE_CHECK(
        trace.events.size() == trace.section5_attempted +
            trace.recorded_fallback_events);
    PNM_RECURSIVE_CHECK(
        trace.fallback_calls ==
        trace.base_case_fallbacks + trace.nonshrinking_fallbacks +
            trace.depth_limit_fallbacks + trace.attempt_limit_fallbacks +
            trace.no_route_fallbacks + trace.invalid_route_fallbacks +
            trace.theorem_profile_fallbacks +
            trace.resource_limit_fallbacks +
            trace.runtime_certificate_fallbacks);

    std::cout << "recursive witness: root=800x797 bits, child="
              << nested_lhs_bits << 'x' << nested_rhs_bits
              << " bits, dispatch=" << trace.dispatch_calls
              << ", attempted=" << trace.section5_attempted
              << ", accepted=" << trace.section5_accepted
              << ", fallback=" << trace.fallback_calls
              << ", recorded_fallback_events="
              << trace.recorded_fallback_events
              << " (mandatory=" << trace.mandatory_fallback_events
              << ", representative="
              << trace.representative_fallback_events << ')'
              << ", omitted_fallback_events="
              << trace.omitted_fallback_events
              << ", nonshrinking=" << trace.nonshrinking_fallbacks
              << ", depth_limit=" << trace.depth_limit_fallbacks
              << ", attempt_limit=" << trace.attempt_limit_fallbacks
              << '\n';
}

void test_policy_rejects_zero_descent() {
    pnm::RecursiveSection5Policy policy = witness_policy();
    policy.minimum_descent_bits = 0U;
    bool rejected = false;
    try {
        pnm::RecursiveSection5Backend backend(std::move(policy));
        (void)backend;
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    PNM_RECURSIVE_CHECK(rejected);
}

void test_resource_cap_precedes_expensive_residual_construction() {
    pnm::RecursiveSection5Policy policy = witness_policy();
    auto route = policy.routes.at(0U);
    route.profile.target_shape = {8U, 16U};
    route.profile.alpha = 2U;
    route.profile.precision = std::numeric_limits<std::size_t>::max();
    route.profile.chunk_bits = 8U;
    route.profile.name = "oversized-residual-route";
    route.residual_options = pnm::ResidualGaussianTensorOptions{
        .band_widths = {2U, 3U},
        .inverse_radius_budget_units = pnm::BigUInt(1U),
        .maximum_neumann_terms = 1U,
    };
    route.minimum_input_bits = 1U;
    route.maximum_input_bits = 144U;
    policy.routes = {std::move(route)};
    policy.base_case_bits = 0U;
    policy.maximum_precision = 336U;

    // Route certification now uses only bounded-size integer comparisons; it
    // never constructs 2^precision before the policy cap is consulted.
    pnm::RecursiveSection5Backend backend(std::move(policy));
    check_exact(
        backend,
        deterministic_value(100U, 0x3bd39e10cb0ef593ULL),
        deterministic_value(99U, 0xc0acf169b5f18a8cULL));
    const auto trace = backend.last_trace();
    PNM_RECURSIVE_CHECK(trace.section5_attempted == 0U);
    PNM_RECURSIVE_CHECK(trace.resource_limit_fallbacks == 1U);
}

}  // namespace

int main() {
    try {
        test_route_certificate_and_theorem_refusal();
        test_deterministic_randomized_fallback_grid_and_edges();
        test_actual_strictly_descending_recursive_call();
        test_policy_rejects_zero_descent();
        test_resource_cap_precedes_expensive_residual_construction();
        std::cout << "recursive Section-5 backend: 5/5 test groups passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "recursive Section-5 backend test failed: "
                  << error.what() << '\n';
        return 1;
    }
}
