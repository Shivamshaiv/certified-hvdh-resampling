#pragma once

#include "pnm/integer_reduction.hpp"

#include <cstddef>
#include <cstdint>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace pnm {

// A route is deliberately explicit.  In particular, a route does not acquire
// theorem-profile status merely because it is used recursively: this backend
// refuses every profile for which theorem_profile is true.
struct RecursiveSection5Route {
    IntegerMultiplicationProfile profile;
    std::optional<ResidualGaussianTensorOptions> residual_options;
    std::size_t minimum_input_bits = 1U;
    // Zero means the exact no-wrap capacity derived from the profile.
    std::size_t maximum_input_bits = 0U;
};

struct RecursiveSection5RouteCertificate {
    std::size_t source_points = 0U;
    std::size_t target_points = 0U;
    std::size_t no_wrap_chunk_capacity = 0U;
    std::size_t no_wrap_input_capacity_bits = 0U;

    bool theorem_profile_is_false = false;
    bool shape_and_arithmetic_hold = false;
    bool gaussian_domain_holds = false;
    bool residual_options_match = false;
    bool input_interval_nonempty = false;
    bool all_checked = false;

    std::string failure;
};

// This is a conservative finite preflight of the public profile conditions,
// plus the non-theorem and no-wrap route bounds.  The callee's own validation
// remains authoritative.  This is not an asymptotic parameter theorem.
[[nodiscard]] RecursiveSection5RouteCertificate
certify_recursive_section5_route(const RecursiveSection5Route& route);

struct RecursiveSection5Policy {
    std::vector<RecursiveSection5Route> routes;
    // If either operand is at most this many bits, schoolbook is used.  This
    // also keeps large-by-small auxiliary products out of recursive Section 5.
    std::size_t base_case_bits = 256U;
    // Number of simultaneously active Section-5 frames.  A value of zero
    // disables Section 5 and sends every request to the fallback.
    std::size_t maximum_depth = 2U;
    // Counts invocations of multiply_via_section_5, including invocations
    // whose runtime certificate rejects and then fall back.
    std::size_t maximum_section5_attempts = 2U;
    std::size_t minimum_descent_bits = 1U;
    // Exact fallback counters are always retained.  Only this many ordinary
    // child-fallback event records are kept.  A root fallback and an attempted
    // Section-5 event later rejected at runtime are mandatory records and are
    // counted separately from this literal representative-event cap.
    std::size_t maximum_representative_fallback_events = 64U;

    // Disabled by default: a logic_error can indicate an implementation bug,
    // not merely a numerical certificate rejection.  Enabling this option
    // explicitly trades fail-closed diagnostics for an exact schoolbook result
    // plus a preserved runtime_failure string in the trace.
    bool fallback_on_runtime_certificate_rejection = false;

    // Finite resource guards.  A zero value disables all routes.
    std::size_t maximum_source_points = 1U << 20U;
    std::size_t maximum_target_points = 1U << 20U;
    std::size_t maximum_precision = 1U << 20U;
};

// A deliberately small T=64 configuration that exercises one genuine nested
// call on dense inputs near 800 bits.  It is only a finite integration witness;
// every contained profile has theorem_profile=false.
[[nodiscard]] RecursiveSection5Policy
executable_recursive_section5_policy();

enum class RecursiveSection5Role {
    root_request,
    section5_child_request,
};

enum class RecursiveSection5Outcome {
    section5_accepted,
    schoolbook_fallback,
};

enum class RecursiveSection5FallbackReason {
    none,
    zero_or_base_case,
    nonshrinking_child,
    depth_limit,
    attempt_limit,
    no_size_compatible_route,
    invalid_route,
    theorem_profile_forbidden,
    resource_limit,
    runtime_certificate_rejection,
};

[[nodiscard]] std::string_view to_string(RecursiveSection5Role role) noexcept;
[[nodiscard]] std::string_view to_string(RecursiveSection5Outcome outcome) noexcept;
[[nodiscard]] std::string_view to_string(
    RecursiveSection5FallbackReason reason) noexcept;

struct RecursiveSection5Event {
    RecursiveSection5Role role = RecursiveSection5Role::root_request;
    RecursiveSection5Outcome outcome =
        RecursiveSection5Outcome::schoolbook_fallback;
    RecursiveSection5FallbackReason fallback_reason =
        RecursiveSection5FallbackReason::none;
    std::size_t lhs_bits = 0U;
    std::size_t rhs_bits = 0U;
    std::size_t input_bits = 0U;
    std::size_t parent_input_bits = 0U;
    std::size_t active_depth_before_call = 0U;
    std::size_t route_index = 0U;
    std::string route_name;
    bool strict_descent_holds = true;
    bool route_certificate_holds = false;
    bool theorem_profile = false;
    std::string runtime_failure;
};

struct RecursiveSection5Trace {
    std::uint64_t dispatch_calls = 0U;
    std::uint64_t root_requests = 0U;
    std::uint64_t child_requests = 0U;
    std::uint64_t section5_attempted = 0U;
    std::uint64_t section5_accepted = 0U;
    std::uint64_t root_section5_accepted = 0U;
    std::uint64_t recursive_section5_accepted = 0U;
    std::uint64_t fallback_calls = 0U;
    std::uint64_t recorded_fallback_events = 0U;
    std::uint64_t mandatory_fallback_events = 0U;
    std::uint64_t representative_fallback_events = 0U;
    std::uint64_t omitted_fallback_events = 0U;

    std::uint64_t base_case_fallbacks = 0U;
    std::uint64_t nonshrinking_fallbacks = 0U;
    std::uint64_t depth_limit_fallbacks = 0U;
    std::uint64_t attempt_limit_fallbacks = 0U;
    std::uint64_t no_route_fallbacks = 0U;
    std::uint64_t invalid_route_fallbacks = 0U;
    std::uint64_t theorem_profile_fallbacks = 0U;
    std::uint64_t resource_limit_fallbacks = 0U;
    std::uint64_t runtime_certificate_fallbacks = 0U;

    std::size_t maximum_depth = 0U;
    std::size_t maximum_input_bits = 0U;
    std::size_t maximum_section5_input_bits = 0U;
    std::size_t minimum_observed_descent_bits = 0U;
    bool all_recursive_section5_calls_strictly_smaller = true;
    bool all_accepted_profiles_non_theorem = true;

    // Aggregate for every schoolbook leaf actually executed.  Recursive
    // Section-5 dispatches are counted above instead of being misclassified as
    // extra pointwise products in a caller's Proposition-3.4 ledger.  This is
    // exact for every successful call; checked aggregation throws rather than
    // return a wrapped counter.  Upstream phase-local CostCounters still carry
    // their documented uint64 capacity limitation.
    CostCounters schoolbook_leaf_counters;
    std::vector<RecursiveSection5Event> events;

    [[nodiscard]] std::string summary() const;
};

// A finite dispatcher that can call multiply_via_section_5 with itself as the
// MultiplicationBackend.  Calls are serialized because the public backend
// interface has no caller-owned recursion context; recursive_mutex preserves
// reentrancy while preventing traces from different roots from being mixed.
//
// This class is an executable recursion witness, not a theorem-profile
// implementation and not an O(n log n) complexity theorem.
class RecursiveSection5Backend final : public MultiplicationBackend {
public:
    explicit RecursiveSection5Backend(RecursiveSection5Policy policy);

    RecursiveSection5Backend(const RecursiveSection5Backend&) = delete;
    RecursiveSection5Backend& operator=(const RecursiveSection5Backend&) = delete;

    [[nodiscard]] BigUInt multiply(const BigUInt& lhs,
                                   const BigUInt& rhs,
                                   CostCounters* counters = nullptr) const override;
    [[nodiscard]] std::string_view name() const noexcept override {
        return "guarded-section5-self-recursive";
    }

    [[nodiscard]] RecursiveSection5Policy policy() const;
    [[nodiscard]] std::vector<RecursiveSection5RouteCertificate>
    route_certificates() const;
    [[nodiscard]] RecursiveSection5Trace last_trace() const;
    void clear_trace() const;

private:
    struct ActiveFrame {
        std::size_t input_bits = 0U;
        std::size_t route_index = 0U;
    };

    [[nodiscard]] BigUInt dispatch_locked(const BigUInt& lhs,
                                          const BigUInt& rhs,
                                          CostCounters* counters) const;
    [[nodiscard]] BigUInt fallback_locked(
        const BigUInt& lhs,
        const BigUInt& rhs,
        CostCounters* counters,
        RecursiveSection5Event event,
        std::optional<std::size_t> recorded_event_index,
        RecursiveSection5FallbackReason reason,
        std::string runtime_failure = {}) const;

    RecursiveSection5Policy policy_;
    std::vector<RecursiveSection5RouteCertificate> route_certificates_;
    SchoolbookBackend fallback_;

    mutable std::recursive_mutex mutex_;
    mutable std::vector<ActiveFrame> frames_;
    mutable RecursiveSection5Trace working_trace_;
    mutable RecursiveSection5Trace last_trace_;
};

}  // namespace pnm
