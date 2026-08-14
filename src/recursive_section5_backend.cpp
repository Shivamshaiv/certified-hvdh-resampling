#include "pnm/recursive_section5_backend.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

thread_local const RecursiveSection5Backend* active_recursive_backend = nullptr;

class ActiveBackendGuard {
public:
    explicit ActiveBackendGuard(const RecursiveSection5Backend* backend) noexcept
        : previous_(active_recursive_backend) {
        active_recursive_backend = backend;
    }

    ~ActiveBackendGuard() { active_recursive_backend = previous_; }

    ActiveBackendGuard(const ActiveBackendGuard&) = delete;
    ActiveBackendGuard& operator=(const ActiveBackendGuard&) = delete;

private:
    const RecursiveSection5Backend* previous_;
};

[[nodiscard]] bool checked_multiply(std::size_t lhs,
                                    std::size_t rhs,
                                    std::size_t& result) noexcept {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        return false;
    }
    result = lhs * rhs;
    return true;
}

[[nodiscard]] bool tensor_size(const std::vector<std::size_t>& shape,
                               std::size_t& result) noexcept {
    result = 1U;
    for (const std::size_t extent : shape) {
        if (!checked_multiply(result, extent, result)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool pairwise_coprime(
    const std::vector<std::size_t>& shape) noexcept {
    for (std::size_t i = 0U; i < shape.size(); ++i) {
        for (std::size_t j = i + 1U; j < shape.size(); ++j) {
            if (std::gcd(shape[i], shape[j]) != 1U) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] BigUInt size_as_big(std::size_t value) {
    if constexpr (sizeof(std::size_t) > sizeof(std::uint64_t)) {
        if (value > static_cast<std::size_t>(
                        std::numeric_limits<std::uint64_t>::max())) {
            throw std::overflow_error("size_t does not fit BigUInt");
        }
    }
    return BigUInt(static_cast<std::uint64_t>(value));
}

void increment(std::uint64_t& value) {
    if (value == std::numeric_limits<std::uint64_t>::max()) {
        throw std::overflow_error("recursive Section-5 trace counter overflow");
    }
    ++value;
}

void checked_counter_add(std::uint64_t& destination,
                         std::uint64_t source) {
    if (source > std::numeric_limits<std::uint64_t>::max() - destination) {
        throw std::overflow_error(
            "recursive Section-5 CostCounters aggregation overflow");
    }
    destination += source;
}

void add_cost_checked(CostCounters& destination,
                      const CostCounters& source) {
    checked_counter_add(destination.multiplication_calls,
                        source.multiplication_calls);
    checked_counter_add(destination.limb_multiplications,
                        source.limb_multiplications);
    checked_counter_add(destination.limb_additions, source.limb_additions);
    checked_counter_add(destination.limb_reads_or_writes,
                        source.limb_reads_or_writes);
    checked_counter_add(destination.recursive_calls, source.recursive_calls);
    checked_counter_add(destination.fixed_point_rounds,
                        source.fixed_point_rounds);
}

void add_noncall_work(CostCounters* destination,
                      const CostCounters& source) {
    if (destination == nullptr) {
        return;
    }
    checked_counter_add(destination->limb_multiplications,
                        source.limb_multiplications);
    checked_counter_add(destination->limb_additions, source.limb_additions);
    checked_counter_add(destination->limb_reads_or_writes,
                        source.limb_reads_or_writes);
    checked_counter_add(destination->recursive_calls, source.recursive_calls);
    checked_counter_add(destination->fixed_point_rounds,
                        source.fixed_point_rounds);
}

void record_fallback_reason(RecursiveSection5Trace& trace,
                            RecursiveSection5FallbackReason reason) {
    switch (reason) {
        case RecursiveSection5FallbackReason::none:
            break;
        case RecursiveSection5FallbackReason::zero_or_base_case:
            increment(trace.base_case_fallbacks);
            break;
        case RecursiveSection5FallbackReason::nonshrinking_child:
            increment(trace.nonshrinking_fallbacks);
            break;
        case RecursiveSection5FallbackReason::depth_limit:
            increment(trace.depth_limit_fallbacks);
            break;
        case RecursiveSection5FallbackReason::attempt_limit:
            increment(trace.attempt_limit_fallbacks);
            break;
        case RecursiveSection5FallbackReason::no_size_compatible_route:
            increment(trace.no_route_fallbacks);
            break;
        case RecursiveSection5FallbackReason::invalid_route:
            increment(trace.invalid_route_fallbacks);
            break;
        case RecursiveSection5FallbackReason::theorem_profile_forbidden:
            increment(trace.theorem_profile_fallbacks);
            break;
        case RecursiveSection5FallbackReason::resource_limit:
            increment(trace.resource_limit_fallbacks);
            break;
        case RecursiveSection5FallbackReason::runtime_certificate_rejection:
            increment(trace.runtime_certificate_fallbacks);
            break;
    }
}

[[nodiscard]] std::size_t route_maximum_bits(
    const RecursiveSection5Route& route,
    const RecursiveSection5RouteCertificate& certificate) noexcept {
    if (route.maximum_input_bits == 0U) {
        return certificate.no_wrap_input_capacity_bits;
    }
    return std::min(route.maximum_input_bits,
                    certificate.no_wrap_input_capacity_bits);
}

}  // namespace

RecursiveSection5RouteCertificate certify_recursive_section5_route(
    const RecursiveSection5Route& route) {
    RecursiveSection5RouteCertificate certificate;
    certificate.theorem_profile_is_false = !route.profile.theorem_profile;
    if (!certificate.theorem_profile_is_false) {
        certificate.failure =
            "theorem_profile=true is forbidden in the finite recursive backend";
        return certificate;
    }

    const auto& source_shape = route.profile.source_shape;
    const auto& target_shape = route.profile.target_shape;
    const bool residual_matches =
        !route.residual_options.has_value() ||
        (route.residual_options->band_widths.size() == source_shape.size() &&
         route.residual_options->maximum_neumann_terms != 0U);
    certificate.residual_options_match = residual_matches;
    if (!residual_matches) {
        certificate.failure = "residual option rank or iteration cap is invalid";
        return certificate;
    }

    std::size_t twice_chunk_bits = 0U;
    if (source_shape.size() < 2U ||
        source_shape.size() != target_shape.size() ||
        route.profile.chunk_bits == 0U ||
        !checked_multiply(2U,
                          route.profile.chunk_bits,
                          twice_chunk_bits) ||
        route.profile.precision <= twice_chunk_bits ||
        route.profile.precision <= 100U ||
        route.profile.alpha < 2U || !pairwise_coprime(source_shape)) {
        certificate.failure = "basic Section-5 shape or scalar condition failed";
        return certificate;
    }

    std::size_t alpha_square = 0U;
    if (!checked_multiply(route.profile.alpha,
                          route.profile.alpha,
                          alpha_square) ||
        alpha_square >= route.profile.precision) {
        certificate.failure = "alpha square overflows or is not below precision";
        return certificate;
    }
    std::size_t twice_dimension = 0U;
    std::size_t gamma = 0U;
    if (!checked_multiply(2U, source_shape.size(), twice_dimension) ||
        !checked_multiply(twice_dimension, alpha_square, gamma) ||
        gamma > route.profile.precision) {
        certificate.failure = "gamma=2*d*alpha^2 exceeds precision";
        return certificate;
    }

    if (!tensor_size(source_shape, certificate.source_points) ||
        !tensor_size(target_shape, certificate.target_points)) {
        certificate.failure = "tensor size overflows size_t";
        return certificate;
    }

    bool gaussian = true;
    for (std::size_t axis = 0U; axis < source_shape.size(); ++axis) {
        const std::size_t source = source_shape[axis];
        const std::size_t target = target_shape[axis];
        if (source < 2U || source >= target || (source & 1U) == 0U ||
            target < 4U || !std::has_single_bit(target) ||
            static_cast<std::size_t>(std::bit_width(target)) >
                route.profile.precision ||
            target > target_shape.back() ||
            target_shape.back() % target != 0U ||
            std::gcd(source, target) != 1U) {
            certificate.failure = "an axis violates the Section-5 shape domain";
            return certificate;
        }

        if (route.residual_options.has_value()) {
            const std::size_t width =
                route.residual_options->band_widths[axis];
            const BigUInt decay_lhs = BigUInt::multiply_schoolbook(
                size_as_big(alpha_square), size_as_big(target - source));
            gaussian = gaussian && width <= (source - 1U) / 2U &&
                       decay_lhs >= size_as_big(source);
        } else {
            const BigUInt alpha_big = size_as_big(route.profile.alpha);
            BigUInt alpha_fourth = BigUInt::multiply_schoolbook(
                alpha_big, alpha_big);
            alpha_fourth = BigUInt::multiply_schoolbook(
                alpha_fourth, alpha_fourth);
            const BigUInt lhs = BigUInt::multiply_schoolbook(
                alpha_fourth, size_as_big(target - source));
            const BigUInt rhs = BigUInt::multiply_schoolbook(
                size_as_big(route.profile.precision), size_as_big(source));
            gaussian = gaussian && lhs > rhs;
        }
    }
    certificate.shape_and_arithmetic_hold = true;
    certificate.gaussian_domain_holds = gaussian;
    if (!gaussian) {
        certificate.failure = "Gaussian inverse domain failed";
        return certificate;
    }

    // For c=ceil(n/b), 2c-2<S holds exactly through
    // c=floor(S/2)+1 when S is odd (all accepted source axes are odd).
    certificate.no_wrap_chunk_capacity =
        certificate.source_points / 2U + 1U;
    if (!checked_multiply(certificate.no_wrap_chunk_capacity,
                          route.profile.chunk_bits,
                          certificate.no_wrap_input_capacity_bits)) {
        certificate.failure = "no-wrap bit capacity overflows size_t";
        return certificate;
    }

    const std::size_t maximum = route_maximum_bits(route, certificate);
    certificate.input_interval_nonempty =
        route.minimum_input_bits <= maximum;
    if (!certificate.input_interval_nonempty) {
        certificate.failure = "configured route interval is empty";
        return certificate;
    }

    certificate.all_checked = true;
    return certificate;
}

RecursiveSection5Policy executable_recursive_section5_policy() {
    return RecursiveSection5Policy{
        .routes = {RecursiveSection5Route{
            .profile = IntegerMultiplicationProfile{
                .source_shape = {5U, 7U},
                .target_shape = {8U, 8U},
                .alpha = 7U,
                .precision = 336U,
                .chunk_bits = 48U,
                .theorem_profile = false,
                .name = "finite-recursive-witness-5x7",
            },
            .residual_options = std::nullopt,
            .minimum_input_bits = 257U,
            .maximum_input_bits = 864U,
        }},
        .base_case_bits = 256U,
        .maximum_depth = 2U,
        .maximum_section5_attempts = 2U,
        .minimum_descent_bits = 1U,
        .maximum_representative_fallback_events = 64U,
        .fallback_on_runtime_certificate_rejection = false,
        .maximum_source_points = 35U,
        .maximum_target_points = 64U,
        .maximum_precision = 336U,
    };
}

std::string_view to_string(RecursiveSection5Role role) noexcept {
    switch (role) {
        case RecursiveSection5Role::root_request:
            return "root-request";
        case RecursiveSection5Role::section5_child_request:
            return "section5-child-request";
    }
    return "unknown-role";
}

std::string_view to_string(RecursiveSection5Outcome outcome) noexcept {
    switch (outcome) {
        case RecursiveSection5Outcome::section5_accepted:
            return "section5-accepted";
        case RecursiveSection5Outcome::schoolbook_fallback:
            return "schoolbook-fallback";
    }
    return "unknown-outcome";
}

std::string_view to_string(RecursiveSection5FallbackReason reason) noexcept {
    switch (reason) {
        case RecursiveSection5FallbackReason::none:
            return "none";
        case RecursiveSection5FallbackReason::zero_or_base_case:
            return "zero-or-base-case";
        case RecursiveSection5FallbackReason::nonshrinking_child:
            return "nonshrinking-child";
        case RecursiveSection5FallbackReason::depth_limit:
            return "depth-limit";
        case RecursiveSection5FallbackReason::attempt_limit:
            return "attempt-limit";
        case RecursiveSection5FallbackReason::no_size_compatible_route:
            return "no-size-compatible-route";
        case RecursiveSection5FallbackReason::invalid_route:
            return "invalid-route";
        case RecursiveSection5FallbackReason::theorem_profile_forbidden:
            return "theorem-profile-forbidden";
        case RecursiveSection5FallbackReason::resource_limit:
            return "resource-limit";
        case RecursiveSection5FallbackReason::runtime_certificate_rejection:
            return "runtime-certificate-rejection";
    }
    return "unknown-reason";
}

std::string RecursiveSection5Trace::summary() const {
    std::ostringstream out;
    out << "dispatch=" << dispatch_calls
        << ", attempted=" << section5_attempted
        << ", accepted=" << section5_accepted
        << ", recursive_accepted=" << recursive_section5_accepted
        << ", fallback=" << fallback_calls
        << ", fallback_events=" << recorded_fallback_events
        << " (mandatory=" << mandatory_fallback_events
        << ", representative=" << representative_fallback_events
        << "), omitted=" << omitted_fallback_events
        << ", max_depth=" << maximum_depth
        << ", strict_descent="
        << (all_recursive_section5_calls_strictly_smaller ? "PASS" : "FAIL")
        << ", non_theorem="
        << (all_accepted_profiles_non_theorem ? "PASS" : "FAIL");
    return out.str();
}

RecursiveSection5Backend::RecursiveSection5Backend(
    RecursiveSection5Policy policy)
    : policy_(std::move(policy)) {
    if (policy_.minimum_descent_bits == 0U) {
        throw std::invalid_argument(
            "recursive Section-5 minimum descent must be positive");
    }
    route_certificates_.reserve(policy_.routes.size());
    for (const auto& route : policy_.routes) {
        route_certificates_.push_back(certify_recursive_section5_route(route));
    }
}

RecursiveSection5Policy RecursiveSection5Backend::policy() const {
    const std::lock_guard<std::recursive_mutex> lock(mutex_);
    return policy_;
}

std::vector<RecursiveSection5RouteCertificate>
RecursiveSection5Backend::route_certificates() const {
    const std::lock_guard<std::recursive_mutex> lock(mutex_);
    return route_certificates_;
}

RecursiveSection5Trace RecursiveSection5Backend::last_trace() const {
    const std::lock_guard<std::recursive_mutex> lock(mutex_);
    return last_trace_;
}

void RecursiveSection5Backend::clear_trace() const {
    const std::lock_guard<std::recursive_mutex> lock(mutex_);
    if (!frames_.empty()) {
        throw std::logic_error(
            "cannot clear recursive Section-5 trace during an active call");
    }
    working_trace_ = {};
    last_trace_ = {};
}

BigUInt RecursiveSection5Backend::multiply(const BigUInt& lhs,
                                           const BigUInt& rhs,
                                           CostCounters* counters) const {
    // The root owns mutex_ for the complete recursion tree.  Self-recursive
    // calls on the same thread therefore bypass 10^6--10^8 redundant recursive
    // mutex acquisitions while retaining serialization between root calls.
    if (active_recursive_backend == this) {
        return dispatch_locked(lhs, rhs, counters);
    }
    const std::lock_guard<std::recursive_mutex> lock(mutex_);
    const ActiveBackendGuard active(this);
    const bool root = frames_.empty();
    if (root) {
        working_trace_ = {};
    }
    try {
        BigUInt result = dispatch_locked(lhs, rhs, counters);
        if (root) {
            if (!frames_.empty()) {
                throw std::logic_error(
                    "recursive Section-5 frame leaked after root completion");
            }
            last_trace_ = working_trace_;
        }
        return result;
    } catch (...) {
        if (root) {
            frames_.clear();
            last_trace_ = working_trace_;
        }
        throw;
    }
}

BigUInt RecursiveSection5Backend::fallback_locked(
    const BigUInt& lhs,
    const BigUInt& rhs,
    CostCounters* counters,
    RecursiveSection5Event event,
    std::optional<std::size_t> recorded_event_index,
    RecursiveSection5FallbackReason reason,
    std::string runtime_failure) const {
    increment(working_trace_.fallback_calls);
    record_fallback_reason(working_trace_, reason);
    event.outcome = RecursiveSection5Outcome::schoolbook_fallback;
    event.fallback_reason = reason;
    event.runtime_failure = std::move(runtime_failure);
    if (recorded_event_index.has_value()) {
        working_trace_.events.at(*recorded_event_index) = std::move(event);
        increment(working_trace_.recorded_fallback_events);
        increment(working_trace_.mandatory_fallback_events);
    } else if (event.role == RecursiveSection5Role::root_request) {
        working_trace_.events.push_back(std::move(event));
        increment(working_trace_.recorded_fallback_events);
        increment(working_trace_.mandatory_fallback_events);
    } else if (working_trace_.representative_fallback_events <
               policy_.maximum_representative_fallback_events) {
        working_trace_.events.push_back(std::move(event));
        increment(working_trace_.recorded_fallback_events);
        increment(working_trace_.representative_fallback_events);
    } else {
        increment(working_trace_.omitted_fallback_events);
    }

    CostCounters leaf;
    BigUInt result = fallback_.multiply(lhs, rhs, &leaf);
    add_cost_checked(working_trace_.schoolbook_leaf_counters, leaf);
    if (counters != nullptr) {
        add_cost_checked(*counters, leaf);
    }
    return result;
}

BigUInt RecursiveSection5Backend::dispatch_locked(
    const BigUInt& lhs,
    const BigUInt& rhs,
    CostCounters* counters) const {
    const std::size_t lhs_bits = lhs.bit_length();
    const std::size_t rhs_bits = rhs.bit_length();
    const std::size_t input_bits = std::max(lhs_bits, rhs_bits);
    const bool child = !frames_.empty();
    const std::size_t parent_bits = child ? frames_.back().input_bits : 0U;
    const bool strict_descent = !child ||
        (input_bits < parent_bits &&
         parent_bits - input_bits >= policy_.minimum_descent_bits);

    increment(working_trace_.dispatch_calls);
    if (child) {
        increment(working_trace_.child_requests);
    } else {
        increment(working_trace_.root_requests);
    }
    working_trace_.maximum_input_bits = std::max(
        working_trace_.maximum_input_bits, input_bits);
    RecursiveSection5Event event{
        .role = child ? RecursiveSection5Role::section5_child_request
                      : RecursiveSection5Role::root_request,
        .outcome = RecursiveSection5Outcome::schoolbook_fallback,
        .fallback_reason = RecursiveSection5FallbackReason::none,
        .lhs_bits = lhs_bits,
        .rhs_bits = rhs_bits,
        .input_bits = input_bits,
        .parent_input_bits = parent_bits,
        .active_depth_before_call = frames_.size(),
        .route_index = policy_.routes.size(),
        .route_name = {},
        .strict_descent_holds = strict_descent,
        .route_certificate_holds = false,
        .theorem_profile = false,
        .runtime_failure = {},
    };

    if (lhs_bits <= policy_.base_case_bits ||
        rhs_bits <= policy_.base_case_bits) {
        return fallback_locked(
            lhs,
            rhs,
            counters,
            std::move(event),
            std::nullopt,
            RecursiveSection5FallbackReason::zero_or_base_case);
    }
    // Descent is checked before depth and attempt caps so a trace exposes the
    // architectural nonshrinking calls even when another finite guard would
    // also reject them.
    if (!strict_descent) {
        return fallback_locked(
            lhs,
            rhs,
            counters,
            std::move(event),
            std::nullopt,
            RecursiveSection5FallbackReason::nonshrinking_child);
    }
    if (frames_.size() >= policy_.maximum_depth) {
        return fallback_locked(
            lhs,
            rhs,
            counters,
            std::move(event),
            std::nullopt,
            RecursiveSection5FallbackReason::depth_limit);
    }
    if (working_trace_.section5_attempted >=
        policy_.maximum_section5_attempts) {
        return fallback_locked(
            lhs,
            rhs,
            counters,
            std::move(event),
            std::nullopt,
            RecursiveSection5FallbackReason::attempt_limit);
    }

    std::optional<std::size_t> selected;
    bool saw_invalid = false;
    bool saw_theorem = false;
    bool saw_resource = false;
    bool saw_size = false;
    for (std::size_t index = 0U; index < policy_.routes.size(); ++index) {
        const auto& route = policy_.routes[index];
        const auto& certificate = route_certificates_[index];
        if (route.profile.theorem_profile) {
            saw_theorem = true;
            continue;
        }
        if (!certificate.all_checked) {
            saw_invalid = true;
            continue;
        }
        if (certificate.source_points > policy_.maximum_source_points ||
            certificate.target_points > policy_.maximum_target_points ||
            route.profile.precision > policy_.maximum_precision) {
            saw_resource = true;
            continue;
        }
        const std::size_t maximum = route_maximum_bits(route, certificate);
        if (input_bits < route.minimum_input_bits || input_bits > maximum) {
            saw_size = true;
            continue;
        }
        selected = index;
        break;
    }

    if (!selected.has_value()) {
        RecursiveSection5FallbackReason reason =
            RecursiveSection5FallbackReason::no_size_compatible_route;
        if (saw_resource) {
            reason = RecursiveSection5FallbackReason::resource_limit;
        } else if (saw_theorem) {
            reason = RecursiveSection5FallbackReason::theorem_profile_forbidden;
        } else if (saw_invalid) {
            reason = RecursiveSection5FallbackReason::invalid_route;
        } else if (saw_size) {
            reason = RecursiveSection5FallbackReason::no_size_compatible_route;
        }
        return fallback_locked(
            lhs, rhs, counters, std::move(event), std::nullopt, reason);
    }

    const std::size_t route_index = *selected;
    const auto& route = policy_.routes[route_index];
    event.route_index = route_index;
    event.route_name = route.profile.name;
    event.route_certificate_holds = route_certificates_[route_index].all_checked;
    event.theorem_profile = route.profile.theorem_profile;

    increment(working_trace_.section5_attempted);
    const std::size_t event_index = working_trace_.events.size();
    working_trace_.events.push_back(event);
    frames_.push_back(ActiveFrame{input_bits, route_index});
    working_trace_.maximum_depth = std::max(
        working_trace_.maximum_depth, frames_.size());
    working_trace_.maximum_section5_input_bits = std::max(
        working_trace_.maximum_section5_input_bits, input_bits);
    if (child) {
        const std::size_t descent = parent_bits - input_bits;
        if (working_trace_.minimum_observed_descent_bits == 0U) {
            working_trace_.minimum_observed_descent_bits = descent;
        } else {
            working_trace_.minimum_observed_descent_bits = std::min(
                working_trace_.minimum_observed_descent_bits, descent);
        }
    }

    CostCounters internal;
    try {
        const ResidualGaussianTensorOptions* residual =
            route.residual_options.has_value()
                ? &*route.residual_options
                : nullptr;
        BigUInt result = multiply_via_section_5(
            lhs,
            rhs,
            route.profile,
            *this,
            &internal,
            nullptr,
            residual);

        increment(working_trace_.section5_accepted);
        if (child) {
            increment(working_trace_.recursive_section5_accepted);
        } else {
            increment(working_trace_.root_section5_accepted);
        }
        working_trace_.all_recursive_section5_calls_strictly_smaller =
            working_trace_.all_recursive_section5_calls_strictly_smaller &&
            (!child || strict_descent);
        working_trace_.all_accepted_profiles_non_theorem =
            working_trace_.all_accepted_profiles_non_theorem &&
            !route.profile.theorem_profile;

        auto& completed_event = working_trace_.events.at(event_index);
        completed_event.outcome = RecursiveSection5Outcome::section5_accepted;
        completed_event.fallback_reason = RecursiveSection5FallbackReason::none;

        if (counters != nullptr) {
            checked_counter_add(counters->multiplication_calls, 1U);
            if (child) {
                checked_counter_add(counters->recursive_calls, 1U);
            }
            add_noncall_work(counters, internal);
        }
        // Keep the frame active until every potentially throwing trace/counter
        // update has completed.  Every catch path below then owns exactly one
        // pop and cannot double-pop a parent frame.
        frames_.pop_back();
        return result;
    } catch (const std::invalid_argument& error) {
        frames_.pop_back();
        if (!policy_.fallback_on_runtime_certificate_rejection) {
            throw;
        }
        add_noncall_work(counters, internal);
        return fallback_locked(
            lhs,
            rhs,
            counters,
            working_trace_.events.at(event_index),
            event_index,
            RecursiveSection5FallbackReason::runtime_certificate_rejection,
            error.what());
    } catch (const std::logic_error& error) {
        frames_.pop_back();
        if (!policy_.fallback_on_runtime_certificate_rejection) {
            throw;
        }
        add_noncall_work(counters, internal);
        return fallback_locked(
            lhs,
            rhs,
            counters,
            working_trace_.events.at(event_index),
            event_index,
            RecursiveSection5FallbackReason::runtime_certificate_rejection,
            error.what());
    } catch (...) {
        frames_.pop_back();
        throw;
    }
}

}  // namespace pnm
