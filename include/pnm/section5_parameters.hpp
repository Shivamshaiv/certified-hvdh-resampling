#pragma once

#include "pnm/big_uint.hpp"
#include "pnm/integer_reduction.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

struct Section5ParameterTrace {
    std::size_t n_bits = 0U;
    std::size_t dimension = 0U;
    std::size_t chunk_bits = 0U;
    std::size_t precision = 0U;
    std::size_t alpha = 0U;
    std::size_t gamma = 0U;
    std::size_t target_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t half_axes = 0U;
    std::size_t source_points = 0U;
    std::size_t sieve_limit = 0U;
    std::size_t primes_examined = 0U;

    bool target_interval_holds = false;
    bool ring_interval_holds = false;
    bool target_factorization_holds = false;
    bool prime_intervals_hold = false;
    bool primes_distinct = false;
    bool source_expansion_bound_holds = false;
    bool gaussian_hypotheses_hold = false;
    bool no_wrap_bound_holds = false;
    bool recursive_operand_smaller = false;
    bool all_checked = false;

    [[nodiscard]] std::string summary() const;
};

struct Section5ParameterPlan {
    IntegerMultiplicationProfile multiplication_profile;
    std::size_t n_bits = 0U;
    std::size_t dimension = 0U;
    std::size_t target_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t source_points = 0U;
    std::size_t recursive_operand_bits = 0U;
    Section5ParameterTrace certificate;
};

// Exact implementation of (5.1)--(5.12) for parameter sizes representable on
// the current host.  Prime selection is a literal Eratosthenes sieve followed
// by the rational interval tests from (5.10)--(5.11).
[[nodiscard]] Section5ParameterPlan select_section_5_parameters(
    std::size_t n_bits,
    std::size_t dimension);

struct Section5TheoremCertificate {
    std::size_t dimension = 0U;
    BigUInt log2_base_threshold;
    BigUInt minimum_chunk_bits;
    BigUInt minimum_precision;
    BigUInt prime_scale_exponent;
    BigUInt recurrence_numerator;
    BigUInt recurrence_denominator;

    bool chunk_threshold_holds = false;
    bool alpha_bound_holds = false;
    bool gamma_bound_holds = false;
    bool prime_interval_threshold_holds = false;
    bool prime_count_holds = false;
    bool source_expansion_bound_holds = false;
    bool recurrence_contraction_holds = false;
    bool recursive_operand_smaller = false;
    bool all_checked = false;

    [[nodiscard]] std::string summary() const;
};

// Symbolic/exact certificate for d=1729 and n >= 2^(d^12).  It avoids any
// floating-point comparison; all large inequalities are reduced to integer
// exponent or cross-multiplication checks.
[[nodiscard]] Section5TheoremCertificate verify_section_5_theorem_profile();

}  // namespace pnm
