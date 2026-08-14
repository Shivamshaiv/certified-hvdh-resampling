#include "pnm/integer_reduction.hpp"
#include "pnm/multiplier.hpp"
#include "pnm/recursive_section5_backend.hpp"

#include <algorithm>
#include <cstddef>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {

void usage(const char* argv0) {
    std::cerr
        << "Usage: " << argv0
        << " [--decimal] [--section5-toy|--section5-residual|"
           "--section5-recursive] <a> <b>\n"
        << "Default input/output is hexadecimal. --decimal selects decimal.\n"
        << "--section5-toy exercises the certified reduced Section-5 pipeline;\n"
        << "it is explicitly theorem_profile=false and accepts at most 144-bit inputs.\n"
        << "--section5-residual runs the same complete reduction with the\n"
        << "residual-certified relaxed Gaussian inverse; it is also not a theorem profile.\n"
        << "--section5-recursive runs a guarded finite self-recursive Section-5\n"
        << "witness through 864 bits; every route is theorem_profile=false.\n";
}

}  // namespace

int main(int argc, char** argv) {
    bool decimal = false;
    bool section5_toy = false;
    bool section5_residual = false;
    bool section5_recursive = false;
    int first = 1;
    while (first < argc && std::string_view(argv[first]).starts_with("--")) {
        const std::string_view option(argv[first]);
        if (option == "--decimal" && !decimal) {
            decimal = true;
        } else if (option == "--section5-toy" &&
                   !section5_toy && !section5_residual && !section5_recursive) {
            section5_toy = true;
        } else if (option == "--section5-residual" &&
                   !section5_residual && !section5_toy && !section5_recursive) {
            section5_residual = true;
        } else if (option == "--section5-recursive" &&
                   !section5_recursive && !section5_toy && !section5_residual) {
            section5_recursive = true;
        } else {
            usage(argv[0]);
            return 2;
        }
        ++first;
    }
    if (argc - first != 2) {
        usage(argv[0]);
        return 2;
    }

    try {
        const pnm::BigUInt lhs = decimal ? pnm::BigUInt::from_decimal(argv[first])
                                         : pnm::BigUInt::from_hex(argv[first]);
        const pnm::BigUInt rhs = decimal ? pnm::BigUInt::from_decimal(argv[first + 1])
                                         : pnm::BigUInt::from_hex(argv[first + 1]);
        pnm::SchoolbookBackend backend;
        pnm::CostCounters counters;
        pnm::BigUInt product;
        std::string_view backend_name = backend.name();
        if (section5_recursive) {
            constexpr std::size_t maximum_supported_bits = 864U;
            const std::size_t input_bits = std::max(
                lhs.bit_length(), rhs.bit_length());
            if (input_bits > maximum_supported_bits) {
                throw std::invalid_argument(
                    "finite recursive Section-5 witness supports at most 864 bits per operand");
            }
            pnm::RecursiveSection5Backend recursive_backend(
                pnm::executable_recursive_section5_policy());
            product = recursive_backend.multiply(lhs, rhs, &counters);
            const pnm::RecursiveSection5Trace trace =
                recursive_backend.last_trace();
            if (!trace.all_recursive_section5_calls_strictly_smaller ||
                !trace.all_accepted_profiles_non_theorem) {
                throw std::logic_error(
                    "finite recursive Section-5 trace postcondition failed");
            }
            backend_name = recursive_backend.name();
            std::cerr << "section5-recursive theorem_profile=false: "
                      << trace.summary() << '\n';
        } else if (section5_toy || section5_residual) {
            const pnm::IntegerMultiplicationProfile profile =
                section5_residual
                    ? pnm::executable_section_5_residual_profile()
                    : pnm::executable_section_5_profile();
            if (profile.theorem_profile) {
                throw std::logic_error(
                    "reduced Section-5 mode unexpectedly claims theorem_profile=true");
            }
            constexpr std::size_t maximum_supported_bits = 144U;
            const std::size_t input_bits = std::max(
                lhs.bit_length(), rhs.bit_length());
            if (input_bits > maximum_supported_bits) {
                throw std::invalid_argument(
                    "reduced Section-5 modes support at most 144 bits per operand");
            }
            pnm::IntegerReductionTrace trace;
            if (section5_residual) {
                const pnm::ResidualGaussianTensorOptions options =
                    pnm::executable_section_5_residual_options();
                product = pnm::multiply_via_section_5(
                    lhs,
                    rhs,
                    profile,
                    backend,
                    &counters,
                    &trace,
                    &options);
                if (!trace.convolution.residual_gaussian_inverse_used) {
                    throw std::logic_error(
                        "section5-residual failed to use the certified inverse");
                }
            } else {
                product = pnm::multiply_via_section_5(
                    lhs, rhs, profile, backend, &counters, &trace);
            }
            if (!trace.reconstruction_certificate_holds ||
                trace.profile.theorem_profile) {
                throw std::logic_error(
                    "reduced Section-5 reconstruction/profile postcondition failed");
            }
            std::cerr << (section5_residual
                              ? "section5-residual theorem_profile=false: "
                              : "section5-toy theorem_profile=false: ")
                      << trace.summary() << '\n';
        } else {
            product = backend.multiply(lhs, rhs, &counters);
        }
        std::cout << (decimal ? product.to_decimal() : product.to_hex()) << '\n';
        std::cerr << backend_name << ": " << counters.summary() << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
