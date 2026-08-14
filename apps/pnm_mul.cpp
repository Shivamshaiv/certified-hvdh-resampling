#include "pnm/integer_reduction.hpp"
#include "pnm/multiplier.hpp"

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
        << " [--decimal] [--section5-toy] <a> <b>\n"
        << "Default input/output is hexadecimal. --decimal selects decimal.\n"
        << "--section5-toy exercises the certified reduced Section-5 pipeline;\n"
        << "it is explicitly theorem_profile=false and accepts at most 144-bit inputs.\n";
}

}  // namespace

int main(int argc, char** argv) {
    bool decimal = false;
    bool section5_toy = false;
    int first = 1;
    while (first < argc && std::string_view(argv[first]).starts_with("--")) {
        const std::string_view option(argv[first]);
        if (option == "--decimal" && !decimal) {
            decimal = true;
        } else if (option == "--section5-toy" && !section5_toy) {
            section5_toy = true;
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
        if (section5_toy) {
            const pnm::IntegerMultiplicationProfile profile =
                pnm::executable_section_5_profile();
            if (profile.theorem_profile) {
                throw std::logic_error(
                    "section5-toy unexpectedly claims theorem_profile=true");
            }
            constexpr std::size_t maximum_supported_bits = 144U;
            const std::size_t input_bits = std::max(
                lhs.bit_length(), rhs.bit_length());
            if (input_bits > maximum_supported_bits) {
                throw std::invalid_argument(
                    "--section5-toy supports at most 144 bits per operand");
            }
            pnm::IntegerReductionTrace trace;
            product = pnm::multiply_via_section_5(
                lhs, rhs, profile, backend, &counters, &trace);
            if (!trace.reconstruction_certificate_holds ||
                trace.profile.theorem_profile) {
                throw std::logic_error(
                    "section5-toy reconstruction/profile postcondition failed");
            }
            std::cerr << "section5-toy theorem_profile=false: "
                      << trace.summary() << '\n';
        } else {
            product = backend.multiply(lhs, rhs, &counters);
        }
        std::cout << (decimal ? product.to_decimal() : product.to_hex()) << '\n';
        std::cerr << backend.name() << ": " << counters.summary() << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
