#include "pnm/multiplier.hpp"

#include <exception>
#include <iostream>
#include <string_view>

namespace {

void usage(const char* argv0) {
    std::cerr << "Usage: " << argv0 << " [--decimal] <a> <b>\n"
              << "Default input/output is hexadecimal. --decimal selects decimal.\n";
}

}  // namespace

int main(int argc, char** argv) {
    bool decimal = false;
    int first = 1;
    if (argc >= 2 && std::string_view(argv[1]) == "--decimal") {
        decimal = true;
        first = 2;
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
        const pnm::BigUInt product = backend.multiply(lhs, rhs, &counters);
        std::cout << (decimal ? product.to_decimal() : product.to_hex()) << '\n';
        std::cerr << backend.name() << ": " << counters.summary() << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << '\n';
        return 1;
    }
}
