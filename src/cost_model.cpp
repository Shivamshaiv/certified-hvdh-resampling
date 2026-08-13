#include "pnm/cost_model.hpp"

#include <sstream>

namespace pnm {

std::string CostCounters::summary() const {
    std::ostringstream out;
    out << "multiplication_calls=" << multiplication_calls
        << ", limb_multiplications=" << limb_multiplications
        << ", limb_additions=" << limb_additions
        << ", limb_reads_or_writes=" << limb_reads_or_writes
        << ", recursive_calls=" << recursive_calls
        << ", fixed_point_rounds=" << fixed_point_rounds;
    return out.str();
}

}  // namespace pnm
