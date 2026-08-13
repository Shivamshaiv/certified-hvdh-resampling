#include "pnm/multiplier.hpp"

#include <limits>

namespace pnm {

BigUInt SchoolbookBackend::multiply(const BigUInt& lhs,
                                    const BigUInt& rhs,
                                    CostCounters* counters) const {
    if (counters != nullptr) {
        ++counters->multiplication_calls;
        const auto products = lhs.limb_count() * rhs.limb_count();
        counters->limb_multiplications += static_cast<std::uint64_t>(products);
        counters->limb_additions += static_cast<std::uint64_t>(products * 2U);
        counters->limb_reads_or_writes += static_cast<std::uint64_t>(products * 4U);
    }
    return BigUInt::multiply_schoolbook(lhs, rhs);
}

}  // namespace pnm
