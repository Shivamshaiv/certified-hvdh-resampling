#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

namespace pnm {

// Instrumentation for executable experiments.  These counters are not themselves
// a complexity proof; the proof ledger maps each counter family to a bit-cost
// bound.  They are useful for catching an accidental hidden host-bigint call or
// an unexpected extra transform.
struct CostCounters {
    std::uint64_t multiplication_calls = 0;
    std::uint64_t limb_multiplications = 0;
    std::uint64_t limb_additions = 0;
    std::uint64_t limb_reads_or_writes = 0;
    std::uint64_t recursive_calls = 0;
    std::uint64_t fixed_point_rounds = 0;

    void reset() noexcept { *this = {}; }
    [[nodiscard]] std::string summary() const;
};

}  // namespace pnm
