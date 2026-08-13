#pragma once

#include "pnm/big_uint.hpp"

#include <cstdint>
#include <string>

namespace pnm {

struct ExactFraction64 {
    std::uint64_t numerator = 0;
    std::uint64_t denominator = 1;

    [[nodiscard]] std::string to_string() const;
    [[nodiscard]] long double approximate() const noexcept;
};

struct PaperConstantsReport {
    bool all_checked = false;
    std::string text;
};

class PaperConstants {
public:
    static constexpr std::uint32_t kBaselineDimension = 1729;
    static constexpr std::uint32_t kBaselineRecurrenceConstant = 1728;
    static constexpr std::uint32_t kChunkPrecisionMultiplier = 6;
    static constexpr std::uint32_t kMinimumChunkBits = 4096;
    static constexpr std::uint32_t kMinimumWorkingPrecision = 24576;

    [[nodiscard]] static BigUInt log2_base_case_threshold();
    [[nodiscard]] static ExactFraction64 normalized_contraction();
    [[nodiscard]] static PaperConstantsReport verify_baseline();
};

}  // namespace pnm
