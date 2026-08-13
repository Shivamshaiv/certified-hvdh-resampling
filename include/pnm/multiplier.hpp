#pragma once

#include "pnm/big_uint.hpp"
#include "pnm/cost_model.hpp"

#include <string_view>

namespace pnm {

class MultiplicationBackend {
public:
    virtual ~MultiplicationBackend() = default;

    [[nodiscard]] virtual BigUInt multiply(const BigUInt& lhs,
                                           const BigUInt& rhs,
                                           CostCounters* counters = nullptr) const = 0;
    [[nodiscard]] virtual std::string_view name() const noexcept = 0;
};

class SchoolbookBackend final : public MultiplicationBackend {
public:
    [[nodiscard]] BigUInt multiply(const BigUInt& lhs,
                                   const BigUInt& rhs,
                                   CostCounters* counters = nullptr) const override;
    [[nodiscard]] std::string_view name() const noexcept override {
        return "self-contained-schoolbook";
    }
};

}  // namespace pnm
