#pragma once

#include "pnm/fixed_complex.hpp"

#include <cstddef>
#include <vector>

namespace pnm {

[[nodiscard]] std::size_t tensor_size_checked(
    const std::vector<std::size_t>& shape,
    const char* description = "tensor size overflows size_t");

// Dense row-major tensor over the fixed dyadic complex grid.  The final axis is
// contiguous, which is the layout required by the Proposition 3.5 C^r -> R
// twisting isomorphism.
class ComplexTensor {
public:
    ComplexTensor(std::vector<std::size_t> shape,
                  std::vector<FixedComplex> values);

    [[nodiscard]] const std::vector<std::size_t>& shape() const noexcept {
        return shape_;
    }
    [[nodiscard]] std::size_t rank() const noexcept { return shape_.size(); }
    [[nodiscard]] std::size_t size() const noexcept { return values_.size(); }
    [[nodiscard]] std::size_t precision() const noexcept { return precision_; }
    [[nodiscard]] const std::vector<FixedComplex>& values() const noexcept {
        return values_;
    }
    [[nodiscard]] const FixedComplex& value(std::size_t index) const {
        return values_.at(index);
    }

    friend bool operator==(const ComplexTensor& lhs,
                           const ComplexTensor& rhs) noexcept = default;

private:
    std::vector<std::size_t> shape_;
    std::vector<FixedComplex> values_;
    std::size_t precision_ = 0U;
};

[[nodiscard]] FixedComplex conjugate(const FixedComplex& value);
[[nodiscard]] ComplexTensor conjugate(const ComplexTensor& value);

}  // namespace pnm
