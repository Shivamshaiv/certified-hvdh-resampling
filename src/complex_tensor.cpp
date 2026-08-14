#include "pnm/complex_tensor.hpp"

#include <limits>
#include <stdexcept>
#include <utility>

namespace pnm {

std::size_t tensor_size_checked(const std::vector<std::size_t>& shape,
                                const char* description) {
    if (shape.empty()) {
        throw std::invalid_argument("complex tensor must have positive rank");
    }
    std::size_t size = 1U;
    for (const std::size_t extent : shape) {
        if (extent == 0U) {
            throw std::invalid_argument("complex tensor extents must be positive");
        }
        if (size > std::numeric_limits<std::size_t>::max() / extent) {
            throw std::overflow_error(description);
        }
        size *= extent;
    }
    return size;
}

ComplexTensor::ComplexTensor(std::vector<std::size_t> shape,
                             std::vector<FixedComplex> values)
    : shape_(std::move(shape)), values_(std::move(values)) {
    const std::size_t expected = tensor_size_checked(shape_);
    if (values_.size() != expected) {
        throw std::invalid_argument("complex tensor value count does not match shape");
    }
    precision_ = values_.front().precision();
    for (const auto& value : values_) {
        if (value.precision() != precision_) {
            throw std::invalid_argument("complex tensor precisions do not match");
        }
    }
}

FixedComplex conjugate(const FixedComplex& value) {
    SignedBigInt imaginary = value.imag_scaled();
    imaginary.negate();
    return FixedComplex(value.precision(), value.real_scaled(), std::move(imaginary));
}

ComplexTensor conjugate(const ComplexTensor& value) {
    std::vector<FixedComplex> output;
    output.reserve(value.size());
    for (const auto& coordinate : value.values()) {
        output.push_back(conjugate(coordinate));
    }
    return ComplexTensor(value.shape(), std::move(output));
}

}  // namespace pnm
