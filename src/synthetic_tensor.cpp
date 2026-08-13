#include "pnm/synthetic_tensor.hpp"

#include <bit>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* description) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(description);
    }
    return lhs + rhs;
}

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* description) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(description);
    }
    return lhs * rhs;
}

[[nodiscard]] std::size_t shape_product(const std::vector<std::size_t>& shape) {
    if (shape.empty()) {
        throw std::invalid_argument("synthetic tensor must have positive rank");
    }
    std::size_t product = 1U;
    for (const std::size_t extent : shape) {
        if (extent == 0U) {
            throw std::invalid_argument("synthetic tensor extents must be positive");
        }
        product = checked_multiply(product, extent, "synthetic tensor size overflows size_t");
    }
    return product;
}

void verify_transform_shape(const SyntheticTensor& input) {
    const std::size_t r = input.ring_dimension();
    if (r < 2U || !std::has_single_bit(r)) {
        throw std::invalid_argument(
            "synthetic tensor ring dimension must be a power of two >= 2");
    }
    const std::size_t two_r = checked_multiply(2U, r, "2r overflows size_t");
    for (const std::size_t extent : input.shape()) {
        if (extent < 2U || !std::has_single_bit(extent) || extent > two_r ||
            two_r % extent != 0U) {
            throw std::invalid_argument(
                "every synthetic tensor axis must be a power-of-two divisor of 2r >= 2");
        }
    }
}

void accumulate_one_dimensional_trace(SyntheticTensorFftTrace& destination,
                                      const SyntheticFftTrace& source) {
    destination.axis_transform_calls = checked_add(
        destination.axis_transform_calls, 1U, "axis transform count overflows size_t");
    destination.butterflies = checked_add(
        destination.butterflies, source.butterflies, "butterfly count overflows size_t");
    destination.ring_half_operations = checked_add(destination.ring_half_operations,
                                                   source.ring_half_operations,
                                                   "ring half-operation count overflows size_t");
    destination.coordinate_half_rounds = checked_add(
        destination.coordinate_half_rounds,
        source.coordinate_half_rounds,
        "coordinate half-round count overflows size_t");
    destination.twiddle_rotations = checked_add(destination.twiddle_rotations,
                                                source.twiddle_rotations,
                                                "twiddle count overflows size_t");
    destination.twiddle_coefficient_moves = checked_add(
        destination.twiddle_coefficient_moves,
        source.twiddle_coefficient_moves,
        "twiddle coefficient-move count overflows size_t");
    destination.interleave_ring_moves = checked_add(
        destination.interleave_ring_moves,
        source.interleave_ring_moves,
        "interleave ring-move count overflows size_t");
}

}  // namespace

SyntheticTensor::SyntheticTensor(std::vector<std::size_t> shape,
                                 std::vector<SyntheticRingElement> values)
    : shape_(std::move(shape)), values_(std::move(values)) {
    const std::size_t expected_size = shape_product(shape_);
    if (values_.size() != expected_size) {
        throw std::invalid_argument("synthetic tensor value count does not match its shape");
    }
    precision_ = values_.front().precision();
    ring_dimension_ = values_.front().dimension();
    for (const auto& value : values_) {
        if (value.precision() != precision_ || value.dimension() != ring_dimension_) {
            throw std::invalid_argument("synthetic tensor values have incompatible shapes");
        }
    }
}

std::string SyntheticTensorFftTrace::summary() const {
    std::ostringstream out;
    out << "axes=" << axes << ", points=" << total_points << ", r=" << ring_dimension
        << ", p=" << precision << ", axis_log_sum=" << axis_log_sum
        << ", axis_transform_calls=" << axis_transform_calls
        << ", input_ring_copies=" << input_ring_copies
        << ", gather_ring_copies=" << gather_ring_copies
        << ", scatter_ring_moves=" << scatter_ring_moves
        << ", butterflies=" << butterflies
        << ", coordinate_half_rounds=" << coordinate_half_rounds
        << ", twiddle_coefficient_moves=" << twiddle_coefficient_moves
        << ", error=" << error_bound.to_string();
    return out.str();
}

SyntheticTensor synthetic_tensor_fft_normalized(const SyntheticTensor& input,
                                                 bool inverse,
                                                 CostCounters* counters,
                                                 SyntheticTensorFftTrace* trace) {
    verify_transform_shape(input);

    SyntheticTensorFftTrace local_trace{
        .axes = input.rank(),
        .total_points = input.size(),
        .ring_dimension = input.ring_dimension(),
        .precision = input.precision(),
        .axis_log_sum = 0U,
        .axis_transform_calls = 0U,
        .input_ring_copies = input.size(),
        .gather_ring_copies = 0U,
        .scatter_ring_moves = 0U,
        .butterflies = 0U,
        .ring_half_operations = 0U,
        .coordinate_half_rounds = 0U,
        .twiddle_rotations = 0U,
        .twiddle_coefficient_moves = 0U,
        .interleave_ring_moves = 0U,
        .error_bound = ErrorBound::exact_zero(),
    };

    std::vector<SyntheticRingElement> data = input.values();
    std::size_t stride = input.size();

    for (std::size_t axis = 0U; axis < input.rank(); ++axis) {
        const std::size_t extent = input.shape()[axis];
        stride /= extent;
        const std::size_t block = checked_multiply(extent, stride, "axis block overflows size_t");
        const std::size_t outer_count = input.size() / block;
        local_trace.axis_log_sum = checked_add(
            local_trace.axis_log_sum,
            static_cast<std::size_t>(std::countr_zero(extent)),
            "axis logarithm sum overflows size_t");

        for (std::size_t outer = 0U; outer < outer_count; ++outer) {
            const std::size_t outer_base = checked_multiply(
                outer, block, "tensor outer offset overflows size_t");
            for (std::size_t inner = 0U; inner < stride; ++inner) {
                std::vector<SyntheticRingElement> line;
                line.reserve(extent);
                for (std::size_t coordinate = 0U; coordinate < extent; ++coordinate) {
                    const std::size_t coordinate_offset = checked_multiply(
                        coordinate, stride, "tensor coordinate offset overflows size_t");
                    const std::size_t index = checked_add(
                        checked_add(outer_base,
                                    coordinate_offset,
                                    "tensor flat index overflows size_t"),
                        inner,
                        "tensor flat index overflows size_t");
                    line.push_back(data[index]);
                    local_trace.gather_ring_copies = checked_add(
                        local_trace.gather_ring_copies,
                        1U,
                        "gather count overflows size_t");
                }

                SyntheticFftTrace line_trace;
                auto transformed =
                    synthetic_fft_normalized(line, inverse, counters, &line_trace);
                accumulate_one_dimensional_trace(local_trace, line_trace);

                for (std::size_t coordinate = 0U; coordinate < extent; ++coordinate) {
                    const std::size_t coordinate_offset = checked_multiply(
                        coordinate, stride, "tensor coordinate offset overflows size_t");
                    const std::size_t index = checked_add(
                        checked_add(outer_base,
                                    coordinate_offset,
                                    "tensor flat index overflows size_t"),
                        inner,
                        "tensor flat index overflows size_t");
                    data[index] = std::move(transformed[coordinate]);
                    local_trace.scatter_ring_moves = checked_add(
                        local_trace.scatter_ring_moves,
                        1U,
                        "scatter count overflows size_t");
                }
            }
        }
    }

    local_trace.error_bound = {
        BigUInt(static_cast<std::uint64_t>(local_trace.axis_log_sum)), false};
    if (trace != nullptr) {
        *trace = local_trace;
    }
    return SyntheticTensor(input.shape(), std::move(data));
}

}  // namespace pnm
