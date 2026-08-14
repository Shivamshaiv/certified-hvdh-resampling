#include "pnm/synthetic_tensor.hpp"

#include <bit>
#include <limits>
#include <span>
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

// Input is a row-major rows-by-columns matrix.  Output is the column-major
// stream (equivalently a row-major columns-by-rows transpose).  Each recursive
// call reads contiguous tape intervals; each merge is one sequential scan per
// output column.  Exact writes: rows*columns*(1+log2(rows)).
[[nodiscard]] std::vector<SyntheticRingElement> transpose_rows_to_columns(
    std::span<const SyntheticRingElement> input,
    std::size_t rows,
    std::size_t columns,
    std::size_t& moves) {
    const std::size_t total = checked_multiply(rows, columns, "transpose size overflow");
    if (input.size() != total || rows == 0U || columns == 0U ||
        !std::has_single_bit(rows)) {
        throw std::invalid_argument("invalid sequential transpose dimensions");
    }
    if (rows == 1U) {
        moves = checked_add(moves, columns, "transpose move count overflow");
        return {input.begin(), input.end()};
    }

    const std::size_t half_rows = rows / 2U;
    const std::size_t half_size = checked_multiply(
        half_rows, columns, "transpose half size overflow");
    const auto left = transpose_rows_to_columns(
        input.first(half_size), half_rows, columns, moves);
    const auto right = transpose_rows_to_columns(
        input.subspan(half_size), half_rows, columns, moves);

    std::vector<SyntheticRingElement> output;
    output.reserve(total);
    for (std::size_t column = 0U; column < columns; ++column) {
        const std::size_t offset = checked_multiply(
            column, half_rows, "transpose merge offset overflow");
        output.insert(output.end(),
                      left.begin() + static_cast<std::ptrdiff_t>(offset),
                      left.begin() + static_cast<std::ptrdiff_t>(offset + half_rows));
        output.insert(output.end(),
                      right.begin() + static_cast<std::ptrdiff_t>(offset),
                      right.begin() + static_cast<std::ptrdiff_t>(offset + half_rows));
    }
    moves = checked_add(moves, total, "transpose move count overflow");
    return output;
}

// Inverse of transpose_rows_to_columns.  A sequential scan separates each
// column's upper/lower row halves; recursive outputs are then concatenated.
// Exact writes: rows*columns*(1+2*log2(rows)).
[[nodiscard]] std::vector<SyntheticRingElement> transpose_columns_to_rows(
    std::span<const SyntheticRingElement> input,
    std::size_t rows,
    std::size_t columns,
    std::size_t& moves) {
    const std::size_t total = checked_multiply(rows, columns, "inverse transpose size overflow");
    if (input.size() != total || rows == 0U || columns == 0U ||
        !std::has_single_bit(rows)) {
        throw std::invalid_argument("invalid inverse sequential transpose dimensions");
    }
    if (rows == 1U) {
        moves = checked_add(moves, columns, "inverse transpose move count overflow");
        return {input.begin(), input.end()};
    }

    const std::size_t half_rows = rows / 2U;
    const std::size_t half_size = checked_multiply(
        half_rows, columns, "inverse transpose half size overflow");
    std::vector<SyntheticRingElement> left;
    std::vector<SyntheticRingElement> right;
    left.reserve(half_size);
    right.reserve(half_size);
    for (std::size_t column = 0U; column < columns; ++column) {
        const std::size_t offset = checked_multiply(
            column, rows, "inverse transpose split offset overflow");
        left.insert(left.end(),
                    input.begin() + static_cast<std::ptrdiff_t>(offset),
                    input.begin() + static_cast<std::ptrdiff_t>(offset + half_rows));
        right.insert(right.end(),
                     input.begin() + static_cast<std::ptrdiff_t>(offset + half_rows),
                     input.begin() + static_cast<std::ptrdiff_t>(offset + rows));
    }
    moves = checked_add(moves, total, "inverse transpose move count overflow");

    auto left_rows = transpose_columns_to_rows(left, half_rows, columns, moves);
    auto right_rows = transpose_columns_to_rows(right, half_rows, columns, moves);
    left_rows.reserve(total);
    left_rows.insert(left_rows.end(),
                     std::make_move_iterator(right_rows.begin()),
                     std::make_move_iterator(right_rows.end()));
    moves = checked_add(moves, total, "inverse transpose move count overflow");
    return left_rows;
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
        << ", line_input_copies=" << line_input_ring_copies
        << ", line_output_moves=" << line_output_ring_moves
        << ", transpose_forward_moves=" << transpose_forward_ring_moves
        << ", transpose_inverse_moves=" << transpose_inverse_ring_moves
        << ", transpose_bound=" << transpose_ring_move_bound
        << ", transpose_certificate=" << (transpose_bound_holds ? "PASS" : "FAIL")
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
        .line_input_ring_copies = 0U,
        .line_output_ring_moves = 0U,
        .gather_ring_copies = 0U,
        .scatter_ring_moves = 0U,
        .transpose_forward_ring_moves = 0U,
        .transpose_inverse_ring_moves = 0U,
        .transpose_ring_move_bound = 0U,
        .transpose_bound_holds = false,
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
        const std::size_t axis_log = static_cast<std::size_t>(std::countr_zero(extent));
        const std::size_t block = checked_multiply(extent, stride, "axis block overflows size_t");
        const std::size_t outer_count = input.size() / block;
        local_trace.axis_log_sum = checked_add(
            local_trace.axis_log_sum, axis_log, "axis logarithm sum overflows size_t");

        for (std::size_t outer = 0U; outer < outer_count; ++outer) {
            const std::size_t outer_base = checked_multiply(
                outer, block, "tensor outer offset overflows size_t");
            const std::span<const SyntheticRingElement> block_span(
                data.data() + static_cast<std::ptrdiff_t>(outer_base), block);
            auto line_major = transpose_rows_to_columns(
                block_span, extent, stride, local_trace.transpose_forward_ring_moves);

            std::vector<SyntheticRingElement> transformed_line_major;
            transformed_line_major.reserve(block);
            for (std::size_t line_index = 0U; line_index < stride; ++line_index) {
                const std::size_t line_offset = checked_multiply(
                    line_index, extent, "line offset overflows size_t");
                std::vector<SyntheticRingElement> line(
                    line_major.begin() + static_cast<std::ptrdiff_t>(line_offset),
                    line_major.begin() + static_cast<std::ptrdiff_t>(line_offset + extent));
                local_trace.line_input_ring_copies = checked_add(
                    local_trace.line_input_ring_copies,
                    extent,
                    "line input copy count overflows size_t");

                SyntheticFftTrace line_trace;
                auto transformed = synthetic_fft_normalized(
                    line, inverse, counters, &line_trace);
                accumulate_one_dimensional_trace(local_trace, line_trace);
                transformed_line_major.insert(
                    transformed_line_major.end(),
                    std::make_move_iterator(transformed.begin()),
                    std::make_move_iterator(transformed.end()));
                local_trace.line_output_ring_moves = checked_add(
                    local_trace.line_output_ring_moves,
                    extent,
                    "line output move count overflows size_t");
            }

            auto restored = transpose_columns_to_rows(
                transformed_line_major,
                extent,
                stride,
                local_trace.transpose_inverse_ring_moves);
            for (std::size_t index = 0U; index < block; ++index) {
                data[outer_base + index] = std::move(restored[index]);
            }
        }
    }

    local_trace.gather_ring_copies = local_trace.line_input_ring_copies;
    local_trace.scatter_ring_moves = local_trace.line_output_ring_moves;
    const std::size_t three_logs = checked_multiply(
        3U, local_trace.axis_log_sum, "transpose logarithm bound overflow");
    const std::size_t two_axes = checked_multiply(
        2U, local_trace.axes, "transpose axis bound overflow");
    local_trace.transpose_ring_move_bound = checked_multiply(
        local_trace.total_points,
        checked_add(three_logs, two_axes, "transpose move factor overflow"),
        "transpose move bound overflow");
    const std::size_t actual_transpose_moves = checked_add(
        local_trace.transpose_forward_ring_moves,
        local_trace.transpose_inverse_ring_moves,
        "transpose move total overflow");
    local_trace.transpose_bound_holds =
        actual_transpose_moves <= local_trace.transpose_ring_move_bound;
    if (!local_trace.transpose_bound_holds) {
        throw std::logic_error("sequential transpose certificate failed");
    }

    local_trace.error_bound = {
        BigUInt(static_cast<std::uint64_t>(local_trace.axis_log_sum)), false};
    if (trace != nullptr) {
        *trace = local_trace;
    }
    return SyntheticTensor(input.shape(), std::move(data));
}

}  // namespace pnm
