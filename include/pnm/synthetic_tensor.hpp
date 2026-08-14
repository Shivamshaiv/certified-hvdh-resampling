#pragma once

#include "pnm/synthetic_fft.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace pnm {

// A dense row-major tensor with values in R~_o, where
// R = C[y]/(y^r + 1).  The last axis is contiguous.
class SyntheticTensor {
public:
    SyntheticTensor(std::vector<std::size_t> shape,
                    std::vector<SyntheticRingElement> values);

    [[nodiscard]] const std::vector<std::size_t>& shape() const noexcept { return shape_; }
    [[nodiscard]] std::size_t rank() const noexcept { return shape_.size(); }
    [[nodiscard]] std::size_t size() const noexcept { return values_.size(); }
    [[nodiscard]] std::size_t precision() const noexcept { return precision_; }
    [[nodiscard]] std::size_t ring_dimension() const noexcept { return ring_dimension_; }
    [[nodiscard]] const std::vector<SyntheticRingElement>& values() const noexcept {
        return values_;
    }
    [[nodiscard]] const SyntheticRingElement& value(std::size_t flat_index) const {
        return values_.at(flat_index);
    }

    friend bool operator==(const SyntheticTensor& lhs,
                           const SyntheticTensor& rhs) noexcept = default;

private:
    std::vector<std::size_t> shape_;
    std::vector<SyntheticRingElement> values_;
    std::size_t precision_ = 0U;
    std::size_t ring_dimension_ = 0U;
};

struct SyntheticTensorFftTrace {
    std::size_t axes = 0U;
    std::size_t total_points = 0U;
    std::size_t ring_dimension = 0U;
    std::size_t precision = 0U;
    std::size_t axis_log_sum = 0U;
    std::size_t axis_transform_calls = 0U;

    std::size_t input_ring_copies = 0U;
    // Contiguous line extraction/insertion after sequential transposition.
    // The legacy gather/scatter names are retained as exact aliases so older
    // trace consumers continue to work.
    std::size_t line_input_ring_copies = 0U;
    std::size_t line_output_ring_moves = 0U;
    std::size_t gather_ring_copies = 0U;
    std::size_t scatter_ring_moves = 0U;

    // Explicit stable tape transpositions.  No random-access gather/scatter is
    // hidden in the Proposition 3.3 implementation.
    std::size_t transpose_forward_ring_moves = 0U;
    std::size_t transpose_inverse_ring_moves = 0U;
    std::size_t transpose_ring_move_bound = 0U;
    bool transpose_bound_holds = false;

    std::size_t butterflies = 0U;
    std::size_t ring_half_operations = 0U;
    std::size_t coordinate_half_rounds = 0U;
    std::size_t twiddle_rotations = 0U;
    std::size_t twiddle_coefficient_moves = 0U;
    std::size_t interleave_ring_moves = 0U;
    ErrorBound error_bound = ErrorBound::exact_zero();

    [[nodiscard]] std::string summary() const;
};

// Proposition 3.3: apply the normalized synthetic DFT along every row-major
// tensor axis.  Axis lines are exposed by recursive stable transpositions made
// solely of sequential scans, then restored by the inverse transposition.
//
// Preconditions from the paper: every axis length is a power of two in
// {2, 4, ..., 2r}, and every input coordinate belongs to the closed complex
// unit disc.  Shape and divisibility are checked here; the unit-ball condition
// is carried by the caller's proof contract.
[[nodiscard]] SyntheticTensor synthetic_tensor_fft_normalized(
    const SyntheticTensor& input,
    bool inverse = false,
    CostCounters* counters = nullptr,
    SyntheticTensorFftTrace* trace = nullptr);

}  // namespace pnm
