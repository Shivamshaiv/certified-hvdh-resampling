#include "pnm/gaussian_resampling.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pnm {
namespace {

[[nodiscard]] std::size_t checked_add(std::size_t lhs,
                                      std::size_t rhs,
                                      const char* message) {
    if (rhs > std::numeric_limits<std::size_t>::max() - lhs) {
        throw std::overflow_error(message);
    }
    return lhs + rhs;
}

[[nodiscard]] std::size_t checked_multiply(std::size_t lhs,
                                           std::size_t rhs,
                                           const char* message) {
    if (lhs != 0U && rhs > std::numeric_limits<std::size_t>::max() / lhs) {
        throw std::overflow_error(message);
    }
    return lhs * rhs;
}

[[nodiscard]] BigUInt ceil_div_big(const BigUInt& numerator,
                                   const BigUInt& denominator) {
    if (denominator.is_zero()) {
        throw std::domain_error("Gaussian tensor certificate division by zero");
    }
    auto [quotient, remainder] = BigUInt::div_mod(numerator, denominator);
    if (!remainder.is_zero()) {
        quotient.add_small(1U);
    }
    return quotient;
}

void maximize_error(ErrorBound& aggregate, const ErrorBound& value) {
    if (aggregate.units < value.units) {
        aggregate = value;
    } else if (aggregate.units == value.units) {
        // The maximum of two equal numerical bounds is strict only when both
        // constituent bounds are strict.  If aggregate is already larger,
        // its own strictness is the only relevant one.
        aggregate.strict = aggregate.strict && value.strict;
    }
}

[[nodiscard]] std::vector<std::size_t> decode_index(
    std::size_t flat,
    const std::vector<std::size_t>& shape) {
    std::vector<std::size_t> coordinates(shape.size());
    for (std::size_t axis = shape.size(); axis-- > 0U;) {
        coordinates[axis] = flat % shape[axis];
        flat /= shape[axis];
    }
    return coordinates;
}

[[nodiscard]] std::size_t encode_index(
    const std::vector<std::size_t>& coordinates,
    const std::vector<std::size_t>& shape) {
    if (coordinates.size() != shape.size()) {
        throw std::invalid_argument("tensor coordinate rank mismatch");
    }
    std::size_t flat = 0U;
    for (std::size_t axis = 0U; axis < shape.size(); ++axis) {
        flat = checked_add(
            checked_multiply(flat, shape[axis], "tensor index overflow"),
            coordinates[axis],
            "tensor index overflow");
    }
    return flat;
}

struct LabeledValue {
    std::size_t label = 0U;
    FixedComplex value{0U, SignedBigInt{}, SignedBigInt{}};
};

[[nodiscard]] std::vector<LabeledValue> merge_sort(
    std::vector<LabeledValue> input,
    std::size_t& comparisons,
    std::size_t& moves) {
    if (input.size() <= 1U) {
        moves = checked_add(moves, input.size(), "layout move overflow");
        return input;
    }
    const std::size_t middle = input.size() / 2U;
    std::vector<LabeledValue> left(
        std::make_move_iterator(input.begin()),
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)));
    std::vector<LabeledValue> right(
        std::make_move_iterator(input.begin() + static_cast<std::ptrdiff_t>(middle)),
        std::make_move_iterator(input.end()));
    left = merge_sort(std::move(left), comparisons, moves);
    right = merge_sort(std::move(right), comparisons, moves);
    std::vector<LabeledValue> output;
    output.reserve(input.size());
    std::size_t i = 0U;
    std::size_t j = 0U;
    while (i < left.size() && j < right.size()) {
        ++comparisons;
        if (left[i].label <= right[j].label) {
            output.push_back(std::move(left[i++]));
        } else {
            output.push_back(std::move(right[j++]));
        }
        ++moves;
    }
    while (i < left.size()) {
        output.push_back(std::move(left[i++]));
        ++moves;
    }
    while (j < right.size()) {
        output.push_back(std::move(right[j++]));
        ++moves;
    }
    return output;
}

struct ExposedAxis {
    std::vector<std::size_t> shape;
    std::vector<FixedComplex> values;
};

[[nodiscard]] ExposedAxis expose_axis(
    const std::vector<std::size_t>& shape,
    const std::vector<FixedComplex>& values,
    std::size_t axis,
    GaussianTensorTrace& trace) {
    if (axis >= shape.size() || values.size() != tensor_size_checked(shape)) {
        throw std::invalid_argument("invalid tensor axis exposure");
    }
    std::vector<std::size_t> exposed_shape;
    exposed_shape.reserve(shape.size());
    for (std::size_t current = 0U; current < shape.size(); ++current) {
        if (current != axis) {
            exposed_shape.push_back(shape[current]);
        }
    }
    exposed_shape.push_back(shape[axis]);

    std::vector<LabeledValue> records;
    records.reserve(values.size());
    for (std::size_t flat = 0U; flat < values.size(); ++flat) {
        const auto old_coordinates = decode_index(flat, shape);
        std::vector<std::size_t> new_coordinates;
        new_coordinates.reserve(shape.size());
        for (std::size_t current = 0U; current < shape.size(); ++current) {
            if (current != axis) {
                new_coordinates.push_back(old_coordinates[current]);
            }
        }
        new_coordinates.push_back(old_coordinates[axis]);
        records.push_back(LabeledValue{
            encode_index(new_coordinates, exposed_shape), values[flat]});
    }
    records = merge_sort(
        std::move(records),
        trace.layout_sort_comparisons,
        trace.layout_sort_moves);
    std::vector<FixedComplex> output;
    output.reserve(values.size());
    for (std::size_t index = 0U; index < records.size(); ++index) {
        if (records[index].label != index) {
            throw std::logic_error("axis exposure labels are not a bijection");
        }
        output.push_back(std::move(records[index].value));
        ++trace.layout_sort_moves;
    }
    return ExposedAxis{std::move(exposed_shape), std::move(output)};
}

[[nodiscard]] ExposedAxis restore_axis(
    const std::vector<std::size_t>& exposed_shape,
    const std::vector<FixedComplex>& values,
    std::size_t original_axis,
    GaussianTensorTrace& trace) {
    if (exposed_shape.empty() || original_axis >= exposed_shape.size() ||
        values.size() != tensor_size_checked(exposed_shape)) {
        throw std::invalid_argument("invalid tensor axis restoration");
    }
    std::vector<std::size_t> restored_shape(exposed_shape.size());
    const std::size_t axis_extent = exposed_shape.back();
    std::size_t cursor = 0U;
    for (std::size_t axis = 0U; axis < restored_shape.size(); ++axis) {
        if (axis == original_axis) {
            restored_shape[axis] = axis_extent;
        } else {
            restored_shape[axis] = exposed_shape[cursor++];
        }
    }

    std::vector<LabeledValue> records;
    records.reserve(values.size());
    for (std::size_t flat = 0U; flat < values.size(); ++flat) {
        const auto exposed_coordinates = decode_index(flat, exposed_shape);
        std::vector<std::size_t> restored_coordinates(restored_shape.size());
        cursor = 0U;
        for (std::size_t axis = 0U; axis < restored_shape.size(); ++axis) {
            if (axis == original_axis) {
                restored_coordinates[axis] = exposed_coordinates.back();
            } else {
                restored_coordinates[axis] = exposed_coordinates[cursor++];
            }
        }
        records.push_back(LabeledValue{
            encode_index(restored_coordinates, restored_shape), values[flat]});
    }
    records = merge_sort(
        std::move(records),
        trace.layout_sort_comparisons,
        trace.layout_sort_moves);
    std::vector<FixedComplex> output;
    output.reserve(values.size());
    for (std::size_t index = 0U; index < records.size(); ++index) {
        if (records[index].label != index) {
            throw std::logic_error("axis restoration labels are not a bijection");
        }
        output.push_back(std::move(records[index].value));
        ++trace.layout_sort_moves;
    }
    return ExposedAxis{std::move(restored_shape), std::move(output)};
}

void accumulate_map_trace(GaussianMapTrace& aggregate,
                          const GaussianMapTrace& value,
                          bool first) {
    if (first) {
        aggregate = value;
        return;
    }
    aggregate.gaussian_weights = checked_add(
        aggregate.gaussian_weights, value.gaussian_weights, "Gaussian weight trace overflow");
    aggregate.complex_products = checked_add(
        aggregate.complex_products, value.complex_products, "Gaussian product trace overflow");
    aggregate.exact_coordinate_additions = checked_add(
        aggregate.exact_coordinate_additions,
        value.exact_coordinate_additions,
        "Gaussian addition trace overflow");
    aggregate.tape_head_moves = checked_add(
        aggregate.tape_head_moves, value.tape_head_moves, "Gaussian tape trace overflow");
    aggregate.tape_head_move_bound = checked_add(
        aggregate.tape_head_move_bound,
        value.tape_head_move_bound,
        "Gaussian tape-bound trace overflow");
    aggregate.permutation_sort_comparisons = checked_add(
        aggregate.permutation_sort_comparisons,
        value.permutation_sort_comparisons,
        "Gaussian sort trace overflow");
    aggregate.permutation_sort_moves = checked_add(
        aggregate.permutation_sort_moves,
        value.permutation_sort_moves,
        "Gaussian sort trace overflow");
    aggregate.maximum_exp_taylor_terms = std::max(
        aggregate.maximum_exp_taylor_terms, value.maximum_exp_taylor_terms);
    aggregate.maximum_exp_temporary_bits = std::max(
        aggregate.maximum_exp_temporary_bits, value.maximum_exp_temporary_bits);
    aggregate.parameter_certificate_holds =
        aggregate.parameter_certificate_holds && value.parameter_certificate_holds;
    aggregate.source_tail_certificate_holds =
        aggregate.source_tail_certificate_holds && value.source_tail_certificate_holds;
    aggregate.source_term_count_certificate_holds =
        aggregate.source_term_count_certificate_holds &&
        value.source_term_count_certificate_holds;
    aggregate.source_exponential_certificates_hold =
        aggregate.source_exponential_certificates_hold &&
        value.source_exponential_certificates_hold;
    aggregate.source_error_certificate_holds =
        aggregate.source_error_certificate_holds &&
        value.source_error_certificate_holds;
    aggregate.source_map_norm_certificate_holds =
        aggregate.source_map_norm_certificate_holds &&
        value.source_map_norm_certificate_holds;
    aggregate.source_error_implies_16p =
        aggregate.source_error_implies_16p &&
        value.source_error_implies_16p;
    aggregate.inverse_tail_certificate_holds =
        aggregate.inverse_tail_certificate_holds && value.inverse_tail_certificate_holds;
    aggregate.neumann_tail_certificate_holds =
        aggregate.neumann_tail_certificate_holds && value.neumann_tail_certificate_holds;
    aggregate.residual_inverse_used =
        aggregate.residual_inverse_used || value.residual_inverse_used;
    aggregate.inverse_solution_certificate_holds =
        aggregate.inverse_solution_certificate_holds &&
        value.inverse_solution_certificate_holds;
    aggregate.half_candidate_in_unit_disk =
        aggregate.half_candidate_in_unit_disk &&
        value.half_candidate_in_unit_disk;
    aggregate.diagonal_weight_certificate_holds =
        aggregate.diagonal_weight_certificate_holds &&
        value.diagonal_weight_certificate_holds;
    aggregate.map_norm_certificate_holds =
        aggregate.map_norm_certificate_holds && value.map_norm_certificate_holds;
    aggregate.tape_bound_holds =
        aggregate.tape_bound_holds && value.tape_bound_holds;
    aggregate.complete_tape_cost_certificate_holds =
        aggregate.complete_tape_cost_certificate_holds &&
        value.complete_tape_cost_certificate_holds;
    aggregate.all_outputs_in_unit_disk =
        aggregate.all_outputs_in_unit_disk && value.all_outputs_in_unit_disk;
    aggregate.maximum_source_retained_terms = std::max(
        aggregate.maximum_source_retained_terms,
        value.maximum_source_retained_terms);
    aggregate.maximum_source_coefficient_error_units = std::max(
        aggregate.maximum_source_coefficient_error_units,
        value.maximum_source_coefficient_error_units);
    aggregate.maximum_source_product_rounding_error_units = std::max(
        aggregate.maximum_source_product_rounding_error_units,
        value.maximum_source_product_rounding_error_units);
    aggregate.source_tail_error_units = std::max(
        aggregate.source_tail_error_units, value.source_tail_error_units);
    aggregate.source_map_norm_upper_units = std::max(
        aggregate.source_map_norm_upper_units,
        value.source_map_norm_upper_units);
    aggregate.inverse_solution_error_units = std::max(
        aggregate.inverse_solution_error_units,
        value.inverse_solution_error_units);
    aggregate.half_inverse_error_units = std::max(
        aggregate.half_inverse_error_units,
        value.half_inverse_error_units);
    aggregate.half_candidate_norm_units = std::max(
        aggregate.half_candidate_norm_units,
        value.half_candidate_norm_units);
    aggregate.maximum_diagonal_weight_units = std::max(
        aggregate.maximum_diagonal_weight_units,
        value.maximum_diagonal_weight_units);
    aggregate.maximum_diagonal_weight_error_units = std::max(
        aggregate.maximum_diagonal_weight_error_units,
        value.maximum_diagonal_weight_error_units);
    aggregate.map_norm_upper_units = std::max(
        aggregate.map_norm_upper_units, value.map_norm_upper_units);
    if (aggregate.normalized_inverse.solution_error_units <
        value.normalized_inverse.solution_error_units) {
        aggregate.normalized_inverse = value.normalized_inverse;
    }
    aggregate.normalized_inverse.candidate_setup_reused =
        aggregate.normalized_inverse.candidate_setup_reused ||
        value.normalized_inverse.candidate_setup_reused;
    aggregate.normalized_inverse.candidate_rhs_solve_count = std::max(
        aggregate.normalized_inverse.candidate_rhs_solve_count,
        value.normalized_inverse.candidate_rhs_solve_count);
    aggregate.normalized_inverse.cumulative_candidate_rhs_operations = std::max(
        aggregate.normalized_inverse.cumulative_candidate_rhs_operations,
        value.normalized_inverse.cumulative_candidate_rhs_operations);
    maximize_error(aggregate.a_error, value.a_error);
    maximize_error(aggregate.e_error, value.e_error);
    maximize_error(aggregate.j_error, value.j_error);
    maximize_error(aggregate.d_error, value.d_error);
    maximize_error(aggregate.output_error, value.output_error);
}

[[nodiscard]] ExposedAxis transform_axis(
    const std::vector<std::size_t>& shape,
    const std::vector<FixedComplex>& values,
    std::size_t axis,
    std::size_t source_extent,
    std::size_t target_extent,
    bool apply_a,
    std::size_t alpha,
    std::size_t precision,
    GaussianResampler1D& resampler,
    GaussianTensorTrace& trace) {
    ExposedAxis exposed = expose_axis(shape, values, axis, trace);
    if (exposed.shape.back() != source_extent) {
        throw std::logic_error("exposed Gaussian axis has unexpected extent");
    }
    const std::size_t lines = exposed.values.size() / source_extent;
    if (resampler.parameters().source !=
            (apply_a ? source_extent : target_extent) ||
        resampler.parameters().target !=
            (apply_a ? target_extent : source_extent) ||
        resampler.parameters().alpha != alpha ||
        resampler.parameters().precision != precision) {
        throw std::logic_error("prepared Gaussian axis parameters do not match");
    }

    std::vector<FixedComplex> transformed;
    const std::size_t output_extent = target_extent;
    transformed.reserve(checked_multiply(lines, output_extent, "axis output overflow"));
    GaussianMapTrace aggregate;
    bool first = true;
    for (std::size_t line = 0U; line < lines; ++line) {
        const std::size_t offset = line * source_extent;
        std::vector<FixedComplex> input_line(
            exposed.values.begin() + static_cast<std::ptrdiff_t>(offset),
            exposed.values.begin() + static_cast<std::ptrdiff_t>(offset + source_extent));
        GaussianMapTrace line_trace;
        std::vector<FixedComplex> output_line = apply_a
            ? resampler.apply_A(input_line, &line_trace)
            : resampler.apply_B(input_line, &line_trace);
        accumulate_map_trace(aggregate, line_trace, first);
        first = false;
        transformed.insert(transformed.end(),
                           std::make_move_iterator(output_line.begin()),
                           std::make_move_iterator(output_line.end()));
    }
    trace.axes.push_back(std::move(aggregate));
    ++trace.axis_maps;
    exposed.shape.back() = output_extent;
    return restore_axis(exposed.shape, transformed, axis, trace);
}

[[nodiscard]] BigUInt dimension_error(std::size_t rank,
                                      std::size_t precision) {
    BigUInt result = BigUInt::multiply_schoolbook(
        BigUInt(static_cast<std::uint64_t>(precision)),
        BigUInt(static_cast<std::uint64_t>(precision)));
    result = BigUInt::multiply_schoolbook(
        result, BigUInt(static_cast<std::uint64_t>(rank)));
    return result;
}

}  // namespace

std::string GaussianTensorTrace::summary() const {
    std::ostringstream out;
    out << "d=" << source_shape.size() << ", alpha=" << alpha
        << ", p=" << precision << ", gamma=" << gamma
        << ", axis_maps=" << axis_maps
        << ", layout_moves=" << layout_sort_moves << "/" << layout_move_bound
        << ", layout=" << (layout_bound_holds ? "PASS" : "FAIL")
        << ", axes=" << (all_axis_certificates_hold ? "PASS" : "FAIL")
        << ", inverse=" << (residual_inverse_used ? "residual" : "published")
        << ", composition="
        << (composed_error_certificate_holds ? "PASS" : "FAIL")
        << ", unit_disk=" << (all_outputs_in_unit_disk ? "PASS" : "FAIL")
        << ", error=" << output_error.to_string();
    return out.str();
}

GaussianTensorResampler::GaussianTensorResampler(
    std::vector<std::size_t> source_shape,
    std::vector<std::size_t> target_shape,
    std::size_t alpha,
    std::size_t precision,
    const MultiplicationBackend& backend,
    CostCounters* counters)
    : source_shape_(std::move(source_shape)),
      target_shape_(std::move(target_shape)),
      alpha_(alpha),
      precision_(precision),
      backend_(backend),
      counters_(counters) {
    if (source_shape_.empty() || source_shape_.size() != target_shape_.size()) {
        throw std::invalid_argument("Gaussian tensor shapes must have equal positive rank");
    }
    axis_resamplers_.reserve(source_shape_.size());
    for (std::size_t axis = 0U; axis < source_shape_.size(); ++axis) {
        axis_resamplers_.push_back(std::make_unique<GaussianResampler1D>(
            GaussianParameters{
                .source = source_shape_[axis],
                .target = target_shape_[axis],
                .alpha = alpha_,
                .precision = precision_,
            },
            backend_,
            counters_));
    }
}

GaussianTensorResampler::GaussianTensorResampler(
    std::vector<std::size_t> source_shape,
    std::vector<std::size_t> target_shape,
    std::size_t alpha,
    std::size_t precision,
    ResidualGaussianTensorOptions residual_options,
    const MultiplicationBackend& backend,
    CostCounters* counters)
    : source_shape_(std::move(source_shape)),
      target_shape_(std::move(target_shape)),
      alpha_(alpha),
      precision_(precision),
      backend_(backend),
      counters_(counters),
      residual_options_(std::move(residual_options)) {
    if (source_shape_.empty() || source_shape_.size() != target_shape_.size()) {
        throw std::invalid_argument("Gaussian tensor shapes must have equal positive rank");
    }
    if (residual_options_->band_widths.size() != source_shape_.size()) {
        throw std::invalid_argument(
            "residual Gaussian tensor requires one band width per axis");
    }
    if (residual_options_->maximum_neumann_terms == 0U) {
        throw std::invalid_argument(
            "residual Gaussian tensor Neumann cap must be positive");
    }
    axis_resamplers_.reserve(source_shape_.size());
    for (std::size_t axis = 0U; axis < source_shape_.size(); ++axis) {
        axis_resamplers_.push_back(std::make_unique<GaussianResampler1D>(
            GaussianParameters{
                .source = source_shape_[axis],
                .target = target_shape_[axis],
                .alpha = alpha_,
                .precision = precision_,
            },
            ResidualGaussianInverseOptions{
                .band_width = residual_options_->band_widths[axis],
                .inverse_radius_budget_units =
                    residual_options_->inverse_radius_budget_units,
                .maximum_neumann_terms =
                    residual_options_->maximum_neumann_terms,
            },
            backend_,
            counters_));
    }
}

std::size_t GaussianTensorResampler::gamma() const {
    return checked_multiply(
        source_shape_.size(),
        checked_multiply(2U,
                         checked_multiply(alpha_, alpha_, "Gaussian tensor alpha^2 overflow"),
                         "Gaussian tensor gamma overflow"),
        "Gaussian tensor gamma overflow");
}

ComplexTensor GaussianTensorResampler::apply_A(
    const ComplexTensor& input,
    GaussianTensorTrace* trace) {
    if (input.shape() != source_shape_ || input.precision() != precision_) {
        throw std::invalid_argument("Gaussian tensor A input mismatch");
    }
    GaussianTensorTrace local;
    local.source_shape = source_shape_;
    local.target_shape = target_shape_;
    local.alpha = alpha_;
    local.precision = precision_;
    local.gamma = gamma();

    ExposedAxis state{input.shape(), input.values()};
    for (std::size_t axis = 0U; axis < source_shape_.size(); ++axis) {
        state = transform_axis(
            state.shape,
            state.values,
            axis,
            source_shape_[axis],
            target_shape_[axis],
            true,
            alpha_,
            precision_,
            *axis_resamplers_[axis],
            local);
    }
    const std::size_t target_total = tensor_size_checked(target_shape_);
    const std::size_t log_total = std::bit_width(target_total - 1U);
    local.layout_move_bound = checked_multiply(
        checked_multiply(8U,
                         checked_multiply(target_total,
                                          source_shape_.size(),
                                          "layout bound overflow"),
                         "layout bound overflow"),
        checked_add(log_total, 3U, "layout bound overflow"),
        "layout bound overflow");
    local.layout_bound_holds = local.layout_sort_moves <= local.layout_move_bound;
    local.all_axis_certificates_hold = std::all_of(
        local.axes.begin(), local.axes.end(), [](const GaussianMapTrace& axis) {
            return axis.parameter_certificate_holds &&
                   axis.source_tail_certificate_holds &&
                   axis.source_term_count_certificate_holds &&
                   axis.source_exponential_certificates_hold &&
                   axis.source_error_certificate_holds &&
                   axis.source_map_norm_certificate_holds &&
                   axis.source_error_implies_16p &&
                   axis.tape_bound_holds;
        });
    local.all_outputs_in_unit_disk = std::all_of(
        state.values.begin(), state.values.end(), [&](const FixedComplex& value) {
            return value.is_in_closed_unit_disk(backend_, counters_);
        });
    const BigUInt one = BigUInt::power_of_two(precision_);
    BigUInt composed_units;
    for (const GaussianMapTrace& axis : local.axes) {
        const BigUInt propagated = ceil_div_big(
            BigUInt::multiply_schoolbook(
                axis.source_map_norm_upper_units, composed_units),
            one);
        composed_units = propagated + axis.output_error.units;
    }
    local.output_error = ErrorBound{std::move(composed_units), true};
    local.composed_error_certificate_holds =
        local.output_error.units <=
        dimension_error(source_shape_.size(), precision_);
    if (!local.layout_bound_holds || !local.all_axis_certificates_hold ||
        !local.composed_error_certificate_holds ||
        !local.all_outputs_in_unit_disk) {
        throw std::logic_error("Gaussian tensor A certificate failed: " + local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return ComplexTensor(std::move(state.shape), std::move(state.values));
}

ComplexTensor GaussianTensorResampler::apply_B(
    const ComplexTensor& input,
    GaussianTensorTrace* trace) {
    if (input.shape() != target_shape_ || input.precision() != precision_) {
        throw std::invalid_argument("Gaussian tensor B input mismatch");
    }
    GaussianTensorTrace local;
    local.source_shape = source_shape_;
    local.target_shape = target_shape_;
    local.alpha = alpha_;
    local.precision = precision_;
    local.gamma = gamma();

    ExposedAxis state{input.shape(), input.values()};
    for (std::size_t axis = source_shape_.size(); axis-- > 0U;) {
        state = transform_axis(
            state.shape,
            state.values,
            axis,
            target_shape_[axis],
            source_shape_[axis],
            false,
            alpha_,
            precision_,
            *axis_resamplers_[axis],
            local);
    }
    const std::size_t target_total = tensor_size_checked(target_shape_);
    const std::size_t log_total = std::bit_width(target_total - 1U);
    local.layout_move_bound = checked_multiply(
        checked_multiply(8U,
                         checked_multiply(target_total,
                                          source_shape_.size(),
                                          "layout bound overflow"),
                         "layout bound overflow"),
        checked_add(log_total, 3U, "layout bound overflow"),
        "layout bound overflow");
    local.layout_bound_holds = local.layout_sort_moves <= local.layout_move_bound;
    local.residual_inverse_used = residual_options_.has_value();
    local.all_axis_certificates_hold = std::all_of(
        local.axes.begin(), local.axes.end(), [&](const GaussianMapTrace& axis) {
            const bool inverse_holds = residual_options_.has_value()
                ? axis.residual_inverse_used &&
                      axis.inverse_solution_certificate_holds &&
                      axis.half_candidate_in_unit_disk &&
                      axis.diagonal_weight_certificate_holds &&
                      axis.map_norm_certificate_holds
                : axis.neumann_tail_certificate_holds;
            return axis.parameter_certificate_holds &&
                   axis.source_tail_certificate_holds &&
                   axis.inverse_tail_certificate_holds && inverse_holds &&
                   axis.tape_bound_holds;
        });
    local.all_outputs_in_unit_disk = std::all_of(
        state.values.begin(), state.values.end(), [&](const FixedComplex& value) {
            return value.is_in_closed_unit_disk(backend_, counters_);
        });
    if (residual_options_.has_value()) {
        const BigUInt one = BigUInt::power_of_two(precision_);
        BigUInt composed_units;
        for (const GaussianMapTrace& axis : local.axes) {
            const BigUInt propagated = ceil_div_big(
                BigUInt::multiply_schoolbook(
                    axis.map_norm_upper_units, composed_units),
                one);
            composed_units = propagated + axis.output_error.units;
        }
        local.output_error = ErrorBound{std::move(composed_units), true};
        local.composed_error_certificate_holds =
            local.output_error.units <=
            dimension_error(source_shape_.size(), precision_);
    } else {
        local.output_error = ErrorBound{
            dimension_error(source_shape_.size(), precision_), true};
        local.composed_error_certificate_holds = true;
    }
    if (!local.layout_bound_holds || !local.all_axis_certificates_hold ||
        !local.composed_error_certificate_holds ||
        !local.all_outputs_in_unit_disk) {
        throw std::logic_error("Gaussian tensor B certificate failed: " + local.summary());
    }
    if (trace != nullptr) {
        *trace = local;
    }
    return ComplexTensor(std::move(state.shape), std::move(state.values));
}

}  // namespace pnm
