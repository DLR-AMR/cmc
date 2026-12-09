#ifndef CMC_OUTPUT_TRIXI_LAGRANGE_INTERPOLATION_HXX
#define CMC_OUTPUT_TRIXI_LAGRANGE_INTERPOLATION_HXX

#include "cmc.hxx"
#include "utilities/cmc_log_functions.hxx"
#include "output/trixi/cmc_lagrange_elem_traits.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <ranges>
#include <span>
#include <utility>

namespace cmc::output::trixi
{

/**
 * Interpolation of nodal DG data on a tensor-product element (quadrilateral
 * or hexahedron) from the Gauss-Lobatto (GLL) nodes onto the equispaced nodes
 * that VTK Lagrange cells expect.
 * It is expected that element-local DG reference coordinates are given on [-1, 1]^DIM
 * and that nodal values of one element are stored in tensor order with i fastest:
 * tensor_idx = i + N * j (+ N^2 * k).
 * N describes the amount of points per element per dimension: N = kPolyDeg + 1
 */
template <std::int32_t DIM, std::int32_t N>
class LagrangeInterpolation
{
    static_assert(DIM == 2 || DIM == 3, "LagrangeInterpolation supports DIM = 2 and DIM = 3.");
    static_assert(N >= 2, "At least 2 points per dimension (polynomial degree >= 1) are required.");

public:
    static constexpr std::int32_t kDim = DIM;
    static constexpr std::int32_t kNumPointsPerDim = N;
    static constexpr std::int32_t kPolyDeg = N - 1;
    static constexpr std::int32_t kNumPointsPerElement = IntegerPower(N, DIM);//TODO

    static constexpr std::size_t kArraySizePerDim = static_cast<std::size_t>(N);
    static constexpr std::size_t kArraySizePerElement = static_cast<std::size_t>(kNumPointsPerElement);

    using NodeArray1D = std::array<double, kArraySizePerDim>;
    using ElementValues = std::array<double, kArraySizePerElement>;
    using NodeIndices = std::array<std::int32_t, static_cast<std::size_t>(DIM)>;

    /* Expected are the N GLL nodes on [-1, 1] in increasing order */
    explicit LagrangeInterpolation(std::span<const double> gll_nodes_1D);

    /* Node indices (i, j[, k]) of a tensor index */
    static constexpr NodeIndices ComputeNodeIndices(std::int32_t tensor_idx);

    const NodeArray1D& GetGaussLobattoNodes1D() const;

    const NodeArray1D& GetEquispacedNodes1D() const;

    /* Evaluates the GLL interpolant at the equispaced nodes, one direction after another.
     * Input and output are in tensor order (i fastest), both with kNumPointsPerElement values. */
    void InterpolateToEquispaced(std::span<const double> gll_values,
                                 std::span<double> equispaced_vals) const;

private:
    void ValidateNodes() const;
    void ComputeEquispacedNodes();
    void ComputeBarycentricWeights();
    void ComputeInterpolationMatrix();

    /* Applies the 1D interpolation matrix along one direction (of the tensor-product element) */
    void InterpolateAlongDirection(std::int32_t direction, const ElementValues& source_vals,
                                   ElementValues& target_vals) const;

    NodeArray1D gauss_lobatto_nodes_1d_{};
    NodeArray1D equispaced_nodes_1d_{};
    NodeArray1D barycentric_weights_1d_{};

    /* Row-major interpolation matrix; entry (i, j) = value of the j-th GLL Lagrange polynomial
     * at the i-th equispaced node */
    std::array<double, kArraySizePerDim * kArraySizePerDim> interpolation_matrix_1d_{};
};

template <std::int32_t DIM, std::int32_t N>
LagrangeInterpolation<DIM, N>::LagrangeInterpolation(std::span<const double> gll_nodes_1D)
{
    const bool hasCorrectNumberOfNodes = gll_nodes_1D.size() == kArraySizePerDim;
    if (!hasCorrectNumberOfNodes)
    {
        cmc_err_msg("The LagrangeInterpolation expected N Gauss-Lobatto nodes!");
    }

    std::ranges::copy(gll_nodes_1D, this->gauss_lobatto_nodes_1d_.begin());

    this->ValidateNodes();
    this->ComputeEquispacedNodes();
    this->ComputeBarycentricWeights();
    this->ComputeInterpolationMatrix();
}

template <std::int32_t DIM, std::int32_t N>
constexpr LagrangeInterpolation<DIM, N>::NodeIndices
LagrangeInterpolation<DIM, N>::ComputeNodeIndices(std::int32_t tensor_idx)
{
    NodeIndices node_indices{};
    std::int32_t remaining_idx = tensor_idx;

    for (std::size_t direction = 0; direction < node_indices.size(); ++direction)
    {
        node_indices[direction] = remaining_idx % N;
        remaining_idx /= N;
    }
    return node_indices;
}

template <std::int32_t DIM, std::int32_t N>
const LagrangeInterpolation<DIM, N>::NodeArray1D&
LagrangeInterpolation<DIM, N>::GetGaussLobattoNodes1D() const
{
    return this->gauss_lobatto_nodes_1d_;
}

template <std::int32_t DIM, std::int32_t N>
const LagrangeInterpolation<DIM, N>::NodeArray1D&
LagrangeInterpolation<DIM, N>::GetEquispacedNodes1D() const
{
    return this->equispaced_nodes_1d_;
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::InterpolateToEquispaced(std::span<const double> gll_values,
                                                       std::span<double> equispaced_vals) const
{
    const bool has_correct_size =
        gll_values.size() == kArraySizePerElement && equispaced_vals.size() == kArraySizePerElement;
    if (!has_correct_size)
    {
        cmc_err_msg("Incompatible number of nodal values.");
    }

    ElementValues current_vals{};
    ElementValues next_vals{};
    std::ranges::copy(gll_values, current_vals.begin());

    /* Interpolate along all directions (one after another) */
    for (std::int32_t direction{0}; direction < DIM; ++direction)
    {
        this->InterpolateAlongDirection(direction, current_vals, next_vals);
        std::swap(current_vals, next_vals);
    }

    std::ranges::copy(current_vals, equispaced_vals.begin());
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::InterpolateAlongDirection(std::int32_t direction,
                                                         const ElementValues& source_vals,
                                                         ElementValues& target_vals) const
{
    const auto direction_stride = static_cast<std::size_t>(IntegerPower(N, direction));
    NodeArray1D line_vals{};

    /* Loop over all tensor indices; every index whose node index in this direction is 0
     * starts one line of N values along the direction. */
    for (std::size_t line_start = 0; line_start < kArraySizePerElement; ++line_start)
    {
        const bool starts_line = (line_start / direction_stride) % kArraySizePerDim == 0;
        if (!starts_line)
        {
            continue;
        }

        /* Gathers the N source values of this line (they are direction_stride apart) */
        for (std::size_t node_idx{0}; node_idx < kArraySizePerDim; ++node_idx)
        {
            line_vals[node_idx] = source_vals[line_start + node_idx * direction_stride];
        }

        /* Loop over all equispaced target nodes of the line: each value is the dot product
         * of the corresponding matrix row with the gathered line value */
        for (std::size_t target_idx{0}; target_idx < kArraySizePerDim; ++target_idx)
        {
            const auto matrix_row =
                std::span(this->interpolation_matrix_1d_).subspan(target_idx * kArraySizePerDim, kArraySizePerDim);
            target_vals[line_start + target_idx * direction_stride] =
                std::inner_product(matrix_row.begin(), matrix_row.end(), line_vals.begin(), 0.0);
        }
    }
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::ValidateNodes() const
{
    constexpr double end_point_tol = 1.0e-12;

    const double first_node = this->gauss_lobatto_nodes_1d_.front();
    const double last_node = this->gauss_lobatto_nodes_1d_.back();
    const bool has_valid_endpoints =
        std::abs(first_node + 1.0) < end_point_tol && std::abs(last_node - 1.0) < end_point_tol;

    /* Checks that every node is strictly larger than its predecessor */
    const bool is_strictly_increasing =
        std::ranges::adjacent_find(this->gauss_lobatto_nodes_1d_, std::ranges::greater_equal{}) ==
        this->gauss_lobatto_nodes_1d_.end();

    if (not (has_valid_endpoints && is_strictly_increasing))
    {
        cmc_err_msg("GLL nodes must be strictly increasing and include -1 and 1!");
    }
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::ComputeEquispacedNodes()
{
    constexpr double node_spacing = 2.0 / static_cast<double>(LagrangeInterpolation<DIM, N>::kPolyDeg);

    /* Maps each node number a = 0, ..., kPolyDeg to the equispaced coordinate -1 + a * spacing */
    std::ranges::transform(std::views::iota(0, N), this->equispaced_nodes_1d_.begin(),
                           [](const std::int32_t node_number)
                           {
                               return -1.0 + node_spacing * static_cast<double>(node_number);
                           });

    /* The last node is set explicitly to 1 (it coincides with the last GLL node) */
    this->equispaced_nodes_1d_.back() = 1.0;
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::ComputeBarycentricWeights()
{
    /* Loop over all GLL nodes b and compute the barycentric weight by 1 / prod_{k != b} (x_b - x_k) */
    for (std::size_t node_idx = 0; node_idx < kArraySizePerDim; ++node_idx)
    {
        const double node = this->gauss_lobatto_nodes_1d_[node_idx];
        double product_diffs = 1.0;

        /* Loop over all other GLL nodes and multiply up their differences to the current node */
        for (std::size_t other_idx = 0; other_idx < kArraySizePerDim; ++other_idx)
        {
            if (other_idx != node_idx)
            {
                product_diffs *= node - this->gauss_lobatto_nodes_1d_[other_idx];
            }
        }

        this->barycentric_weights_1d_[node_idx] = 1.0 / product_diffs;
    }
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeInterpolation<DIM, N>::ComputeInterpolationMatrix()
{
    constexpr double coincidence_tolerance = 1.0e-13;

    this->interpolation_matrix_1d_.fill(0.0);

    /* Loop over all equispaced target nodes a and fill row a with the GLL Lagrange
     * polynomials evaluated at that node (barycentric formula of the second kind) */
    for (std::size_t target_idx = 0; target_idx < kArraySizePerDim; ++target_idx)
    {
        const double target_node = this->equispaced_nodes_1d_[target_idx];

        /* Searches for a GLL node that coincides with the target node (always the case at -1 and 1) */
        const auto coinciding_node = std::ranges::find_if(this->gauss_lobatto_nodes_1d_,
                                                         [target_node](const double source_node)
                                                         {
                                                             return std::abs(target_node - source_node) <
                                                                    coincidence_tolerance;
                                                         });
        
        const auto matrix_row =
            std::span(this->interpolation_matrix_1d_).subspan(target_idx * kArraySizePerDim, kArraySizePerDim);

        /* If it coincides we set the corresponding entry in the interpolation matrix to 1 */
        const bool coincides_with_gll_node = (coinciding_node != this->gauss_lobatto_nodes_1d_.end());
        if (coincides_with_gll_node)
        {
            const auto coinciding_idx = std::distance(this->gauss_lobatto_nodes_1d_.begin(), coinciding_node);
            matrix_row[static_cast<std::size_t>(coinciding_idx)] = 1.0;
            continue;
        }

        /* Computes w_b / (x - x_b) for all GLL nodes b */
        std::ranges::transform(this->barycentric_weights_1d_, this->gauss_lobatto_nodes_1d_, matrix_row.begin(),
                               [target_node](const double weight, const double source_node)
                               {
                                   return (weight / (target_node - source_node));
                               });

        const double denominator = std::reduce(matrix_row.begin(), matrix_row.end(), 0.0);

        /* Normalizes the row by the sum of all its terms */
        std::ranges::transform(matrix_row, matrix_row.begin(),
                               [denominator](const double term)
                               {
                                   return term / denominator;
                               });
    }
}

}

#endif /*! CMC_OUTPUT_TRIXI_LAGRANGE_INTERPOLATION_HXX */
