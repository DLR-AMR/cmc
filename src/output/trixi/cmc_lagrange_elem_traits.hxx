#ifndef CMC_OUTPUT_TRIXI_LAGRANGE_ELEM_TRAITS_HXX
#define CMC_OUTPUT_TRIXI_LAGRANGE_ELEM_TRAITS_HXX
/* The implemented point ordering follows the convention documented by Kitware for VTK's
 * arbitrary-order Lagrange cells (VTK, BSD-3-Clause license) (VTK_LAGRANGE_QUADRILATERAL = 70,
 * VTK_LAGRANGE_HEXAHEDRON = 72) in the variant used since VTK 9 / VTK XML file version 2.2.
 * The node indices (i, j[, k]) on the elements run from 0 to kPolyDeg along the element reference
 * directions x, y[, z].
 */

#include <array>
#include <cstdint>

namespace cmc::output::trixi
{

constexpr std::int32_t
IntegerPower(std::int32_t base, std::int32_t exponent)
{
    std::int32_t result = 1;

    /* Multiplies the base exponent times */
    for (std::int32_t idx = 0; idx < exponent; ++idx)
    {
        result *= base;
    }
    return result;
}

/* Forward declaration of the Lagrange element traits */
template <std::int32_t DIM>
struct LagrangeCellTraits;

/* Full specialization for 2D */
template <>
struct LagrangeCellTraits<2>
{
    static constexpr std::uint8_t kVtkCellType = 70;
    static constexpr std::int32_t kNumberOfCorners = 4;

    static constexpr std::int32_t ComputeVtkPointIndex(const std::array<std::int32_t, 2>& node_indices,
                                                       std::int32_t polyDeg);
};

/* Full specialization for 3D */
template <>
struct LagrangeCellTraits<3>
{
    static constexpr std::uint8_t kVtkCellType = 72;
    static constexpr std::int32_t kNumberOfCorners = 8;

    static constexpr std::int32_t ComputeVtkPointIndex(const std::array<std::int32_t, 3>& node_indices,
                                                       std::int32_t polyDeg);
};

/* Index of the corner (i, j) of the bottom face in counter-clockwise numbering */
constexpr std::int32_t
ComputeCornerIndexInPlane(bool is_at_upper_i, bool is_at_upper_j)
{
    if (is_at_upper_i)
    {
        return is_at_upper_j ? 2 : 1;
    }
    return is_at_upper_j ? 3 : 0;
}

constexpr std::int32_t
LagrangeCellTraits<2>::ComputeVtkPointIndex(const std::array<std::int32_t, 2>& node_indices,
                                            std::int32_t polyDeg)
{
    const std::int32_t i = node_indices[0];
    const std::int32_t j = node_indices[1];
    const std::int32_t num_interior_nodes_per_edge = polyDeg - 1;
    const std::int32_t first_edge_node_index = kNumberOfCorners;
    const std::int32_t first_face_node_idx = first_edge_node_index + 4 * num_interior_nodes_per_edge;

    const bool is_at_upper_i = (i == polyDeg);
    const bool is_at_upper_j = (j == polyDeg);
    const bool is_in_boundary_i = (i == 0) || is_at_upper_i;
    const bool is_in_boundary_j = (j == 0) || is_at_upper_j;

    if (is_in_boundary_i && is_in_boundary_j)
    {
        return ComputeCornerIndexInPlane(is_at_upper_i, is_at_upper_j);
    }

    if (is_in_boundary_j)
    {
        /* Edge running along i: edge 0 at j = 0, edge 2 at j = polyDeg */
        const std::int32_t edge_number = is_at_upper_j ? 2 : 0;
        return first_edge_node_index + edge_number * num_interior_nodes_per_edge + (i - 1);
    }

    if (is_in_boundary_i)
    {
        /* Edge running along j: edge 1 at i = polyDeg, edge 3 at i = 0 */
        const std::int32_t edge_number = is_at_upper_i ? 1 : 3;
        return first_edge_node_index + edge_number * num_interior_nodes_per_edge + (j - 1);
    }

    return first_face_node_idx + (i - 1) + num_interior_nodes_per_edge * (j - 1);
}

constexpr std::int32_t
LagrangeCellTraits<3>::ComputeVtkPointIndex(const std::array<std::int32_t, 3>& node_indices,
                                                                   std::int32_t polyDeg)
{
    const std::int32_t i = node_indices[0];
    const std::int32_t j = node_indices[1];
    const std::int32_t k = node_indices[2];
    const std::int32_t num_interior_nodes_per_edge = polyDeg - 1;
    const std::int32_t num_interior_nodes_per_face = num_interior_nodes_per_edge * num_interior_nodes_per_edge;
    const std::int32_t first_edge_node_index = kNumberOfCorners;
    const std::int32_t first_face_node_idx = first_edge_node_index + 12 * num_interior_nodes_per_edge;
    const std::int32_t first_volume_node_idx = first_face_node_idx + 6 * num_interior_nodes_per_face;

    const bool is_at_upper_i = (i == polyDeg);
    const bool is_at_upper_j = (j == polyDeg);
    const bool is_at_upper_k = (k == polyDeg);
    const bool is_in_boundary_i = (i == 0) || is_at_upper_i;
    const bool is_in_boundary_j = (j == 0) || is_at_upper_j;
    const bool is_in_boundary_k = (k == 0) || is_at_upper_k;
    const std::int32_t num_boundaries = static_cast<std::int32_t>(is_in_boundary_i) +
                                            static_cast<std::int32_t>(is_in_boundary_j) +
                                            static_cast<std::int32_t>(is_in_boundary_k);

    const bool is_corner = (num_boundaries == 3);
    const bool is_edge_node = (num_boundaries == 2);
    const bool is_face_node = (num_boundaries == 1);
    const std::int32_t upper_layer_edge_offset = is_at_upper_k ? 4 : 0;

    if (is_corner)
    {
        const std::int32_t upperLayerCornerOffset = is_at_upper_k ? 4 : 0;
        return ComputeCornerIndexInPlane(is_at_upper_i, is_at_upper_j) + upperLayerCornerOffset;
    }

    if (is_edge_node)
    {
        if (!is_in_boundary_i)
        {
            /* Edge running along i: edges 0, 2 (k = 0) and 4, 6 (k = polyDeg) */
            const std::int32_t edge_number = (is_at_upper_j ? 2 : 0) + upper_layer_edge_offset;
            return first_edge_node_index + edge_number * num_interior_nodes_per_edge + (i - 1);
        }
        if (!is_in_boundary_j)
        {
            /* Edge running along j: edges 1, 3 (k = 0) and 5, 7 (k = polyDeg) */
            const std::int32_t edge_number = (is_at_upper_i ? 1 : 3) + upper_layer_edge_offset;
            return first_edge_node_index + edge_number * num_interior_nodes_per_edge + (j - 1);
        }

        /* Edge running along k: edges 8..11 at the bottom corners 0..3 */
        const std::int32_t edge_number = 8 + ComputeCornerIndexInPlane(is_at_upper_i, is_at_upper_j);
        return first_edge_node_index + edge_number * num_interior_nodes_per_edge + (k - 1);
    }

    if (is_face_node)
    {
        if (is_in_boundary_i)
        {
            /* Faces 0 (i = 0) and 1 (i = polyDeg), tangential directions j (fastest) and k */
            const std::int32_t face_number = is_at_upper_i ? 1 : 0;
            return first_face_node_idx + face_number * num_interior_nodes_per_face + (j - 1) +
                   num_interior_nodes_per_edge * (k - 1);
        }
        if (is_in_boundary_j)
        {
            /* Faces 2 (j = 0) and 3 (j = polyDeg), tangential directions i (fastest) and k */
            const std::int32_t face_number = is_at_upper_j ? 3 : 2;
            return first_face_node_idx + face_number * num_interior_nodes_per_face + (i - 1) +
                   num_interior_nodes_per_edge * (k - 1);
        }
        /* Faces 4 (k = 0) and 5 (k = polyDeg), tangential directions i (fastest) and j */
        const std::int32_t face_number = is_at_upper_k ? 5 : 4;
        return first_face_node_idx + face_number * num_interior_nodes_per_face + (i - 1) +
               num_interior_nodes_per_edge * (j - 1);
    }

    return first_volume_node_idx + (i - 1) + num_interior_nodes_per_edge * (j - 1) +
           num_interior_nodes_per_face * (k - 1);
}

}

#endif /* !CMC_OUTPUT_TRIXI_LAGRANGE_ELEM_TRAITS_HXX */
