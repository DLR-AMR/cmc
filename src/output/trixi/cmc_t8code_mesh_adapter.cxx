#include "output/trixi/cmc_t8code_mesh_adapter.hxx"

#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_scheme.hxx>

#include <sc_mpi.h>

#include <algorithm>
#include <cstddef>
#include <string>
#include <vector>

namespace cmc::output::trixi
{

/* Only the t8code element class quadrilateral (2D) and hexahedra (3D) are supported */
template <std::int32_t DIM>
constexpr t8_eclass_t ExpectedTreeClass()
{
    static_assert(DIM == 2 || DIM == 3);
    if constexpr (DIM == 2)
    {
        return T8_ECLASS_QUAD;
    }
    else
    {
        return T8_ECLASS_HEX;
    }
}

template <std::int32_t DIM>
T8codeMeshAdapter<DIM>::T8codeMeshAdapter(t8_forest_t mesh)
    : forest_(mesh)
{
    if (this->forest_ == nullptr)
    {
        cmc_err_msg("A nullptr has been passed for the forest mesh.");
    }

    this->CollectLocalElements();
    this->ComputeParallelInformation();
}

template <std::int32_t DIM>
auto
T8codeMeshAdapter<DIM>::GetLocalElements() const
    -> const std::vector<ElementHandle>&
{
    return this->local_elements_;
}

template <std::int32_t DIM>
std::size_t
T8codeMeshAdapter<DIM>::GetNumberOfLocalElements() const
{
    return this->local_elements_.size();
}

template <std::int32_t DIM>
std::int32_t
T8codeMeshAdapter<DIM>::GetMPIRank() const
{
    return this->mpi_rank_;
}

template <std::int32_t DIM>
std::int32_t
T8codeMeshAdapter<DIM>::GetMPISize() const
{
    return this->mpi_size_;
}

template <std::int32_t DIM>
std::int64_t
T8codeMeshAdapter<DIM>::GetGlobalIdOfFirstLocalElement() const
{
    return this->global_id_of_first_local_element_;
}

template <std::int32_t DIM>
void
T8codeMeshAdapter<DIM>::MapReferenceToPhysical(const ElementHandle& elem_handle,
                                               std::span<const double> elem_ref_coords,
                                               std::span<double> physical_coords) const
{
    constexpr auto reference_dim = static_cast<std::size_t>(DIM);
    constexpr std::size_t physicalDimension = 3;

    /* t8code's element schemes read the element reference coordinates with a
     * stride of 3 doubles per point for quadrilaterals and hexahedra alike
     * (for quadrilaterals the z entry is ignored) */
    constexpr std::size_t kt8codeReferenceStride = 3;

    const std::size_t num_points = elem_ref_coords.size() / reference_dim;
    const bool has_consistent_size = elem_ref_coords.size() == num_points * reference_dim &&
                                    physical_coords.size() == num_points * physicalDimension;

    if (not has_consistent_size)
    {
        cmc_err_msg("T8codeMeshAdapter: inconsistent coordinate array sizes.");
    }

    if constexpr (reference_dim == kt8codeReferenceStride)
    {
        /* For 3D we do not need any padding for the cooridnates */
        t8_forest_element_from_ref_coords(this->forest_, elem_handle.local_tree_id, elem_handle.element,
                                          elem_ref_coords.data(), num_points,
                                          physical_coords.data());
    }
    else
    {
        std::vector<double> padded_ref_coords(num_points * kt8codeReferenceStride, 0.0);

        /* For two dimensional points the x and y coordinate is copied and the z coordinate remains zero */
        for (std::size_t pointIndex = 0; pointIndex < num_points; ++pointIndex)
        {
            const auto sourcePoint =
                elem_ref_coords.subspan(pointIndex * reference_dim, reference_dim);
            const auto target_pos = padded_ref_coords.begin() +
                                        static_cast<std::ptrdiff_t>(pointIndex * kt8codeReferenceStride);
            std::ranges::copy(sourcePoint, target_pos);
        }

        /* t8code maps element reference -> tree reference -> physical coordinates for all points in one call */
        t8_forest_element_from_ref_coords(this->forest_, elem_handle.local_tree_id, elem_handle.element,
                                          padded_ref_coords.data(), num_points,
                                          physical_coords.data());
    }
}

template <std::int32_t DIM>
std::int32_t
T8codeMeshAdapter<DIM>::GetElementLevel(const ElementHandle& elem_handle) const
{
    const auto* const scheme = t8_forest_get_scheme(this->forest_);
    const t8_eclass_t treeClass = t8_forest_get_tree_class(this->forest_, elem_handle.local_tree_id);
    return static_cast<std::int32_t>(scheme->element_get_level(treeClass, elem_handle.element));
}

template <std::int32_t DIM>
std::int64_t
T8codeMeshAdapter<DIM>::GetGlobalTreeId(const ElementHandle& elem_handle) const
{
    return static_cast<std::int64_t>(t8_forest_global_tree_id(this->forest_, elem_handle.local_tree_id));
}

template <std::int32_t DIM>
void
T8codeMeshAdapter<DIM>::CollectLocalElements()
{
    constexpr t8_eclass_t expected_tree_class = ExpectedTreeClass<DIM>();

    const t8_locidx_t numberOfLocalTrees = t8_forest_get_num_local_trees(this->forest_);
    const t8_locidx_t numberOfLocalElements = t8_forest_get_local_num_leaf_elements(this->forest_);

    this->local_elements_.clear();
    this->local_elements_.reserve(static_cast<std::size_t>(numberOfLocalElements));

    /* Check each tree if it has a valid eclass and store it's elements in the element handle */
    for (t8_locidx_t local_tree_idx = 0; local_tree_idx < numberOfLocalTrees; ++local_tree_idx)
    {
        const t8_eclass_t treeClass = t8_forest_get_tree_class(this->forest_, local_tree_idx);
        const bool hasExpectedClass = treeClass == expected_tree_class;
        if (!hasExpectedClass)
        {
            cmc_err_msg("The local tree ", std::to_string(local_tree_idx),
                        " does not have the expected element class for this dimension.");
        }

        const t8_locidx_t num_elems_in_tree = t8_forest_get_tree_num_leaf_elements(this->forest_, local_tree_idx);

        /* Craete a handle for each element */
        for (t8_locidx_t local_elem_idx = 0; local_elem_idx < num_elems_in_tree; ++local_elem_idx)
        {
            const t8_element_t* const element =
                t8_forest_get_leaf_element_in_tree(this->forest_, local_tree_idx, local_elem_idx);
            this->local_elements_.push_back(ElementHandle{local_tree_idx, element});
        }
    }
}

template <std::int32_t DIM>
void
T8codeMeshAdapter<DIM>::ComputeParallelInformation()
{
    const sc_MPI_Comm communicator = t8_forest_get_mpicomm(this->forest_);

    int rank = 0;
    int size = 1;
    const int rv_rank = sc_MPI_Comm_rank(communicator, &rank);
    SC_CHECK_MPI(rv_rank);
    const int rv_size = sc_MPI_Comm_size(communicator, &size);
    SC_CHECK_MPI(rv_size);

    this->mpi_rank_ = static_cast<std::int32_t>(rank);
    this->mpi_size_ = static_cast<std::int32_t>(size);

    /* Gather the offset of the ranks first local element */
    this->global_id_of_first_local_element_ =
        static_cast<std::int64_t>(t8_forest_get_first_local_leaf_element_id(this->forest_));
}

/* Explicit class template instantiations of supported t8 mesh adapters */
template class T8codeMeshAdapter<2>;
template class T8codeMeshAdapter<3>;

}
