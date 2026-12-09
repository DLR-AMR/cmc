// t8code_mesh_adapter.hxx
//
// Thin adapter between a committed t8code forest of quadrilateral (DIM = 2)
// or hexahedral (DIM = 3) trees and the LagrangeWriter. It is the only part
// of the VTU output that depends on t8code (GPL-2.0-or-later).
//
// The adapter does not own the forest. The forest must stay alive while the
// adapter is used. After a mesh adaptation or repartitioning (new forest),
// create a new adapter.
//
// MPI: the constructor is collective. All ranks of the forest's communicator
// must construct the adapter together, also ranks without local elements.
// All other member functions are rank-local.
//
// Only local leaf elements are listed; ghost elements are not included.
#ifndef CMC_OUTPUT_TRIXI_T8CODE_MESH_ADAPTER_HXX
#define CMC_OUTPUT_TRIXI_T8CODE_MESH_ADAPTER_HXX

#include <t8.h>
#include <t8_forest/t8_forest_general.h>

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace cmc::output::trixi
{

template <std::int32_t DIM>
class T8codeMeshAdapter
{
    static_assert(DIM == 2 || DIM == 3, "The T8codeMeshAdapter supports only quadrilateral (2D) and hexahedral (3D) trees.");

public:
    static constexpr std::int32_t kDim = DIM;

    /* Wrapper for a mesh element */
    struct ElementHandle
    {
        t8_locidx_t local_tree_id;
        const t8_element_t* element;
    };

    explicit T8codeMeshAdapter(t8_forest_t mesh);

    /* Returns all local elements of the mesh, its is expected that that data
     * variables complies to this order */
    const std::vector<ElementHandle>& GetLocalElements() const;
    std::size_t GetNumberOfLocalElements() const;
    std::int32_t GetMPIRank() const;
    std::int32_t GetMPISize() const;
    std::int64_t GetGlobalIdOfFirstLocalElement() const;
    std::int32_t GetElementLevel(const ElementHandle& elem_handle) const;
    std::int64_t GetGlobalTreeId(const ElementHandle& elem_handle) const;

    /* Maps points given in element reference coordinates [0, 1]^DIM
     * (DIM values per point) to physical coordinates (3 values per point) */
    void MapReferenceToPhysical(const ElementHandle& elem_handle,
                                std::span<const double> elem_ref_coords,
                                std::span<double> physical_coords) const;

private:
    void CollectLocalElements();
    void ComputeParallelInformation();

    t8_forest_t forest_;
    std::vector<ElementHandle> local_elements_;
    std::int32_t mpi_rank_ = 0;
    std::int32_t mpi_size_ = 1;
    std::int64_t global_id_of_first_local_element_ = 0;
};

/* Explicit class template instantiations of the T8codeMeshAdapter for the supported dimensions */
extern template class T8codeMeshAdapter<2>;
extern template class T8codeMeshAdapter<3>;

}

#endif /*! CMC_OUTPUT_TRIXI_T8CODE_MESH_ADAPTER_HXX */
