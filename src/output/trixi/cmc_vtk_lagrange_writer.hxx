#ifndef CMC_OUTPUT_TRIXI_VTK_LAGRANGE_WRITER_HXX
#define CMC_OUTPUT_TRIXI_VTK_LAGRANGE_WRITER_HXX

#include "output/trixi/cmc_lagrange_elem_traits.hxx"
#include "output/trixi/cmc_lagrange_interpolation.hxx"
#include "output/trixi/cmc_pvtu_writer.hxx"
#include "output/trixi/cmc_vtu_writer.hxx"

#include <algorithm>
#include <array>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cmc::output::trixi
{

/* Requirements on the mesh adapter used by LagrangeWriter.
 * MapReferenceToPhysical receives kDim values per point (element reference
 * coordinates in [0, 1]^kDim) and returns 3 values per point (x, y, z)
 */
template <class TMeshAdapter>
concept MeshAdapter = requires(const TMeshAdapter& mesh_adapter,
                               const typename TMeshAdapter::ElementHandle& elem_handle,
                               std::span<const double> elementReferenceCoordinates,
                               std::span<double> physicalCoordinates) {
    { TMeshAdapter::kDim } -> std::convertible_to<std::int32_t>;
    { mesh_adapter.GetLocalElements() } -> std::ranges::random_access_range;
    { mesh_adapter.GetNumberOfLocalElements() } -> std::convertible_to<std::size_t>;
    { mesh_adapter.GetMPIRank() } -> std::convertible_to<std::int32_t>;
    { mesh_adapter.GetMPISize() } -> std::convertible_to<std::int32_t>;
    { mesh_adapter.GetGlobalIdOfFirstLocalElement() } -> std::convertible_to<std::int64_t>;
    { mesh_adapter.GetElementLevel(elem_handle) } -> std::convertible_to<std::int32_t>;
    { mesh_adapter.GetGlobalTreeId(elem_handle) } -> std::convertible_to<std::int64_t>;
    mesh_adapter.MapReferenceToPhysical(elem_handle, elementReferenceCoordinates, physicalCoordinates);
};

/* Indicator how the point coordinates of the VTK cells are obtained */ 
enum class GeometryEvaluation
{
    /* Evaluate the mesh geometry directly at the equispaced nodes (exact for multilinear trees) */
    AtEquispacedNodes,
    /* Evaluate the geometry at the GLL nodes and interpolate it like the solution */
    InterpolatedFromGaussLobattoNodes
};

/* A scalar variable, stored for all local elements of the mesh */
struct Variable
{
    std::string name;
    std::span<const double> values;
};

/** Writes nodal DG data on quadrilaterals (DIM = 2) or hexahedra (DIM = 3)
 * as VTK Lagrange cells into a .vtu file, using the UnstructuredGridWriter.
 * The dimensionality of the data is given as the template paramater DIM and
 * the nubmer of points per element per dimension is given by N.
 * A tensor product structure on the element is assumed, exhibing N^DIM values
 * per element.
 */
template <std::int32_t DIM, std::int32_t N>
class LagrangeWriter
{
    static_assert(DIM == 2 || DIM == 3, "The LagrangeWriter only supports quadrilaterals (2D) and hexahedra (3D).");
    static_assert(N > 1, "At least 2 points per dimension (polynomial degree >= 1) are required.");

public:
    using Interpolation = LagrangeInterpolation<DIM, N>;
    using CellTraits = LagrangeCellTraits<DIM>;

    static constexpr std::int32_t kDim = DIM;
    static constexpr std::int32_t kNumPointsPerDim = N;
    static constexpr std::int32_t kPolyDeg = N - 1;
    static constexpr std::int32_t kNumPointsPerElement = IntegerPower(N, DIM);

    explicit LagrangeWriter(std::span<const double> gaussLobattoNodes1D,
                            GeometryEvaluation selectedGeometryEvaluation = GeometryEvaluation::AtEquispacedNodes);

    /** Writes all local elements and the given variables to the .vtu file */
    template <MeshAdapter TMeshAdapter>
    void Write(const std::string& fileName, const TMeshAdapter& mesh_adapter,
               const std::vector<Variable>& fields) const;


    /** Every MPI ranks writes it's own .vtu file and rank 0 additionally writes the .pvtu file.
     * The output directory must already exist*/
    template <MeshAdapter TMeshAdapter>
    void WriteParallel(const std::filesystem::path& base_path, const TMeshAdapter& mesh_adapter,
                       const std::vector<Variable>& fields) const;

private:
    using ElementValues = typename Interpolation::ElementValues;

    /* Even in 2D coordinates from the t8code site are alwys given by three coordinates */
    static constexpr std::int32_t kPhysicalDimension = 3;
    static constexpr std::size_t kArraySizePerElement = Interpolation::kArraySizePerElement;
    static constexpr std::size_t kReferenceCoordinateArraySize =
        static_cast<std::size_t>(DIM) * kArraySizePerElement;
    static constexpr std::size_t kPhysicalCoordinateArraySize =
        static_cast<std::size_t>(kPhysicalDimension) * kArraySizePerElement;

    /* Create the output file name for each MPI rank */
    static std::string MakePieceFileName(const std::filesystem::path& base_path, std::int32_t mpi_rank, std::int32_t mpi_size);
    static std::filesystem::path RemoveParallelExtension(const std::filesystem::path& base_path);
    void ComputeElementReferenceCoordinates();
    void ComputeVtkPointIndices();
    void ValidateFields(const std::vector<Variable>& fields, std::size_t num_elems) const;
    std::vector<std::int64_t> BuildConnectivity(std::size_t num_elems) const;
    std::vector<std::int64_t> BuildOffsets(std::size_t num_elems) const;
    template <MeshAdapter TMeshAdapter>
    std::vector<double> ComputePointCoordinates(const TMeshAdapter& mesh_adapter) const;
    std::vector<double> ComputePointValues(std::span<const double> field_vals, std::size_t num_elems) const;
    template <MeshAdapter TMeshAdapter>
    void AddCellData(const TMeshAdapter& mesh_adapter, UnstructuredGridWriter& piece) const;
    /* This function reorders the the values from Trixi given in a tensor-product structure to
     * the ordering VTK expects */
    void ScatterToVtkOrder(const ElementValues& tensor_ordered_vals, std::size_t elem_idx,
                           std::int32_t num_components, std::int32_t component,
                           std::vector<double>& point_array) const;
    /* Creates the MPI rank-local piece (points, cells, point data and cell data) without writing it */
    template <MeshAdapter TMeshAdapter>
    UnstructuredGridWriter CreatePiece(const TMeshAdapter& mesh_adapter,
                                       const std::vector<Variable>& fields) const;

    Interpolation interpolation_;
    GeometryEvaluation geometry_evaluation_;

    /* Element reference coordinates in [0, 1]^DIM at which the geometry is evaluated, in tensor order (i fastest dimension),
     * DIM values per point. */
    std::array<double, kReferenceCoordinateArraySize> element_reference_coordinates_{};

    /* Mapping from a VTK point index to a tensor-structure index */
    std::array<std::int32_t, kArraySizePerElement> vtk_point_indices_{};
};

template <std::int32_t DIM, std::int32_t N>
LagrangeWriter<DIM, N>::LagrangeWriter(std::span<const double> gaussLobattoNodes1D,
                                                       GeometryEvaluation selectedGeometryEvaluation)
    : interpolation_(gaussLobattoNodes1D), geometry_evaluation_(selectedGeometryEvaluation)
{
    this->ComputeElementReferenceCoordinates();
    this->ComputeVtkPointIndices();
}

template <std::int32_t DIM, std::int32_t N>
template <MeshAdapter TMeshAdapter>
UnstructuredGridWriter LagrangeWriter<DIM, N>::CreatePiece(const TMeshAdapter& mesh_adapter, const std::vector<Variable>& fields) const
{
    static_assert(TMeshAdapter::kDim == DIM, "The mesh adapter and the writer must have the same dimension.");

    const std::size_t num_elems = mesh_adapter.GetNumberOfLocalElements();
    const std::size_t num_points = num_elems * kArraySizePerElement;

    this->ValidateFields(fields, num_elems);

    UnstructuredGridWriter piece(static_cast<std::int64_t>(num_points),
                                      static_cast<std::int64_t>(num_elems));
    piece.SetPoints(this->ComputePointCoordinates(mesh_adapter));
    piece.SetCells(this->BuildConnectivity(num_elems), this->BuildOffsets(num_elems),
                   std::vector<std::uint8_t>(num_elems, CellTraits::kVtkCellType));

    /* Interpolate each one to the equispaced nodes and add it as point data */
    for (const Variable& field : fields)
    {
        piece.AddPointData(field.name, 1, this->ComputePointValues(field.values, num_elems));
    }

    this->AddCellData(mesh_adapter, piece);
    return piece;
}

template <std::int32_t DIM, std::int32_t N>
template <MeshAdapter TMeshAdapter>
void
LagrangeWriter<DIM, N>::Write(const std::string& fileName, const TMeshAdapter& mesh_adapter,
                              const std::vector<Variable>& fields) const
{
    const UnstructuredGridWriter piece = this->CreatePiece(mesh_adapter, fields);
    piece.Write(fileName);
}

template <std::int32_t DIM, std::int32_t N>
template <MeshAdapter TMeshAdapter>
void
LagrangeWriter<DIM, N>::WriteParallel(const std::filesystem::path& base_path,
                                      const TMeshAdapter& mesh_adapter,
                                      const std::vector<Variable>& fields) const
{
    const auto mpi_rank = static_cast<std::int32_t>(mesh_adapter.GetMPIRank());
    const auto mpi_size = static_cast<std::int32_t>(mesh_adapter.GetMPISize());
    const bool hasValidRank = mpi_size >= 1 && mpi_rank >= 0 && mpi_rank < mpi_size;
    if (!hasValidRank)
    {
        cmc_err_msg("An invalid MPI rank or communicator size has been received.");
    }

    const std::filesystem::path normalized_base_path = this->RemoveParallelExtension(base_path);
    const std::filesystem::path output_directory = normalized_base_path.parent_path();
    const std::filesystem::path piece_path =
        output_directory / this->MakePieceFileName(normalized_base_path, mpi_rank, mpi_size);

    const UnstructuredGridWriter piece = this->CreatePiece(mesh_adapter, fields);
    piece.Write(piece_path.string());

    const bool is_root_rank = (mpi_rank == 0);
    if (not is_root_rank)
    {
        return;
    }

    std::vector<std::string> piece_sources(static_cast<std::size_t>(mpi_size));

    /* Lists the piece file of every rank, relative to the directory of the .pvtu file */
    std::ranges::transform(std::views::iota(0, mpi_size), piece_sources.begin(),
                           [this, &normalized_base_path, mpi_size](const std::int32_t rank)
                           {
                               return this->MakePieceFileName(normalized_base_path, rank, mpi_size);
                           });

    const std::filesystem::path parallel_file_path =
        output_directory / (normalized_base_path.filename().string() + ".pvtu");
    const auto parallel_writer = ParallelUnstructuredGridWriter(piece, std::move(piece_sources));
    parallel_writer.Write(parallel_file_path.string());
}

/* Craete the file name for each MPI rank */
template <std::int32_t DIM, std::int32_t N>
std::string
LagrangeWriter<DIM, N>::MakePieceFileName(const std::filesystem::path& base_path,
                                          std::int32_t mpi_rank, std::int32_t mpi_size)
{
    constexpr std::size_t minimumRankDigits = 4;
    const std::size_t digitsOfLargestRank = std::to_string(std::max(mpi_size - 1, 0)).size();
    const std::size_t rankDigits = std::max(minimumRankDigits, digitsOfLargestRank);

    const std::string baseName = RemoveParallelExtension(base_path).filename().string();
    return std::format("{}_rank{:0{}}.vtu", baseName, mpi_rank, rankDigits);
}

/* Trim the .pvtu extension if the file name already exhibits it*/
template <std::int32_t DIM, std::int32_t N>
std::filesystem::path
LagrangeWriter<DIM, N>::RemoveParallelExtension(const std::filesystem::path& base_path)
{
    const bool has_parallel_extension = (base_path.extension() == ".pvtu");
    if (has_parallel_extension)
    {
        return std::filesystem::path(base_path).replace_extension();
    }
    return base_path;
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeWriter<DIM, N>::ComputeElementReferenceCoordinates()
{
    const bool use_gll_nodes = (this->geometry_evaluation_ == GeometryEvaluation::InterpolatedFromGaussLobattoNodes);
    const auto& nodes1D = (use_gll_nodes ? this->interpolation_.GetGaussLobattoNodes1D() : this->interpolation_.GetEquispacedNodes1D());

    /* Map alle the DG coordinates of each direction from [-1, 1] to the element reference coordinates [0, 1] */
    for (std::int32_t tensor_index = 0; tensor_index < kNumPointsPerElement; ++tensor_index)
    {
        const auto node_indices = this->interpolation_.ComputeNodeIndices(tensor_index);
        const std::size_t first_coord = static_cast<std::size_t>(DIM) * static_cast<std::size_t>(tensor_index);

        /* Loop over all directions and store the reference coordinate of the node in that direction */
        for (std::size_t direction = 0; direction < node_indices.size(); ++direction)
        {
            const double dg_coord = nodes1D[static_cast<std::size_t>(node_indices[direction])];
            this->element_reference_coordinates_[first_coord + direction] = 0.5 * (dg_coord + 1.0);
        }
    }
}

template <std::int32_t DIM, std::int32_t N>
void LagrangeWriter<DIM, N>::ComputeVtkPointIndices()
{
    /* Map every tensor index to the VTK point index of its node */
    std::ranges::transform(std::views::iota(0, kNumPointsPerElement), this->vtk_point_indices_.begin(),
                           [this](const std::int32_t tensor_index)
                           {
                               const auto node_indices = this->interpolation_.ComputeNodeIndices(tensor_index);
                               return CellTraits::ComputeVtkPointIndex(node_indices, kPolyDeg);
                           });
}

template <std::int32_t DIM, std::int32_t N>
void LagrangeWriter<DIM, N>::ValidateFields(const std::vector<Variable>& fields,
                                                            std::size_t num_elems) const
{
    const std::size_t expected_size = num_elems * kArraySizePerElement;

    /* Checks whether a variable's length does not match the local mesh */
    const auto mismatched_field = std::ranges::find_if(fields,
                                                       [expected_size](const Variable& field)
                                                       {
                                                           return field.values.size() != expected_size;
                                                       });
    const bool has_mismatching_field = mismatched_field != fields.end();
    if (has_mismatching_field)
    {
        cmc_err_msg("The field '", mismatched_field->name, "' does not have (number of local elements) * N^dim values");
    }
}

template <std::int32_t DIM, std::int32_t N>
std::vector<std::int64_t>
LagrangeWriter<DIM, N>::BuildConnectivity(std::size_t num_elems) const
{
    /* Points are not shared between elements and are written in VTK order,
     * so the connectivity is simply 0, 1, 2, ... */
    std::vector<std::int64_t> connectivity(num_elems * kArraySizePerElement);
    std::ranges::iota(connectivity, std::int64_t{0});
    return connectivity;
}

template <std::int32_t DIM, std::int32_t N>
std::vector<std::int64_t>
LagrangeWriter<DIM, N>::BuildOffsets(std::size_t num_elems) const
{
    constexpr auto num_points_per_elem = static_cast<std::int64_t>(kNumPointsPerElement);
    std::vector<std::int64_t> offsets(num_elems);

    /* Each offset is the end of the element's point block: (elem_idx + 1) * N^dim */
    std::ranges::transform(std::views::iota(std::size_t{1}, num_elems + 1), offsets.begin(),
                           [](const std::size_t elem_count)
                           {
                               return static_cast<std::int64_t>(elem_count) * num_points_per_elem;
                           });
    return offsets;
}

template <std::int32_t DIM, std::int32_t N>
template <MeshAdapter TMeshAdapter>
std::vector<double> LagrangeWriter<DIM, N>::ComputePointCoordinates(
    const TMeshAdapter& mesh_adapter) const
{
    const auto& local_elems = mesh_adapter.GetLocalElements();
    const std::size_t num_elems = mesh_adapter.GetNumberOfLocalElements();
    const std::size_t num_points = num_elems * kArraySizePerElement;
    const bool interpolateGeometry =
        this->geometry_evaluation_ == GeometryEvaluation::InterpolatedFromGaussLobattoNodes;

    std::vector<double> point_coords(static_cast<std::size_t>(kPhysicalDimension) * num_points, 0.0);
    std::array<double, kPhysicalCoordinateArraySize> elem_physical_coords{};
    ElementValues tensor_ordered_component{};
    ElementValues equispaced_component{};

    /* Iterate over all local elements, evaluate the geometry at the reference ponts and store it
     * in the order induced by VTK */
    for (std::size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx)
    {
        mesh_adapter.MapReferenceToPhysical(local_elems[elem_idx], this->element_reference_coordinates_,
                                           elem_physical_coords);

        /* Loop over the x, y and z components of the physical coordinates. */
        for (std::int32_t component = 0; component < kPhysicalDimension; ++component)
        {
            /* Extracts this component from the interleaved (x, y, z) coordinates of all element points */
            std::ranges::copy(elem_physical_coords | std::views::drop(component) |
                                  std::views::stride(kPhysicalDimension),
                              tensor_ordered_component.begin());

            if (interpolateGeometry)
            {
                this->interpolation_.InterpolateToEquispaced(tensor_ordered_component, equispaced_component);
            }
            else
            {
                equispaced_component = tensor_ordered_component;
            }

            this->ScatterToVtkOrder(equispaced_component, elem_idx, kPhysicalDimension, component,
                                    point_coords);
        }
    }

    return point_coords;
}

template <std::int32_t DIM, std::int32_t N>
std::vector<double>
LagrangeWriter<DIM, N>::ComputePointValues(std::span<const double> field_vals, std::size_t num_elems) const
{
    std::vector<double> point_vals(num_elems * kArraySizePerElement, 0.0);
    ElementValues equispaced_vals{};

    /* Interpolate the element's GLL values to the equispaced nodes and store them in VTK order */
    for (std::size_t elem_idx = 0; elem_idx < num_elems; ++elem_idx)
    {
        const auto elem_vals = field_vals.subspan(elem_idx * kArraySizePerElement, kArraySizePerElement);
        this->interpolation_.InterpolateToEquispaced(elem_vals, equispaced_vals);
        this->ScatterToVtkOrder(equispaced_vals, elem_idx, 1, 0, point_vals);
    }

    return point_vals;
}

template <std::int32_t DIM, std::int32_t N>
template <MeshAdapter TMeshAdapter>
void LagrangeWriter<DIM, N>::AddCellData(const TMeshAdapter& mesh_adapter,
                                         UnstructuredGridWriter& piece) const
{
    const auto& local_elems = mesh_adapter.GetLocalElements();
    const std::size_t num_elems = mesh_adapter.GetNumberOfLocalElements();
    const auto mpi_rank = static_cast<std::int32_t>(mesh_adapter.GetMPIRank());
    const auto globalIdOfFirstLocalElement = static_cast<std::int64_t>(mesh_adapter.GetGlobalIdOfFirstLocalElement());

    std::vector<std::int32_t> levels(num_elems);
    std::vector<std::int64_t> tree_ids(num_elems);
    std::vector<std::int64_t> global_elem_ids(num_elems);
    std::vector<std::int32_t> mpi_ranks(num_elems, mpi_rank);

    /* Query the refinement level of every local element */
    std::ranges::transform(local_elems, levels.begin(),
                           [&mesh_adapter](const auto& elem_handle)
                           {
                               return static_cast<std::int32_t>(mesh_adapter.GetElementLevel(elem_handle));
                           });

    /* Query the global tree id of every local element */
    std::ranges::transform(local_elems, tree_ids.begin(),
                           [&mesh_adapter](const auto& elem_handle)
                           {
                               return static_cast<std::int64_t>(mesh_adapter.GetGlobalTreeId(elem_handle));
                           });

    /* Construct the global element ids; they are consecutive, starting at the id of the first local element */
    std::ranges::iota(global_elem_ids, globalIdOfFirstLocalElement);

    /* Add the gatehred cell-data */
    piece.AddCellData("level", 1, std::move(levels));
    piece.AddCellData("tree_id", 1, std::move(tree_ids));
    piece.AddCellData("mpi_rank", 1, std::move(mpi_ranks));
    piece.AddCellData("element_id", 1, std::move(global_elem_ids));
}

template <std::int32_t DIM, std::int32_t N>
void
LagrangeWriter<DIM, N>::ScatterToVtkOrder(const ElementValues& tensor_ordered_vals,
                                          std::size_t elem_idx,
                                          std::int32_t num_components,
                                          std::int32_t component,
                                          std::vector<double>& point_array) const
{
    const std::size_t first_point_of_elem = elem_idx * kArraySizePerElement;
    const auto componentStride = static_cast<std::size_t>(num_components);
    const auto componentOffset = static_cast<std::size_t>(component);

    /* Iterate over all nodes of the element in tensor order and write each value to the position of its point in VTK order */
    for (std::size_t tensor_index = 0; tensor_index < kArraySizePerElement; ++tensor_index)
    {
        const auto vtk_point_idx = static_cast<std::size_t>(this->vtk_point_indices_[tensor_index]);
        const std::size_t point_idx = first_point_of_elem + vtk_point_idx;
        point_array[point_idx * componentStride + componentOffset] = tensor_ordered_vals[tensor_index];
    }
}

}

#endif /* !CMC_OUTPUT_TRIXI_VTK_LAGRANGE_WRITER_HXX */
