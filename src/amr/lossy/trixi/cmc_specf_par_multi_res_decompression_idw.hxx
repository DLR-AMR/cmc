#ifndef CMC_AMR_LOSSY_TRIXI_PAR_MULTI_RES_DECOMPRESSION_HXX
#define CMC_AMR_LOSSY_TRIXI_PAR_MULTI_RES_DECOMPRESSION_HXX

#include "cmc.hxx"
#include "amr/lossy/cmc_par_multi_res_extraction_util.hxx"
#include "amr/lossy/cmc_par_multi_res_error_mesh.hxx"
#include "amr/lossy/cmc_par_multi_res_idw_interpolation_util.hxx"
#include "mpi/cmc_mpi.hxx"
#include "t8code/cmc_t8_mesh.hxx"
#include "t8code/cmc_t8_adaptation_callbacks.hxx"
#include "utilities/cmc_compression_schema.hxx"
#include "utilities/cmc_bits_stream_decoder.hxx"
#include "amr/lossy/cmc_par_multi_res_idw_interpolation_util.hxx"
#include "amr/lossy/trixi/cmc_par_multi_res_util.hxx"

#include <t8_forest/t8_forest_partition.h>

#include <string>
#include <span>
#include <filesystem>

/* Include some decompression utilities */
#include "amr/lossy/trixi/cmc_specf_par_multi_res_decompression_idw_util.txx"

namespace cmc::par::lossy::multi_res::idw::trixi
{

/* Switch to write out intermediate data from the decompression steps */
constexpr bool kWriteVTKDecompressionStepData = false;

/* Actual class definition of the decompression variable */
template<ArithmeticType T, int32_t DIM, int32_t N>
class DecompressionVariableMultiData
{
public:
    DecompressionVariableMultiData() = delete;
    DecompressionVariableMultiData(const std::string& file_name, const MPI_Comm comm, const t8_cmesh_t cmesh, const t8_scheme* scheme);

    /* The decompressor cannot be copied or moved */
    DecompressionVariableMultiData(const DecompressionVariableMultiData&) = delete;
    DecompressionVariableMultiData& operator=(const DecompressionVariableMultiData&) = delete;
    DecompressionVariableMultiData(DecompressionVariableMultiData&&) = delete;
    DecompressionVariableMultiData& operator=(DecompressionVariableMultiData&&) = delete;

    ~DecompressionVariableMultiData();

    //void Decompress(const int max_decompression_level = kMaxDecompressionLevelUndefined);
    void Decompress();

    std::pair<t8_forest_t, std::vector<T>> GetDecompressedData();

private:
    /* Input routines */
    void InquireCompressionInfo();
    const uint64_t* OpenSharedLevelDataWindow(const int level);
    void CloseSharedLevelDataWindow();

    /* Mesh Compression routines */
    t8_forest_t RepartitionInitMesh(t8_forest_t adapted_forest);
    void DecodeRootLevelValues();
    void SetStartPositionForStreamDecoder(cmc::bits::StreamDecoder<SymbolType>& stream_decoder, const cmc::bits::vector_view level_encoding, const cmc::bits::vector_view lvl_mesh, const std::vector<LevelPartition>& level_partition_info, const SizeType mesh_offset, const SizeType num_local_elems);
    void DecodeMeshCompressionSteps();
    std::pair<t8_forest_t, std::vector<T>> RepartitionForRefinementIteration(t8_forest_t mesh, std::vector<T>& data);
    void CreateGhostLayerOnMesh();
    void ReconstructErrorMesh();
    void TrimDataToMeshLocalElementsOnly();

    /* General implmentation for the intra-element compression */
    void SetStartPositionForIntraElemStreamDecoder(cmc::bits::StreamDecoder<SymbolType>& stream_decoder, const cmc::bits::vector_view level_encoding, const std::vector<LevelPartition>& level_partition_info, const SizeType mesh_offset, const SizeType num_local_elems);
    void DecodeIntraElementSteps();

    /* Specialized Implementations for intr-element compression */
    void DecodeIntraElementSteps() requires (DIM == 2 && N == 4);
    void DecodeIntraElementSteps() requires (DIM == 2 && N == 6);

    /* File containing the compressed data */
    const std::string file_name_;

    /* Partition table in order to find the best-suited starting position */
    std::vector<LevelPartition> levelwise_partition_info_;

    /* The handle to the compressed file */
    MPI_File fhandle_;

    /* Infos extracted from the preamble */
    CompressionInfoStruct compression_info_;

    /* The reference coordinates of the DG coefficients per element */
    std::vector<cmc::util::idw::Coordinate<DIM>> reference_coordinates_;

    /* The current AMR mesh */
    AmrMesh mesh_;

    /* The current data during the decompression */
    std::vector<T> data_;

    /* Indicator of the maximum desired decompression level */
    int max_decompression_level{kMaxDecompressionLevelUndefined};

    /* MPI communciators */
    const MPI_Comm comm_{MPI_COMM_NULL};
    int comm_rank_{0}, comm_size_{1};
    MPI_Comm shm_comm_{MPI_COMM_NULL};
    int shm_rank_{0}, shm_size_{1};

    /* Shared memory window */
    MPI_Win lvl_window_;

    /* A decoder */
    cmc::bits::StreamDecoder<SymbolType> stream_decoder_;

    /* The utilized error mesh */
    std::unique_ptr<ErrorMesh> error_mesh_;

    /* A step counter for the compression */
    int decompression_step_idx_{0};

    /* A flag whether the decompression has been carried out and the file been closed */
    bool is_already_decompressed_{false};
};

/* Typedef for the general case with one data point per variable */
template<ArithmeticType T, int32_t DIM>
using DecompressionVariable = DecompressionVariableMultiData<T, DIM, int32_t{1}>;

}

/* Include the general class implementations */
#include "amr/lossy/trixi/cmc_specf_par_multi_res_decompression_idw.txx"

#endif /* !CMC_AMR_LOSSY_TRIXI_PAR_MULTI_RES_DECOMPRESSION_HXX */
