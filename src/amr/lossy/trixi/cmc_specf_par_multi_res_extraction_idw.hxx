#ifndef CMC_AMR_LOSSY_TRIXI_SPECF_PAR_MULTI_RES_EXTRACTION_IDW_HXX
#define CMC_AMR_LOSSY_TRIXI_SPECF_PAR_MULTI_RES_EXTRACTION_IDW_HXX

#include "cmc.hxx"
#include "amr/lossy/cmc_par_multi_res_extraction_util.hxx"
#include "amr/lossy/cmc_par_multi_res_error_mesh.hxx"
#include "amr/lossy/cmc_par_multi_res_idw_interpolation_util.hxx"
#include "mpi/cmc_mpi.hxx"
#include "t8code/cmc_t8_mesh.hxx"
#include "t8code/cmc_t8_adaptation_callbacks.hxx"
#include "utilities/cmc_compression_schema.hxx"
#include "amr/lossy/trixi/cmc_par_multi_res_util.hxx"

#include <t8_forest/t8_forest_partition.h>

#include <string>
#include <span>
#include <filesystem>
#include <concepts>
#include <iterator>
#include <vector>

namespace cmc::par::lossy::multi_res::idw::trixi
{

/* A switch to write out intermediate data during the compression */
constexpr bool kWriteVTKCompressionStep = false;

/* Forward declaration of the general compression variable */
template<ArithmeticType T, int32_t DIM, int32_t N>
class CompressionVariableMultiData;

/* Typedef for the general case with one data point per variable */
template<ArithmeticType T, int32_t DIM>
using CompressionVariable = CompressionVariableMultiData<T, DIM, int32_t{1}>;

/* Forward declaration of the DataOuptut struct holding the compressed data to be writetn to disk */
template<ArithmeticType T>
struct DataOutput;

template<ArithmeticType T, int32_t DIM, int32_t N>
struct IntraElemSpecfEncodingData;

template<class It, class V = std::vector<std::iter_value_t<It>>>
concept vector_iterator =
    std::same_as<It, typename V::iterator>        ||
    std::same_as<It, typename V::const_iterator>  ||
    std::same_as<It, typename V::reverse_iterator> ||
    std::same_as<It, typename V::const_reverse_iterator>;

/* Actual class definition of the compression variable */
template<ArithmeticType T, int32_t DIM, int32_t N>
class CompressionVariableMultiData
{
public:
    CompressionVariableMultiData() = delete;
    CompressionVariableMultiData(std::string name, t8_forest_t forest, const std::span<T> data,
                                 const std::vector<ErrorDomain>& error_domains,
                                 const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates = std::vector<cmc::util::idw::Coordinate<DIM>>(1));

    void Compress();
    void WriteCompressedData(const std::string& file_name);
    
    void SetMaximumInitialElementLevel(const int max_init_elem_level);
    void SetIsMeshAlreadyPartitionedForCoarsening(const bool is_partitioned_for_coarsening);

    //TODO:
    //std::vector<DataOutput<T>> __GetLocalOutputDataInMemory() const;
private:
    /** PRIVATE MESH COMPRESSION ROUTINES **/
    bool IsAlreadyPartitionedForCoarsening() const;
    void DetermineMaxInitElementLevel();
    void EncodeData();
    std::vector<uint64_t> EncodeRootLevelData() const;
    bool IsMeshCompressionProgressing() const;
    std::pair<t8_forest_t, std::vector<T>> Repartition(t8_forest_t adapted_mesh, std::vector<T>& adapted_data);
    std::pair<t8_forest_t, std::vector<T>> Repartition(t8_forest_t adapted_mesh, std::vector<T>& adapted_data, const SizeType partition_bound);
    std::pair<t8_forest_t, std::vector<T>> RepartitionForCompressionIteration(t8_forest_t mesh, std::vector<T>& data, const SizeType previous_bound);
    bool IsCoarsePredictorExtractionProgressing() const;
    void CollectCoarseLevelPredictionPyramid();
    std::vector<uint64_t> EncodeMeshLevelData(const size_t num_indication_bits, cmc::bits::vector_view_in_memory& lvl_view, const std::vector<ElemEncodingData<T, DIM>>& lvl_encoding_data,
                                              cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& entropy_coder);

    /** PRIVATE INTRA-ELEMENT COMPRESSION ROUTINES **/
    bool HasIntraElementCompression() const;
    std::vector<T> CollectIntraElementPredictionPyramid(const int num_local_mesh_elems);
    std::vector<T> CollectIntraElementPredictionPyramid(const int num_local_mesh_elems) requires (N == 1);
    template<vector_iterator Iter> void PerformIntraElementCompression(std::vector<T>& elem_avg_data, Iter first_intra_elem_data_lvl, const SizeType partition_bound);
    std::vector<uint64_t> EncodeIntraElemData(cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& intra_elem_entropy_coder);
    
    /* SPECIALIZED PRIVATE INTRA-ELEMENT COMPRESSION ROUTINES */
    std::vector<T> CollectIntraElementPredictionPyramid(const int num_local_mesh_elems) requires ((DIM == 2) && (N == 4));
    template<vector_iterator Iter> void PerformIntraElementCompression(std::vector<T>& elem_avg_data, Iter first_intra_elem_data_lvl, const SizeType partition_bound) requires ((DIM == 2) && (N == 4));
    std::vector<uint64_t> EncodeIntraElemData(cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& intra_elem_entropy_coder) requires ((DIM == 2) && (N == 4));
    std::vector<T> CollectIntraElementPredictionPyramid(const int num_local_mesh_elems) requires ((DIM == 2) && (N == 6));
    template<vector_iterator Iter> void PerformIntraElementCompression(std::vector<T>& elem_avg_data, Iter first_intra_elem_data_lvl, const SizeType partition_bound) requires ((DIM == 2) && (N == 6));
    std::vector<uint64_t> EncodeIntraElemData(cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& intra_elem_entropy_coder) requires ((DIM == 2) && (N == 6));
    
    /** PRIVATE OUTPUT ROUTINES **/
    void GenerateOuputStreams(const std::vector<PartitionInfo>& global_partition_info);
    void AppendVariableHeaderToStream(std::vector<uint64_t>& stream, const SizeType global_byte_count, const SizeType start_root_level_encoding_offset,
                                      const int mesh_compression_levels, const std::vector<SizeType>& global_bytes_per_level);
    std::vector<std::vector<uint64_t>> AdjustLevelMeshEncodings(const std::vector<PartitionInfo>& partition_info, const int num_global_mesh_encoding_steps,
                                                               const int num_global_encoding_steps);
    void CollectMeshEncodingOnTheRootRank(const std::vector<PartitionInfo>& global_partition_info, const SizeType num_global_encoding_steps, const SizeType num_global_mesh_encoding_steps, const std::vector<std::vector<uint64_t>>& offseted_level_mesh_encodings);
    uint64_t ComputeGlobalFileSize(const std::vector<PartitionInfo>& global_partition_info) const;
    std::vector<PartitionInfo> GatherPartitionInfo();

    /** PRIVATE MEMBERS **/
    /* The name of the variable */
    std::string name_;

    /* The input data for the compression */
    AmrMesh mesh_;
    const std::span<T> init_data_;
    uint64_t num_global_init_elements_{0};
    int32_t max_init_elem_level_{kMaxPresentElementLevelUnknown};

    /* The MPI communicator to use (which is extracted from the mesh) */
    MPI_Comm comm_{MPI_COMM_NULL};
    int comm_size_{1}, comm_rank_{0};

    /* The current data during the extraction */
    std::vector<T> data_;

    /* The permitted error domains */
    const std::vector<ErrorDomain> error_domains_;

    /* The reference coordinates of the DG coefficients per element */
    std::vector<cmc::util::idw::Coordinate<DIM>> reference_coordinates_;

    std::vector<std::vector<T>> data_pyramid_;
    int mesh_coarsening_steps_{0};
    int prediction_step_{0};
    std::vector<SizeType> level_partition_offset_;
    std::unique_ptr<ErrorMesh> error_mesh_;

    /* Counter of the applied compression steps */
    int compression_step_{0};

    /* Members filled by the mesh coarsening compression */
    std::vector<cmc::bits::vector> coarsening_indications_;
    std::vector<std::vector<ElemEncodingData<T, DIM>>> level_elements_encodings_;

    /* Information about the compression partitioning of the single steps */
    std::vector<PartitionInfo> level_partitioning_info_;

    /* Members filled by the intra element compression */
    std::vector<IntraElemSpecfEncodingData<T, DIM, N>> intra_elem_encodings_;

    /* Encoded data after the compression */
    std::vector<uint64_t> serialized_entropy_dictionary_;
    std::vector<std::vector<uint64_t>> levelwise_encoded_data_;
    std::vector<uint64_t> serialized_intra_element_entropy_dictionary_;
    std::vector<uint64_t> intra_elem_encoded_data_;

    /* Flag whether the data is already partitioned for coarsening */
    bool is_initially_partitioned_for_coarsening_{false};
    
    /* Mesh Encoding after the compression */
    std::vector<SizeType> num_elements_per_level_;
    std::vector<uint64_t> global_mesh_encoding_; //Only filled by the root rank

    /* Error Mesh Encoding */
    uint64_t error_mesh_encoding_size_bytes_{0};
    std::vector<uint64_t> error_mesh_encoding_; //Only filled by the root rank

    /* Data to be written out generated after compression */
    uint64_t global_compressed_byte_count_{0};
    std::vector<DataOutput<T>> output_streams_;

    /* A flag whether the decompression has been carried out and the file been closed */
    bool is_already_compressed_{false};
};

}

#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw.txx"

#endif /* !CMC_AMR_LOSSY_TRIXI_SPECF_PAR_MULTI_RES_EXTRACTION_IDW_HXX */
