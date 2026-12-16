#ifndef CMC_AMR_COMPRESSION_UTILS_HXX
#define CMC_AMR_COMPRESSION_UTILS_HXX

#include "cmc.hxx"
#include "utilities/cmc_bits_vector_view.hxx"
#include "mpi/cmc_mpi.hxx"
#include "t8code/cmc_t8_mesh.hxx"

#include <concepts>
#include <vector>
#include <bit>
#include <cstdlib>

namespace cmc::par
{

constexpr int kTagFullLevelWiseMeshEncoding = 1000;

template<typename T>
concept ArithmeticType = (std::is_arithmetic_v<T> && std::is_fundamental_v<T>);

template<typename T>
concept OneByteArithmeticType = (std::is_arithmetic_v<T> && std::is_fundamental_v<T> && (sizeof(T) == 1));

template<typename T>
concept TwoByteArithmeticType = (std::is_arithmetic_v<T> && std::is_fundamental_v<T> && (sizeof(T) == 2));

template<typename T>
concept FourByteArithmeticType = (std::is_arithmetic_v<T> && std::is_fundamental_v<T> && (sizeof(T) == 4));

template<typename T>
concept EightByteArithmeticType = (std::is_arithmetic_v<T> && std::is_fundamental_v<T> && (sizeof(T) == 8));

template<typename T>
concept UnsignedIntegerType = (std::is_unsigned_v<T> && std::is_integral_v<T>);

using OneByteResidualType = uint8_t;

using TwoByteResidualType = uint16_t;

using FourByteResidualType = uint32_t;

using EightByteResidualType = uint64_t;

template<OneByteArithmeticType T>
constexpr inline
uint8_t
TransformToUInteger(const T value)
{
    return std::bit_cast<uint8_t>(value);
}

template<TwoByteArithmeticType T>
constexpr inline
uint16_t
TransformToUInteger(const T value)
{
    return std::bit_cast<uint16_t>(value);
}

template<FourByteArithmeticType T>
constexpr inline
uint32_t
TransformToUInteger(const T value)
{
    return std::bit_cast<uint32_t>(value);
}

template<EightByteArithmeticType T>
constexpr inline
uint64_t
TransformToUInteger(const T value)
{
    return std::bit_cast<uint64_t>(value);
}

template<ArithmeticType T>
inline bool
IsWithinErrorBound(const T decompressed_value, const T init_value, const float permitted_abs_error)
{
    return std::abs(static_cast<double>(decompressed_value) - static_cast<double>(init_value)) <= static_cast<double>(permitted_abs_error);
}

//TODO: Make t8code dependent
/* Set the maximum number of children elements per dimension */
template<int32_t DIM>
constexpr int kNumMaxChildrenElements;
template<>
constexpr int kNumMaxChildrenElements<1> = 2;
template<>
constexpr int kNumMaxChildrenElements<2> = 4;
template<>
constexpr int kNumMaxChildrenElements<3> = 8;


struct PartitionInfo
{
    PartitionInfo() = default;
    PartitionInfo(const uint64_t num_elems_, const uint64_t num_bytes_encoding_)
    : num_elems{num_elems_}, num_bytes_encoding{num_bytes_encoding_} {}
    PartitionInfo(const uint64_t num_elems_)
    : num_elems{num_elems_} {}

    uint64_t num_elems{0};
    uint64_t num_bytes_encoding{0};
};

inline void
CreatePartitionInfoMPIType(MPI_Datatype* partition_info_mpi_type)
{
    /* Define the properties of the custom 'LevelOffset' data type */
    constexpr int num_fields = 2;
    int array_of_blocklengths[] = {1,1};
    MPI_Aint array_of_displacements[num_fields];
    array_of_displacements[0] = offsetof(PartitionInfo, num_elems);
    array_of_displacements[1] = offsetof(PartitionInfo, num_bytes_encoding);
    MPI_Datatype array_of_types[] = {MPI_UINT64_T, MPI_UINT64_T};

    const int ret_val_struct = MPI_Type_create_struct(num_fields, array_of_blocklengths, array_of_displacements,
                                                      array_of_types, partition_info_mpi_type); 
    MPICheckError(ret_val_struct);
    const int ret_val_type_commit = MPI_Type_commit(partition_info_mpi_type);
    MPICheckError(ret_val_type_commit); 
}

struct LevelPartition
{
    LevelPartition() = default;
    LevelPartition(const uint64_t elem_offset_, const uint64_t coding_byte_offset)
    : elem_offset{elem_offset_}, coding_byte_offset{coding_byte_offset} {}
    
    uint64_t elem_offset{0};
    uint64_t coding_byte_offset{0};
};

template<OneByteArithmeticType T>
inline std::vector<T>
GetRootLevelValuesFromView(cmc::bits::vector_view lvl_data_start_view, const t8_gloidx_t mesh_offset, const t8_locidx_t num_local_elems, const std::vector<LevelPartition>& level_partition)
{
    cmc_assert(level_partition.size() >= 1);

    /* Find the first relevant parition that is larger than the mesh offset */
    auto start_partition_iter = level_partition.begin();
    for (auto partition_iter = level_partition.begin(); partition_iter != level_partition.end(); ++partition_iter)
    {
        if (partition_iter->elem_offset > static_cast<uint64_t>(mesh_offset))
        {
           break;
        } else
        {
            start_partition_iter = partition_iter;
        }
    }

    /* Set the level view accordingly to the mesh offset and the previous partition */
    const uint64_t num_vals_to_skip = static_cast<uint64_t>(mesh_offset) - start_partition_iter->elem_offset;
    lvl_data_start_view.MoveToOffsetBitInStream(start_partition_iter->coding_byte_offset * cmc::bits::kCharBit
                                                + num_vals_to_skip * sizeof(T) * cmc::bits::kCharBit);
    
    std::vector<T> data;
    data.reserve(num_local_elems);

    int num_reamining_elements{num_local_elems};

    uint64_t last_element_offset = static_cast<uint64_t>(mesh_offset);
    for (auto partition_iter = std::next(start_partition_iter); partition_iter != level_partition.end(); ++partition_iter)
    {
        /* Compute the next contigupus value sequence and extract it */
        const int max_elems_to_extract = std::min<int>(static_cast<int>(partition_iter->elem_offset - last_element_offset), num_reamining_elements);

        for (int elem_idx{0}; elem_idx < max_elems_to_extract; ++elem_idx)
        {
            const OneByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<OneByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
            data.push_back(std::bit_cast<T>(uvalue));
        }

        last_element_offset = partition_iter->elem_offset;
        num_reamining_elements -= max_elems_to_extract;

        if (num_reamining_elements <= 0) {break;}

        /* Move to the next value sequence start */
        lvl_data_start_view.MoveToNextVectorValueStart();
    }

    /* If there are still elements missing, they lay contiguoulsy in memory at that point and can be extracted */
    for (int elem_idx{0}; elem_idx < num_reamining_elements; ++elem_idx)
    {
        const OneByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<OneByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
        data.push_back(std::bit_cast<T>(uvalue));
    }

    return data;
}

template<TwoByteArithmeticType T>
inline std::vector<T>
GetRootLevelValuesFromView(cmc::bits::vector_view lvl_data_start_view, const t8_gloidx_t mesh_offset, const t8_locidx_t num_local_elems, const std::vector<LevelPartition>& level_partition)
{
    cmc_assert(level_partition.size() >= 1);

    /* Find the first relevant parition that is larger than the mesh offset */
    auto start_partition_iter = level_partition.begin();
    for (auto partition_iter = level_partition.begin(); partition_iter != level_partition.end(); ++partition_iter)
    {
        if (partition_iter->elem_offset > static_cast<uint64_t>(mesh_offset))
        {
           break;
        } else
        {
            start_partition_iter = partition_iter;
        }
    }

    /* Set the level view accordingly to the mesh offset and the previous partition */
    const uint64_t num_vals_to_skip = static_cast<uint64_t>(mesh_offset) - start_partition_iter->elem_offset;
    lvl_data_start_view.MoveToOffsetBitInStream(start_partition_iter->coding_byte_offset * cmc::bits::kCharBit
                                                + num_vals_to_skip * sizeof(T) * cmc::bits::kCharBit);
    std::vector<T> data;
    data.reserve(num_local_elems);

    int num_reamining_elements{num_local_elems};

    uint64_t last_element_offset = static_cast<uint64_t>(mesh_offset);

    for (auto partition_iter = std::next(start_partition_iter); partition_iter != level_partition.end(); ++partition_iter)
    {
        /* Compute the next contigupus value sequence and extract it */
        const int max_elems_to_extract = std::min<int>(static_cast<int>(partition_iter->elem_offset - last_element_offset), num_reamining_elements);

        for (int elem_idx{0}; elem_idx < max_elems_to_extract; ++elem_idx)
        {
            const TwoByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<TwoByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
            data.push_back(std::bit_cast<T>(uvalue));
        }

        last_element_offset = partition_iter->elem_offset;
        num_reamining_elements -= max_elems_to_extract;

        if (num_reamining_elements <= 0) {break;}

        /* Move to the next value sequence start */
        lvl_data_start_view.MoveToNextVectorValueStart();
    }

    /* If there are still elements missing, they lay contiguoulsy in memory at that point and can be extarcted */
    for (int elem_idx{0}; elem_idx < num_reamining_elements; ++elem_idx)
    {
        const TwoByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<TwoByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
        data.push_back(std::bit_cast<T>(uvalue));
    }

    return data;
}

template<FourByteArithmeticType T>
inline std::vector<T>
GetRootLevelValuesFromView(cmc::bits::vector_view lvl_data_start_view, const t8_gloidx_t mesh_offset, const t8_locidx_t num_local_elems, const std::vector<LevelPartition>& level_partition)
{
    cmc_assert(level_partition.size() >= 1);

    /* Find the first relevant partition that is larger than the mesh offset */
    auto start_partition_iter = level_partition.begin();
    for (auto partition_iter = level_partition.begin(); partition_iter != level_partition.end(); ++partition_iter)
    {
        if (partition_iter->elem_offset > static_cast<uint64_t>(mesh_offset))
        {
           break;
        } else
        {
            start_partition_iter = partition_iter;
        }
    }

    /* Set the level view accordingly to the mesh offset and the previous partition */
    const uint64_t num_vals_to_skip = static_cast<uint64_t>(mesh_offset) - start_partition_iter->elem_offset;
    lvl_data_start_view.MoveToOffsetBitInStream(start_partition_iter->coding_byte_offset * cmc::bits::kCharBit
                                                + num_vals_to_skip * sizeof(T) * cmc::bits::kCharBit);

    std::vector<T> data;
    data.reserve(num_local_elems);

    int num_reamining_elements{num_local_elems};

    uint64_t last_element_offset = static_cast<uint64_t>(mesh_offset);

    for (auto partition_iter = std::next(start_partition_iter); partition_iter != level_partition.end(); ++partition_iter)
    {
        /* Compute the next contiguous value sequence and extract it */
        const int max_elems_to_extract = std::min<int>(static_cast<int>(partition_iter->elem_offset - last_element_offset), num_reamining_elements);

        for (int elem_idx{0}; elem_idx < max_elems_to_extract; ++elem_idx)
        {
            const FourByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<FourByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
            data.push_back(std::bit_cast<T>(uvalue));
        }

        last_element_offset = partition_iter->elem_offset;
        num_reamining_elements -= max_elems_to_extract;

        if (num_reamining_elements <= 0) {break;}

        /* Move to the next value sequence start */
        lvl_data_start_view.MoveToNextVectorValueStart();
    }

    /* If there are still elements missing, they lay contiguoulsy in memory at that point and can be extarcted */
    for (int elem_idx{0}; elem_idx < num_reamining_elements; ++elem_idx)
    {
        const FourByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<FourByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
        data.push_back(std::bit_cast<T>(uvalue));
    }

    return data;
}

template<EightByteArithmeticType T>
inline std::vector<T>
GetRootLevelValuesFromView(cmc::bits::vector_view lvl_data_start_view, const t8_gloidx_t mesh_offset, const t8_locidx_t num_local_elems, const std::vector<LevelPartition>& level_partition)
{
    cmc_assert(level_partition.size() >= 1);

    /* Find the first relevant parition that is smaller than the mesh offset */
    auto start_partition_iter = level_partition.begin();
    for (auto partition_iter = level_partition.begin(); partition_iter != level_partition.end(); ++partition_iter)
    {
        if (partition_iter->elem_offset > static_cast<uint64_t>(mesh_offset))
        {
           break;
        } else
        {
            start_partition_iter = partition_iter;
        }
    }

    /* Set the level view accordingly to the mesh offset and the previous partition */
    const uint64_t num_vals_to_skip = static_cast<uint64_t>(mesh_offset) - start_partition_iter->elem_offset;
    lvl_data_start_view.MoveToOffsetBitInStream(start_partition_iter->coding_byte_offset * cmc::bits::kCharBit
                                                + num_vals_to_skip * sizeof(T) * cmc::bits::kCharBit);

    std::vector<T> data;
    data.reserve(num_local_elems);

    int num_reamining_elements{num_local_elems};

    uint64_t last_element_offset = static_cast<uint64_t>(mesh_offset);

    for (auto partition_iter = std::next(start_partition_iter); partition_iter != level_partition.end(); ++partition_iter)
    {
        /* Compute the next contigupus value sequence and extract it */
        const int max_elems_to_extract = std::min<int>(static_cast<int>(partition_iter->elem_offset - last_element_offset), num_reamining_elements);

        for (int elem_idx{0}; elem_idx < max_elems_to_extract; ++elem_idx)
        {
            const EightByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<EightByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
            data.push_back(std::bit_cast<T>(uvalue));
        }

        last_element_offset = partition_iter->elem_offset;
        num_reamining_elements -= max_elems_to_extract;

        if (num_reamining_elements <= 0) {break;}

        /* Move to the next value sequence start */
        lvl_data_start_view.MoveToNextVectorValueStart();
    }

    /* If there are still elements missing, they lay contiguoulsy in memory at that point and can be extracted */
    for (int elem_idx{0}; elem_idx < num_reamining_elements; ++elem_idx)
    {
        const EightByteResidualType uvalue = lvl_data_start_view.GetNextBitSequence<EightByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
        data.push_back(std::bit_cast<T>(uvalue));
    }

    return data;
}

/* Determine the process-local decoding offset and the number of entropy codes we need to skip
 * before the actual data for this process-local partition can be decoded */
inline std::pair<cmc::bits::vector_view, uint64_t>
DetermineEntropyCodesToSkip(const cmc::bits::vector_view level_encoding,
                            const cmc::bits::vector_view lvl_mesh_encoding, 
                            const std::vector<LevelPartition>& level_partition_info,
                            t8_forest_t mesh,
                            const uint64_t mesh_offset,
                            const uint64_t num_local_elems,
                            MPI_Comm comm,
                            int comm_rank,
                            int comm_size)
{
    /* We need to determine an coding offset for each process in the decompression communicator.
     * We know, the current (equal) partitioning of elements and the partitionining (elements, coding offset) from the compression communicator.
     * Additionally, we know which elements will be refined wihtin this compression step.
    */
    const uint64_t next_rank_starting_pos = mesh_offset + num_local_elems;

    /* Iterate until we find the largest partition bound before the partiton start of the next rank */
    int part_idx{0};
    for (size_t idx{0}; idx < level_partition_info.size(); ++idx)
    {
        if (level_partition_info[idx].elem_offset < next_rank_starting_pos)
        {
            part_idx = idx;
        } else
        {
            break;
        }
    }

    /* Copy the view to determine the correct parallel offsets */
    cmc::bits::vector_view lvl_mesh = lvl_mesh_encoding;

    /* Set the mesh encoding correctly to the start of the offset */
    const uint64_t mesh_start_offset = (level_partition_info[part_idx].elem_offset <= mesh_offset ? mesh_offset : level_partition_info[part_idx].elem_offset);
    lvl_mesh.MoveToOffsetBitInStream(mesh_start_offset);

    uint64_t num_entropy_codes_correction{0};
    bool once_potential_incomplete_tree{true};

    /* The last rank does not need a correction */
    if (comm_rank < comm_size - 1)
    {
        /* Get the offset from the Partition Info */
        const uint64_t partition_bound = level_partition_info[part_idx].elem_offset;

        /** Iterate the local elements until we arrive at the elem_offset and count from thereon the number of entropy codes up to the process end **/
        /* Get the number of local trees */
        const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(mesh);
        
        /* Iterate over the local trees */
        int num_elems_skipped{0};
        for (t8_locidx_t tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
        {
            /* Get the local number of elements in the tree */
            const t8_locidx_t num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (mesh, tree_idx);

            /* Check if we need to iterate through this tree or whether we can skip it completely */
            if (mesh_offset + num_elems_skipped + num_elements_in_tree <= partition_bound)
            {
                /* Skip the whole tree */
                num_elems_skipped += num_elements_in_tree;
                continue;
            }

            /* Get the corresponding tree class */
            const t8_eclass_t tree_class = t8_forest_get_tree_class (mesh, tree_idx);
            
            /* Get the scheme from the mesh */
            const t8_scheme_c* scheme = t8_forest_get_scheme (mesh);

            t8_locidx_t tree_local_start_idx{0};
            if (once_potential_incomplete_tree && mesh_offset <= partition_bound)
            {
                /* Compute the tree_local start idx for the potential for an potential incomplete tree offset */
                tree_local_start_idx = partition_bound - mesh_offset - num_elems_skipped;
                once_potential_incomplete_tree = false;
            }

            /* Check whether the tree refines regularly */
            const bool refines_regular = not scheme->refines_irregular(tree_class);

            if (refines_regular)
            {
                if (num_elements_in_tree < 1) {continue;}

                /* Get the first element in the tree */
                const t8_element_t *element = t8_forest_get_leaf_element_in_tree (mesh, tree_idx, 0);
                /* Get the number of children elements an element refines to */
                const int num_children = scheme->element_get_num_children(tree_class, element);

                for (t8_locidx_t elem_idx{tree_local_start_idx}; elem_idx < num_elements_in_tree; ++elem_idx)
                {
                    /* Check whether this element will be refined during this iteration */
                    if (lvl_mesh.GetNextBit())
                    {
                        /* Add this amount of entropy codes to the counter */
                        num_entropy_codes_correction += num_children;
                    }
                }
            } else
            {
                /* If the tree refines irregular, we need to check the number of children elements for each element */
                /* We iterate through all elements and count the number of entropy codes that are stored */
                for (t8_locidx_t elem_idx{tree_local_start_idx}; elem_idx < num_elements_in_tree; ++elem_idx)
                {
                    /* Check whether this element will be refined during this iteration */
                    if (lvl_mesh.GetNextBit())
                    {
                        /* Get the element in the tree */
                        const t8_element_t *element = t8_forest_get_leaf_element_in_tree (mesh, tree_idx, elem_idx);

                        /* Get the number of elements this element refines to */
                        const int elem_num_children = scheme->element_get_num_children(tree_class, element);

                        /* Add this amount of entropy codes to the counter */
                        num_entropy_codes_correction += elem_num_children;
                    }
                }
            }

            /* Update the processed elements */
            num_elems_skipped += num_elements_in_tree;
        }
    }

    /* Now, we need to exchange the corrections */
    std::array<uint64_t, 2> exchange_data{mesh_offset, num_entropy_codes_correction};

    /* Allocate an ouput vector locally */
    std::vector<uint64_t> offset_array(2 * (comm_size));

    /* Exchange the data */
    const int rv_all_gather_offset = MPI_Allgather(exchange_data.data(), 2, MPI_UINT64_T, offset_array.data(), 2, MPI_UINT64_T, comm);
    MPICheckError(rv_all_gather_offset);

    /* Find first (non-local) partition bound */
    int first_part_idx{0};
    for (size_t idx{0}; idx < level_partition_info.size(); ++idx)
    {
        if (level_partition_info[idx].elem_offset > mesh_offset)
        {
           break;
        } else
        {
            first_part_idx = idx;
        }
    }
    
    /* Get the relevant partition bound offset */
    const uint64_t first_partition_bound_offset = level_partition_info[first_part_idx].elem_offset;

    int rank_offset{0};
    /* Now, we need to find the first relevant rank for the entropy count correction */
    for (int rank_idx{0}; rank_idx <= comm_rank; ++rank_idx)
    {
        if (offset_array[2 * rank_idx] > first_partition_bound_offset)
        {
            break;
        } else
        {
            rank_offset = rank_idx;
        }
    }

    /* Count the number of entropy codes we need to correct the compression partition bound */
    int num_entropy_codes_to_correct{0};
    for (int rank_idx{rank_offset}; rank_idx < comm_rank; ++rank_idx)
    {
        num_entropy_codes_to_correct += offset_array[2 * rank_idx + 1];
    }

    /* Set the start to the first relevant partition bound */
    const uint64_t level_entropy_offset = level_partition_info[first_part_idx].coding_byte_offset;

    /* Set the level stream decoder correctly */
    cmc::bits::vector_view adjusted_level_data = level_encoding;

    adjusted_level_data.MoveToOffsetBitInStream(level_entropy_offset * cmc::bits::kCharBit);

    return std::make_pair(adjusted_level_data, num_entropy_codes_to_correct);
}

inline std::vector<PartitionInfo>
GatherPartitionInfo(const std::vector<PartitionInfo>& level_partitioning_info,
                    MPI_Comm comm,
                    const int comm_size)
{
    const int num_partition_infos = level_partitioning_info.size();

    /*** Collect the partition table on the root rank ***/
    MPI_Datatype PartitionInfoMPIType;
    CreatePartitionInfoMPIType(&PartitionInfoMPIType);

    /* Allocate memory for the offsets and the encoding lengths */
    std::vector<PartitionInfo> global_partition_info(comm_size * num_partition_infos);

    /* Allgather the local offsets and encoding lengths */
    const int rv_allgather = MPI_Allgather(level_partitioning_info.data(), num_partition_infos, PartitionInfoMPIType,
                                           global_partition_info.data(), num_partition_infos, PartitionInfoMPIType, comm);
    MPICheckError(rv_allgather);

    /* Free the constructed MPI data type */
    const int rv_type_free = MPI_Type_free(&PartitionInfoMPIType);
    MPICheckError(rv_type_free);

    return global_partition_info;
}

inline std::vector<uint64_t>
GetGlobalNumberOfElemsPerLevel(const std::vector<PartitionInfo>& global_partition_info,
                               const int num_global_encoding_steps,
                               const size_t num_levels,
                               const int mpi_comm_size)
{
    /* Allocate an output vector */
    std::vector<uint64_t> elems_per_level;
    elems_per_level.reserve(num_levels);

    for (size_t lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
    {
        uint64_t global_elems_level{0};
        /* Count this levels offset */
        for (int rank_idx{0}; rank_idx < mpi_comm_size; ++rank_idx)
        {
            const int access_idx = rank_idx * num_global_encoding_steps + lvl_idx + 1;
            global_elems_level += global_partition_info[access_idx].num_elems;
        }

        elems_per_level.push_back(global_elems_level);
    }

    return elems_per_level;
}

inline std::vector<std::vector<uint64_t>>
AdjustEncodedMeshLevelEncodings(const std::vector<PartitionInfo>& partition_info,
                                const std::vector<cmc::bits::vector>& coarsening_indications,
                                const int num_global_mesh_encoding_steps,
                                const int num_global_encoding_steps,
                                const int mpi_comm_rank)
{
    const int num_coarsening_encodings = static_cast<int>(coarsening_indications.size());
    cmc_assert(num_coarsening_encodings == num_global_mesh_encoding_steps - 1);

    std::vector<std::vector<uint64_t>> offseted_level_mesh_encodings;
    offseted_level_mesh_encodings.reserve(num_coarsening_encodings);

    for (int lvl_idx{0}; lvl_idx < num_coarsening_encodings; ++lvl_idx)
    {
        uint64_t lvl_elem_offset{0};

        /* Count this levels offset */
        for (int rank_idx{0}; rank_idx < mpi_comm_rank; ++rank_idx)
        {
            const int access_idx = rank_idx * num_global_encoding_steps + lvl_idx + 1;
            lvl_elem_offset += partition_info[access_idx].num_elems;
        }

        /* We only store the mesh level encoding if there are actual signficant bits, otherwise we store an empty vector */
        if (coarsening_indications[num_coarsening_encodings - 1 - lvl_idx].size() == 0) [[unlikely]]
        {
           offseted_level_mesh_encodings.emplace_back(std::vector<uint64_t>());
           continue;
        }

        /* Compute the local offset */
        const int shift = lvl_elem_offset % (sizeof(uint64_t) * cmc::bits::kCharBit);

        /* Get the offseted byte stream */
        offseted_level_mesh_encodings.emplace_back(coarsening_indications[num_coarsening_encodings - 1 - lvl_idx].GetSerializedOffsetByteStreamBE(shift));
    }

    return offseted_level_mesh_encodings;
}

inline
void
ProcessReceivingMeshMessage(std::vector<uint64_t>& global_mesh_encoding, const std::vector<uint64_t>& recv_msg,
                            const int source_rank,
                            const std::vector<PartitionInfo>& global_partition_info,
                            const std::vector<uint64_t>& num_elements_per_level,
                            const int num_levels, 
                            const int num_global_encoding_steps)
{
    uint64_t global_start_offset{0};
    uint64_t intra_msg_offset{0};

    /* Processs the message */
    for (int lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
    {
        uint64_t current_elem_offset{0};
        /* Iterate over the level from all other ranks and append their encodings */
        for (int rank_idx{0}; rank_idx < source_rank; ++rank_idx)
        {
            /* Compute the access index for this level on this rank */
            const int access_idx = rank_idx * num_global_encoding_steps + lvl_idx + 1;
            /* Get the number of bits/elements on this level for this rank */
            const uint64_t lvl_other_rank_num_elems = global_partition_info[access_idx].num_elems;

            /* Update the element offset */
            current_elem_offset += lvl_other_rank_num_elems;
        }

        /* Now, we have reached the correct offset for this rank's message on this level */
        const int rank_access_idx = source_rank * num_global_encoding_steps + lvl_idx + 1;
        const uint64_t lvl_rank_num_elems = global_partition_info[rank_access_idx].num_elems;

        if (lvl_rank_num_elems > 0) [[likely]]
        {
            const uint64_t lvl_rank_bits = lvl_rank_num_elems + (current_elem_offset % (sizeof(uint64_t) * cmc::bits::kCharBit));
            const uint64_t num_vals_to_copy = lvl_rank_bits / (sizeof(uint64_t) * cmc::bits::kCharBit) + (lvl_rank_bits % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);

            const uint64_t global_encoding_start_offset = global_start_offset + current_elem_offset / (sizeof(uint64_t) * cmc::bits::kCharBit);

            /** To ensure correctness, we always need to interleave the first and the last value in order to not overwrite the contents from the other ranks **/
            /* Interleave the first value */
            global_mesh_encoding[global_encoding_start_offset] |= recv_msg[intra_msg_offset];

            /* Copy the intermediate values between start and end */
            if (num_vals_to_copy >= 3)
            {
                std::copy_n(&(recv_msg[intra_msg_offset + 1]), num_vals_to_copy - 2, std::next(global_mesh_encoding.begin(), global_encoding_start_offset + 1));
            }

            /* Interleave the last value */
            if (num_vals_to_copy >= 2)
            {
                global_mesh_encoding[global_encoding_start_offset + num_vals_to_copy - 1] |= recv_msg[intra_msg_offset + num_vals_to_copy - 1];
            }

            /* Update the element offset */
            current_elem_offset += lvl_rank_num_elems;

            /* Update the intra msg offset for the next level */
            intra_msg_offset += (lvl_rank_bits / (sizeof(uint64_t) * cmc::bits::kCharBit) + (lvl_rank_bits % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0));
        }

        /* Update the offset to the start of the next level */
        global_start_offset += num_elements_per_level[lvl_idx] / (sizeof(uint64_t) * cmc::bits::kCharBit) + (num_elements_per_level[lvl_idx] % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);
    }
}

inline void
ProcessRankLocalMeshEncoding(std::vector<uint64_t>& global_mesh_encoding,
                             const std::vector<std::vector<uint64_t>>& offseted_mesh_encodings,
                             const int source_rank,
                             const std::vector<PartitionInfo>& global_partition_info,
                             const std::vector<uint64_t>& num_elements_per_level,
                             const int num_levels, 
                             const int num_global_encoding_steps)
{
    uint64_t global_start_offset{0};

    /* Processs the message */
    for (int lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
    {
        uint64_t current_elem_offset{0};
        /* Iterate over the level from all other ranks and append their encodings */
        for (int rank_idx{0}; rank_idx < source_rank; ++rank_idx)
        {
            /* Compute the access index for this level on this rank */
            const int access_idx = rank_idx * num_global_encoding_steps + lvl_idx + 1;
            /* Get the number of bits/elements on this level for this rank */
            const uint64_t lvl_other_rank_num_elems = global_partition_info[access_idx].num_elems;

            /* Update the element offset */
            current_elem_offset += lvl_other_rank_num_elems;
        }

        /* Now, we have reached the correct offset for this rank's message on this level */
        const int rank_access_idx = source_rank * num_global_encoding_steps + lvl_idx + 1;
        const uint64_t lvl_rank_num_elems = global_partition_info[rank_access_idx].num_elems;

        if (lvl_rank_num_elems > 0) [[likely]]
        {
            const uint64_t lvl_rank_bits = lvl_rank_num_elems + (current_elem_offset % (sizeof(uint64_t) * cmc::bits::kCharBit));
            const uint64_t num_vals_to_copy = lvl_rank_bits / (sizeof(uint64_t) * cmc::bits::kCharBit) + (lvl_rank_bits % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);
            cmc_assert(offseted_mesh_encodings[lvl_idx].size() == num_vals_to_copy);

            const uint64_t global_encoding_start_offset = global_start_offset + current_elem_offset / (sizeof(uint64_t) * cmc::bits::kCharBit);

            /** To ensure correctness, we always need to interleave the first and the last value in order to not overwrite the contents from the other ranks **/
            /* Interleave the first value */
            global_mesh_encoding[global_encoding_start_offset] |= offseted_mesh_encodings[lvl_idx].front();

            /* Copy the intermediate values between start and end */
            if (num_vals_to_copy >= 3)
            {
                std::copy_n(std::next(offseted_mesh_encodings[lvl_idx].begin()), num_vals_to_copy - 2, std::next(global_mesh_encoding.begin(), global_encoding_start_offset + 1));
            }

            /* Interleave the last value */
            if (num_vals_to_copy >= 2)
            {
                global_mesh_encoding[global_encoding_start_offset + num_vals_to_copy - 1] |= offseted_mesh_encodings[lvl_idx].back();
            }

            /* Update the element offset */
            current_elem_offset += lvl_rank_num_elems;
        }

        /* Update the offset to the start of the next level */
        global_start_offset += num_elements_per_level[lvl_idx] / (sizeof(uint64_t) * cmc::bits::kCharBit) + (num_elements_per_level[lvl_idx] % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);
    }
}

/* The receiving rank returns the whole global mesh encoding of all levels.
 * The remaining ranks return an empty vector, since they passed their local encoding to
 * the receiving rank. */
inline std::vector<uint64_t>
CollectMeshEncodingOnRank(const int recv_rank, const MPI_Comm comm,
                          const std::vector<std::vector<uint64_t>>& offseted_level_mesh_encodings,
                          const std::vector<PartitionInfo>& global_partition_info,
                          const std::vector<uint64_t>& global_num_elems_per_level,
                          const uint64_t num_global_encoding_steps)
{
    cmc_assert(recv_rank >= 0);

    /* Get this rank */
    int rank{0};
    const int rv_comm_rank = MPI_Comm_rank(comm, &rank);
    MPICheckError(rv_comm_rank);
    int comm_size{1};
    const int rv_comm_size = MPI_Comm_size(comm, &comm_size);
    MPICheckError(rv_comm_size);

    const int num_levels = offseted_level_mesh_encodings.size();

    /* Decalre the output vector.
     * On the receiving rank the whole global mesh encoding will be collected */
    std::vector<uint64_t> global_mesh_encoding;

    if (rank != recv_rank)
    {
        /* Count overall length of accumulated message */
        uint64_t num_values_msg{0};
        for (const auto& lvl_mesh_encoding : offseted_level_mesh_encodings)
        {
            num_values_msg += lvl_mesh_encoding.size();
        }

        std::vector<uint64_t> message;
        message.reserve(num_values_msg);

        /* Setup the message accordingly */
        for (const auto& lvl_mesh_encoding : offseted_level_mesh_encodings)
        {
            std::copy_n(lvl_mesh_encoding.begin(), lvl_mesh_encoding.size(), std::back_inserter(message));
        }

        /* Send the message to the receiving rank */
        const int rv_send = MPI_Send(message.data(), message.size(), MPI_UINT64_T, recv_rank, kTagFullLevelWiseMeshEncoding, comm);
        MPICheckError(rv_send);
    } else
    {
        /* Compute the number of bytes for the global level-wise mesh encoding */
        uint64_t mesh_encoding_vals{0};
        for (int lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
        {
            mesh_encoding_vals += (global_num_elems_per_level[lvl_idx] / (sizeof(uint64_t) * cmc::bits::kCharBit) + (global_num_elems_per_level[lvl_idx] % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0));
        }

        /* Allocate the encoded output stream on the receiving rank */
        global_mesh_encoding.resize(mesh_encoding_vals, uint64_t{0});

        /* Write the receiving rank's own local encodings */
        ProcessRankLocalMeshEncoding(global_mesh_encoding, offseted_level_mesh_encodings,
                                     rank, global_partition_info,
                                     global_num_elems_per_level,
                                     num_levels, num_global_encoding_steps);

        /* Compute the number of expected messages */
        const int num_expected_msgs = comm_size - 1;

        /* Declare a vector to receive the messages */
        std::vector<uint64_t> recv_msg;

        /* Receive all messages from the other ranks collecting their process-local mesh encoding for all levels */
        for (int msg_idx{0}; msg_idx < num_expected_msgs; ++msg_idx)
        {
            /* Wait for a message to be received  */
            MPI_Status probe_status;
            const int rv_probe = MPI_Probe(MPI_ANY_SOURCE, kTagFullLevelWiseMeshEncoding, comm, &probe_status);
            MPICheckError(rv_probe);

            /* Get the sending rank */
            const int source_rank = probe_status.MPI_SOURCE;

            /* Get the count */
            int num_elements{0};
            const int rv_count = MPI_Get_count(&probe_status, MPI_UINT64_T, &num_elements);
            MPICheckError(rv_count);

            /* Allocate the vector */
            recv_msg = std::vector<uint64_t>(num_elements);

            /* Receive the message */
            const int rv_recv = MPI_Recv(recv_msg.data(), num_elements, MPI_UINT64_T, source_rank, kTagFullLevelWiseMeshEncoding, comm, MPI_STATUS_IGNORE);
            MPICheckError(rv_recv);

            /* Decode and insert the message in the global emsh encoding */
            ProcessReceivingMeshMessage(global_mesh_encoding, recv_msg,
                                        source_rank, global_partition_info,
                                        global_num_elems_per_level, num_levels, 
                                        num_global_encoding_steps);
        }
    }

    return global_mesh_encoding;
}

inline void
AppendPartitionTableToStream(std::vector<uint64_t>& root_rank_start_stream_no_frac, const std::vector<PartitionInfo>& global_partition_info, const int num_global_encoding_steps, const int comm_size)
{
    cmc_assert(num_global_encoding_steps * comm_size == static_cast<int>(global_partition_info.size()));

    /* We iterate over all levels and store the computed offset originating from the partitioning */
    for (int lvl_idx{0}; lvl_idx < num_global_encoding_steps; ++lvl_idx)
    {
        uint64_t intra_level_elem_count_offset{0};
        uint64_t intra_level_coding_byte_offset{0};

        /* We iterate through all ranks */
        for (int rank_id{0}; rank_id < comm_size; ++rank_id)
        {
            /* We store the current offset for this rank */
            root_rank_start_stream_no_frac.push_back(cmc::bits::ConvertToBigEndian<uint64_t>(intra_level_elem_count_offset));
            root_rank_start_stream_no_frac.push_back(cmc::bits::ConvertToBigEndian<uint64_t>(intra_level_coding_byte_offset));

            /* Compute the access index */
            const int access_idx = rank_id * num_global_encoding_steps + lvl_idx;

            /* And add the lengths from this rank to the offsets */
            intra_level_elem_count_offset += global_partition_info[access_idx].num_elems;
            intra_level_coding_byte_offset += global_partition_info[access_idx].num_bytes_encoding;
        }
    }
}

inline std::vector<uint64_t>
ComputeGlobalBytesPerLevel(const std::vector<PartitionInfo>& global_partition_info, const int num_global_encoding_steps, const int comm_size)
{
    std::vector<uint64_t> bytes_per_lvl;
    bytes_per_lvl.reserve(global_partition_info.size());

    for (int lvl_idx{0}; lvl_idx < num_global_encoding_steps; ++lvl_idx)
    {
        uint64_t num_bytes{0};
        for (int rank_id{0}; rank_id < comm_size; ++rank_id)
        {
            const int access_idx = rank_id * num_global_encoding_steps + lvl_idx;
            num_bytes += global_partition_info[access_idx].num_bytes_encoding;
        }

        bytes_per_lvl.push_back(num_bytes);
    }

    return bytes_per_lvl;
}

inline void 
CheckMPIWriteCorrectness(const MPI_Status* status, const MPI_Datatype datatype, const int expected_num_elems)
{
    int elem_count_{0};
    const int rv_check_write = MPI_Get_count(status, datatype, &elem_count_);
    MPICheckError(rv_check_write);
    if (elem_count_ != expected_num_elems)
    {
        cmc_debug_msg("The expeceted number of bytes could not be written to the file.");
        MPICheckError(MPI_ERR_COUNT);
    }
}

inline void 
CheckMPIReadCorrectness(const MPI_Status* status, const MPI_Datatype datatype, const int expected_num_elems)
{
    int elem_count_{0};
    const int rv_check_read = MPI_Get_count(status, datatype, &elem_count_);
    MPICheckError(rv_check_read);
    if (elem_count_ != expected_num_elems)
    {
        cmc_global_msg("The expeceted number of bytes could not be read from the file.");
        MPICheckError(MPI_ERR_COUNT);
    }
}

inline uint64_t
ComputeGlobalMeshEncodingLength(const std::vector<uint64_t> global_elems_per_level)
{
    uint64_t num_bytes{0};
    for (auto lvl_iter = global_elems_per_level.begin(); lvl_iter != global_elems_per_level.end(); ++lvl_iter)
    {
        num_bytes += (*lvl_iter) / (sizeof(uint64_t) * cmc::bits::kCharBit) + ((*lvl_iter) % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);
    }

    cmc::cmc_debug_msg("Number of bytes for global mesh encoding: ", num_bytes);
    
    return num_bytes;
}


}

#endif /* !CMC_AMR_COMPRESSION_UTILS_HXX */
