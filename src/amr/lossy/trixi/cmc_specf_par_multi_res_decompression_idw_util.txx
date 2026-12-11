namespace cmc::par::lossy::multi_res::idw::trixi
{

/* Forward declaration of the general compression variable */
template<ArithmeticType T, int32_t DIM, int32_t N>
class DecompressionVariableMultiData;

/* Forward declaration of the intra element compression struct */
template<ArithmeticType T, int32_t DIM, int32_t N>
struct RefinementIntraElementData;

inline int
integral_pow(const int base, const int exponent)
{
    cmc_assert(exponent >= 0);

    if (exponent == 0)
    {
        return 1;
    }
    if (exponent == 1)
    {
        return base;
    }

    const int temp = integral_pow(base, exponent / 2);

    if (exponent % 2 == 0)
    {
        return temp * temp;
    } else
    {
        return base * temp * temp;
    }
}

inline int
GetNumPointsPerElem(const int num_data_per_dim, const int dim)
{
    return integral_pow(num_data_per_dim, dim);
}

struct CompressionInfoStruct
{
    cmc::bits::vector_view
    GetGlobalElementIndicationsStep(const int step)
    {
        cmc_assert(step >= 0 && step < static_cast<int>(this->mesh_compression_levels) - 1);
        cmc_assert((this->GetOffsetPartitionTable() + this->partition_table_size + this->mesh_compression_huffman_codes + this->intra_elem_compression_huffman_codes) % sizeof(uint64_t) == 0);

        int offset = (this->GetOffsetPartitionTable() + this->partition_table_size + this->mesh_compression_huffman_codes + this->intra_elem_compression_huffman_codes) / sizeof(uint64_t);
        for (int step_idx{0}; step_idx < step; ++step_idx)
        {
            offset += global_num_elem_indications_step[step_idx] / (sizeof(uint64_t) * cmc::bits::kCharBit) + (global_num_elem_indications_step[step_idx] % (sizeof(uint64_t) * cmc::bits::kCharBit) != 0 ? 1 : 0);
        }

        return cmc::bits::vector_view(shared_data_init_ptr + offset);
    }

    std::vector<LevelPartition>
    GetLevelPartition(const int level) const
    {
        cmc_assert(level >= 0);
        std::vector<LevelPartition> level_partition;
        level_partition.reserve(this->compression_comm_size);
        cmc_assert((this->GetOffsetPartitionTable() + level * this->compression_comm_size * 2 * sizeof(SizeType)) % sizeof(uint64_t) == 0);

        const int offset = (this->GetOffsetPartitionTable() + level * this->compression_comm_size * 2 * sizeof(SizeType)) / sizeof(uint64_t);

        for(int rank_idx{0}; rank_idx < static_cast<int>(this->compression_comm_size); ++rank_idx)
        {
            level_partition.emplace_back(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(this->shared_data_init_ptr + offset + 2 * rank_idx)),
                                         cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(this->shared_data_init_ptr + offset + 2 * rank_idx + 1)));
        }
        return level_partition;
    }

    const uint64_t*
    GetMeshCompressionHuffmanCodes() const
    {
        cmc_assert((this->GetOffsetPartitionTable() + this->partition_table_size) % sizeof(uint64_t) == 0);
        const int offset = (this->GetOffsetPartitionTable() + this->partition_table_size) / sizeof(uint64_t);
        return shared_data_init_ptr + offset;
    }

    const uint64_t*
    GetIntraElementCompressionHuffmanCodes() const
    {
        cmc_assert((this->GetOffsetPartitionTable() + this->partition_table_size + this->mesh_compression_huffman_codes) % sizeof(uint64_t) == 0);
        const int offset = (this->GetOffsetPartitionTable() + this->partition_table_size + this->mesh_compression_huffman_codes) / sizeof(uint64_t);
        return shared_data_init_ptr + offset;
    }

    SizeType GetOffsetPartitionTable() const {return sizeof(SizeType) * (16 + global_level_bytes.size() + global_num_elem_indications_step.size())
                                                     + kNumCharsVariableName * sizeof(char)
                                                     + (this->data_per_dim > 1 ? sizeof(SizeType) * (((dimensionality * GetNumPointsPerElem(data_per_dim, dimensionality)) / 2) + ((dimensionality * GetNumPointsPerElem(data_per_dim, dimensionality)) % 2 != 0 ? 1 : 0)) : 0);}

    const char* GetName() const {return name.data();}             

    SizeType global_byte_count{0};
    SizeType offset_start_encoding{0};
    std::array<char, kNumCharsVariableName> name;
    SizeType data_type{0};
    SizeType dimensionality{0};
    SizeType data_per_dim{0};
    SizeType compression_comm_size{0};
    SizeType compression_scheme{0};
    SizeType mesh_compression_levels{0};
    SizeType intra_elem_compression_levels{0};
    SizeType pack_size{0};
    std::vector<SizeType> global_level_bytes;
    std::vector<SizeType> global_num_elem_indications_step; 
    SizeType global_num_initial_elements{0};
    SizeType partition_table_size{0};
    SizeType mesh_compression_huffman_codes{0};
    SizeType intra_elem_compression_huffman_codes{0};
    SizeType num_bytes_global_mesh_encoding{0};
    SizeType num_bytes_global_error_mesh_encoding{0};
    std::vector<float> reference_coordinates;
    uint64_t* shared_data_init_ptr{nullptr};
    MPI_Win shared_data;
};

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

inline CompressionInfoStruct
ConstructCompressionInfoStruct(const std::vector<uint64_t>& encoded_preamble)
{
    static_assert(sizeof(char) == sizeof(uint8_t));

    /* Define a start pointer to the data */
    const uint64_t* start_ptr = encoded_preamble.data();
    size_t offset{0};

    CompressionInfoStruct info;

    info.global_byte_count = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.offset_start_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    std::copy_n(reinterpret_cast<const char*>(start_ptr + offset), kNumCharsVariableName, info.name.data());
    offset += 32;

    info.data_type = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.dimensionality = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.data_per_dim = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.compression_comm_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.compression_scheme = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.mesh_compression_levels = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.intra_elem_compression_levels = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.pack_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    const int num_levels = info.mesh_compression_levels + (info.intra_elem_compression_levels > 0 ? 1 : 0);
    info.global_level_bytes.reserve(num_levels);
    for (int lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
    {
        info.global_level_bytes.push_back(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset)));
        ++offset;
    }

    info.global_num_elem_indications_step.reserve(info.mesh_compression_levels - 1);
    for (int lvl_idx{0}; lvl_idx < static_cast<int>(info.mesh_compression_levels) - 1; ++lvl_idx)
    {
        info.global_num_elem_indications_step.push_back(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset)));
        ++offset;
    }

    info.global_num_initial_elements = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.partition_table_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.mesh_compression_huffman_codes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.intra_elem_compression_huffman_codes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.num_bytes_global_mesh_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    info.num_bytes_global_error_mesh_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset));
    ++offset;

    /* Decode the reference coordinates */
    if (info.data_per_dim > 1)
    {
        const int num_coords_per_elem = info.dimensionality * GetNumPointsPerElem(static_cast<int>(info.data_per_dim), static_cast<int>(info.dimensionality));

        static_assert(sizeof(uint32_t) == sizeof(float));
        std::vector<float> extracted_coords;
        extracted_coords.reserve(num_coords_per_elem);

        int front_back_indicator{0};
        int access_idx{0};
        uint64_t current_encoding_val{0};

        /* Extract all coordinates from all points per element */
        for (int idx{0}; idx < num_coords_per_elem; ++idx)
        {
            if (front_back_indicator % 2 == 0)
            {
                current_encoding_val = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(start_ptr + offset + access_idx));
                const uint32_t ucoord = static_cast<uint32_t>(current_encoding_val >> 32);
                extracted_coords.push_back(std::bit_cast<float>(ucoord));
            } else
            {
                const uint32_t ucoord = static_cast<uint32_t>(uint64_t{0x00000000FFFFFFFFULL} & current_encoding_val);
                extracted_coords.push_back(std::bit_cast<float>(ucoord));
                ++access_idx;
            }
            ++front_back_indicator;
        }

        info.reference_coordinates = std::move(extracted_coords);
    }
    return info;
}

inline void
DecodeCompressionInfoStruct(CompressionInfoStruct& encoded_info)
{
    static_assert(sizeof(char) == sizeof(uint8_t));

    size_t offset{0};

    encoded_info.global_byte_count = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.offset_start_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    static_assert(32 * sizeof(SizeType) == kNumCharsVariableName);
    for (int idx{0}; idx < 32; ++idx)
    {
        const auto serialized_val = cmc::bits::SerializeValueBE<SizeType>(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset + idx)));
        std::copy_n(reinterpret_cast<const char*>(serialized_val.data()), sizeof(SizeType), encoded_info.name.data() + idx * sizeof(SizeType));
    }
    offset += 32;

    encoded_info.data_type = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.dimensionality = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.data_per_dim = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.compression_comm_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.compression_scheme = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.mesh_compression_levels = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.intra_elem_compression_levels = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.pack_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    const int num_levels = encoded_info.mesh_compression_levels + (encoded_info.intra_elem_compression_levels > 0 ? 1 : 0);
    encoded_info.global_level_bytes.reserve(num_levels);
    for (int lvl_idx{0}; lvl_idx < num_levels; ++lvl_idx)
    {
        encoded_info.global_level_bytes.push_back(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset)));
        ++offset;
    }

    encoded_info.global_num_elem_indications_step.reserve(encoded_info.mesh_compression_levels - 1);
    for (int lvl_idx{0}; lvl_idx < static_cast<int>(encoded_info.mesh_compression_levels) - 1; ++lvl_idx)
    {
        encoded_info.global_num_elem_indications_step.push_back(cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset)));
        ++offset;
    }

    encoded_info.global_num_initial_elements = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.partition_table_size = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.mesh_compression_huffman_codes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.intra_elem_compression_huffman_codes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.num_bytes_global_mesh_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    encoded_info.num_bytes_global_error_mesh_encoding = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
    ++offset;

    /* Decode the reference coordinates */
    if (encoded_info.data_per_dim > 1)
    {
        static_assert(sizeof(uint32_t) == sizeof(float));

        const int num_coords_per_elem = encoded_info.dimensionality * GetNumPointsPerElem(static_cast<int>(encoded_info.data_per_dim), static_cast<int>(encoded_info.dimensionality));

        std::vector<float> extracted_coords;
        extracted_coords.reserve(num_coords_per_elem);

        int front_back_indicator{0};
        uint64_t current_encoding_val{0};

        /* Extract all coordinates from all points per element */
        for (int idx{0}; idx < num_coords_per_elem; ++idx)
        {
            if (front_back_indicator % 2 == 0)
            {
                current_encoding_val = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(*(encoded_info.shared_data_init_ptr + offset));
                const uint32_t ucoord = static_cast<uint32_t>(current_encoding_val >> 32);
                extracted_coords.push_back(std::bit_cast<float>(ucoord));
            } else
            {
                const uint32_t ucoord = static_cast<uint32_t>(uint64_t{0x00000000FFFFFFFFULL} & current_encoding_val);
                extracted_coords.push_back(std::bit_cast<float>(ucoord));
                ++offset;
            }
            ++front_back_indicator;
        }

        encoded_info.reference_coordinates = std::move(extracted_coords);
    }
}

inline
void
PrintCompressionInfo(const std::vector<uint64_t>& encoded_preamble, const std::string& file_name)
{
    /* Get the compression info from the encoding */
    const CompressionInfoStruct info = ConstructCompressionInfoStruct(encoded_preamble);

    /* Print the gathered information */
    cmc_global_msg("Compression Information retrieved from: ", file_name);
    cmc_global_msg("\t Overall Byte Count: ", info.global_byte_count, " bytes");
    cmc_global_msg("\t Compression Preamble Byte Count: ", info.offset_start_encoding, " bytes");
    cmc_global_msg("\t Name: ", reinterpret_cast<const char*>(info.name.data()));
    cmc_global_msg("\t DataType: ", info.data_type);
    cmc_global_msg("\t Dimensionality: ", info.dimensionality, "D");
    cmc_global_msg("\t Intra Elem Data Per Dimension: ", info.data_per_dim);
    cmc_global_msg("\t Compression Communicator Size: ", info.compression_comm_size);
    cmc_global_msg("\t Compression Scheme: ", info.compression_scheme);
    cmc_global_msg("\t Mesh Compression LVLs: ", info.mesh_compression_levels);
    cmc_global_msg("\t Intra Elem Compression LVLs: ", info.intra_elem_compression_levels);
    cmc_global_msg("\t Intra Elem Compaction Stencil: ", info.pack_size);

    cmc_global_msg("\t Mesh Compression Level Byte Count:");
    for (SizeType lvl_idx{0}; lvl_idx < info.mesh_compression_levels; ++lvl_idx)
    {
        cmc_global_msg("\t\t Level ", lvl_idx, ": ", info.global_level_bytes[lvl_idx], " bytes");
    }

    if (info.intra_elem_compression_levels > 0)
    {
        cmc_global_msg("\t Intra Elem Compression Byte Counts: ", info.global_level_bytes.back(), " bytes");
    }

    cmc_global_msg("\t Mesh Compression Global Element Count:");
    for (SizeType lvl_idx{0}; lvl_idx < info.mesh_compression_levels - 1; ++lvl_idx)
    {
        cmc_global_msg("\t\t Level ", lvl_idx, ": ", info.global_num_elem_indications_step[lvl_idx], " elements");
    }
    cmc_global_msg("\t\t Level ", info.mesh_compression_levels - 1, ": ", info.global_num_initial_elements, " elements");

    cmc_global_msg("\t Partition Table Byte Count: ", info.partition_table_size, " bytes");

    for (SizeType lvl_idx{0}; lvl_idx < info.mesh_compression_levels + info.intra_elem_compression_levels; ++lvl_idx)
    {
        const int offset = 16 + info.global_level_bytes.size() + info.global_num_elem_indications_step.size()
                          + (kNumCharsVariableName * sizeof(char)) / sizeof(uint64_t)
                          + (info.data_per_dim > 1 ? (((info.dimensionality * GetNumPointsPerElem(info.data_per_dim, info.dimensionality)) / 2) + ((info.dimensionality * GetNumPointsPerElem(info.data_per_dim, info.dimensionality)) % 2 != 0 ? 1 : 0)) : 0)
                          + lvl_idx * info.compression_comm_size * 2;

        for(int rank_idx{0}; rank_idx < static_cast<int>(info.compression_comm_size); ++rank_idx)
        {
            const SizeType elem_offset = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(encoded_preamble[offset + 2 * rank_idx]);
            const SizeType byte_offset = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(encoded_preamble[offset + 2 * rank_idx + 1]);
            cmc_global_msg("\t\t Partition Level: ", lvl_idx, ", Rank: ", rank_idx, ", Elem_Offset: ", elem_offset, ", Coding_Byte_Offset: ", byte_offset);
        }
    }

    cmc_global_msg("\t Serialized Mesh Compression Huffman Codes: ", info.mesh_compression_huffman_codes, " bytes");
    cmc_global_msg("\t Serialized Intra Elem Compression Huffman Codes: ", info.intra_elem_compression_huffman_codes, " bytes");
    cmc_global_msg("\t Serialized Global Mesh Encoding: ", info.num_bytes_global_mesh_encoding, " bytes");
    cmc_global_msg("\t Serialized Global Error-Mesh Encoding: ", info.num_bytes_global_error_mesh_encoding, " bytes");
}

inline
void
ReadCompressionInfo(const std::string& file_name)
{
    MPI_File fhandle;
    /* Open the file for reading */
    const int opening_mode = MPI_MODE_RDONLY;
    const int rv_open = MPI_File_open(MPI_COMM_SELF, file_name.c_str(), opening_mode, MPI_INFO_NULL, &fhandle);
    MPICheckError(rv_open);

    cmc_debug_msg("The file ", file_name, " has been opened.");

    /* Set the native data representation */
    const int rv_file_view = MPI_File_set_view(fhandle, 0, MPI_BYTE, MPI_BYTE, "native", MPI_INFO_NULL);
    MPICheckError(rv_file_view);

    /* Read the first two values */
    std::array<uint64_t, 2> num_bytes;

    MPI_Status status;

    size_t offset{0};

    /* Move to the start of the file */
    const int rv_seek_start = MPI_File_seek(fhandle, 0, MPI_SEEK_SET);
    MPICheckError(rv_seek_start);

    /* Read the first two SizeTypes */
    const int rv_start_bytes = MPI_File_read(fhandle, num_bytes.data(), 2, MPI_UINT64_T, &status);
    MPICheckError(rv_start_bytes);
    CheckMPIReadCorrectness(&status, MPI_UINT64_T, 2);

    [[maybe_unused]] const SizeType num_global_bytes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(num_bytes[0]);
    ++offset;
    const SizeType num_preamble_bytes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(num_bytes[1]);
    ++offset;

    const SizeType num_preamble_values = num_preamble_bytes / sizeof(uint64_t);

    /* Move to the start of the file */
    const int rv_seek_start_again = MPI_File_seek(fhandle, 0, MPI_SEEK_SET);
    MPICheckError(rv_seek_start_again);

    /* Read the complete preamble */
    std::vector<uint64_t> preamble(num_preamble_values);
    const int rv_preamble = MPI_File_read(fhandle, preamble.data(), num_preamble_values, MPI_UINT64_T, &status);
    MPICheckError(rv_preamble);
    CheckMPIReadCorrectness(&status, MPI_UINT64_T, num_preamble_values);

    PrintCompressionInfo(preamble, file_name);

    /* Close the file */
    const int rv_close = MPI_File_close(&fhandle);
    MPICheckError(rv_close);

    cmc_debug_msg("The file ", file_name, " has been closed.");
}

template<OneByteArithmeticType T>
inline T 
GetUnpredictableValue(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
{
    const auto value = stream_decoder.GetNextBitSequence<OneByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
    return std::bit_cast<T>(value);
}

template<TwoByteArithmeticType T>
inline T 
GetUnpredictableValue(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
{
    const auto value = stream_decoder.GetNextBitSequence<TwoByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
    return std::bit_cast<T>(value);
}

template<FourByteArithmeticType T>
inline T 
GetUnpredictableValue(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
{
    const auto value = stream_decoder.GetNextBitSequence<FourByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
    return std::bit_cast<T>(value);
}

template<EightByteArithmeticType T>
inline T 
GetUnpredictableValue(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
{
    const auto value = stream_decoder.GetNextBitSequence<EightByteResidualType>(sizeof(T) * cmc::bits::kCharBit);
    return std::bit_cast<T>(value);
}

constexpr int kMaxDecompressionLevelUndefined = -1;

}
