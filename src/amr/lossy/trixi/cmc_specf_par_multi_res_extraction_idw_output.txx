namespace cmc::par::lossy::multi_res::idw::trixi
{

template<ArithmeticType T>
struct DataOutput
{
    explicit DataOutput(const MPI_Offset byte_offset_, std::vector<uint64_t>&& data_stream_)
    : offset{byte_offset_}, data_stream(std::move(data_stream_)) {}

    MPI_Offset offset;
    std::vector<uint64_t> data_stream;
};

template<int32_t DIM, int32_t N>
inline SizeType
GetVarHeaderSize(const int mesh_compression_levels, const bool has_intra_element_compression)
{
    static_assert(sizeof(uint8_t) == sizeof(char));
    cmc_assert(mesh_compression_levels > 0);
    return (sizeof(SizeType) //Global Number of Bytes (this value included)
            + sizeof(SizeType) //Num bytes until root level encoding starts (this value included)
            + kNumCharsVariableName * sizeof(char) //Variable Name
            + sizeof(SizeType) //CmcType = Data Type (e.g. float)
            + sizeof(SizeType) //Dimensionality
            + sizeof(SizeType) //Num Data per dimension
            + sizeof(SizeType) //Size of MPI communicator
            + sizeof(SizeType) //Compression Scheme
            + sizeof(SizeType) //Num Mesh Compression Levels
            + sizeof(SizeType) //Num Intra Element Compression Levels
            + sizeof(SizeType) //Intra Element Compression PackSize
            + (mesh_compression_levels + (has_intra_element_compression ? 1 : 0)) * sizeof(SizeType) //Global Bytes per Level
            + ((mesh_compression_levels - 1) * sizeof(SizeType)) //Global Element Indications per level
            + sizeof(SizeType) //Num Global Initial Elements
            + sizeof(SizeType) //Num Bytes Partition Table
            + sizeof(SizeType) //Num Bytes Serialized Huffman Codes Mesh Encoding Steps
            + sizeof(SizeType) //Num Bytes Serialized Huffman Codes Intra Element Encoding
            + sizeof(SizeType) //Num Bytes global mesh encoding
            + sizeof(SizeType) //Num Bytes Encoding of ErrorMesh
            + (has_intra_element_compression ? sizeof(SizeType) * ((DIM * kGetNumPointsPerElement<DIM, N>()) / 2 + ((DIM * kGetNumPointsPerElement<DIM, N>()) % 2 != 0 ? 1 : 0)) : 0) //Num bytes reference coordinates
           );
}

inline SizeType
GetPartitionTableSize(const int mesh_compression_levels, const bool has_intra_element_compression, const int comm_size)
{
    cmc_assert(mesh_compression_levels > 0);
    /* We have an offset for each process on each level storing the mesh_elem_offset and the intra level coding byte offset */
    return sizeof(SizeType) * 2 * (mesh_compression_levels + (has_intra_element_compression ? 1 : 0)) * comm_size;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::AppendVariableHeaderToStream(std::vector<uint64_t>& stream, const SizeType global_byte_count, const SizeType start_root_level_encoding_offset,
                                                                      const int mesh_compression_levels, const std::vector<SizeType>& global_bytes_per_level)
{
    /* Number of mesh encoding steps */
    const int num_global_mesh_encoding_steps = this->levelwise_encoded_data_.size();

    /* Compute the number of bytes needed for the variable header */
    [[maybe_unused]] const SizeType num_bytes_var_header = GetVarHeaderSize<DIM, N>(num_global_mesh_encoding_steps, this->HasIntraElementCompression());

    /** Fill the header **/
    /* Global Bytes compressed variable */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(global_byte_count));

    /* Store the offset from the stream start to the start of the root level encoding */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(start_root_level_encoding_offset));

    /* Variable Name */
    static_assert(8 * sizeof(char) == sizeof(uint64_t));
    cmc_assert(kNumCharsVariableName == sizeof(SizeType) * 32);
    if (this->name_.size() > kNumCharsVariableName)
    {
        /* Copy on the the number of bytes that are within the permitted range */
        cmc_warn_msg("The variable name '", this->name_, "' is too long; it gets trimmed to ", kNumCharsVariableName, " characters.");
    } 
    std::array<uint64_t, 32> var_name{}; //Filled with zeros, i.e. chars of '\0'
    int name_char_count{7}, val_idx{0};
    for (size_t idx{0}; idx < this->name_.size() && idx < kNumCharsVariableName; ++idx)
    {
        var_name[val_idx] |= (static_cast<SizeType>(static_cast<unsigned char>(this->name_[idx])) << (cmc::bits::kCharBit * name_char_count));
        --name_char_count;
        if (name_char_count < 0)
        {
            ++val_idx;
            name_char_count = 7;
        }
    }
    /* Copy the name to the stream */
    for (int idx{0}; idx < 32; ++idx)
    {
        stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(var_name[idx]));
    }

    /* Store the data type */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(ConvertToCmcType<T>())));

    /* Store the dimensionality */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(DIM)));

    /* Store the number of data per element per dimension */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(N)));

    /* Store the size of the MPI Communicator */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(this->comm_size_)));

    /* Store the compression scheme */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(CompressionSchema::ParallelLossyIDWMultiDataMultiResExtraction)));

    /* Store the number of mesh compresion levels */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(mesh_compression_levels)));

    /* Store the number of intra element compression levels */
    const SizeType num_intra_compression_levels = (this->HasIntraElementCompression() ? 1 : 0);
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(num_intra_compression_levels));

    /* Store the utilized PackSize for intra element compression */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(kPackSize<DIM>)));

    /* Append the global level bytes */
    cmc_assert(static_cast<int>(global_bytes_per_level.size()) == mesh_compression_levels + (this->HasIntraElementCompression() ? 1 : 0));
    for (auto lvl_iter = global_bytes_per_level.begin(); lvl_iter != global_bytes_per_level.end(); ++lvl_iter)
    {
        stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(*lvl_iter)));
    }

    /* Apped the global num elements per level */
    cmc_assert(static_cast<int>(this->num_elements_per_level_.size()) == num_global_mesh_encoding_steps - 1);
    for (auto lvl_elem_iter = this->num_elements_per_level_.begin(); lvl_elem_iter != this->num_elements_per_level_.end(); ++lvl_elem_iter)
    {
        stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(*lvl_elem_iter)));
    }

    /* Push global number of initial leaf elements */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(this->num_global_init_elements_)));

    /* Store the number of bytes for the partition table */
    const SizeType partition_table_bytes = GetPartitionTableSize(mesh_compression_levels, this->HasIntraElementCompression(), this->comm_size_);
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(partition_table_bytes));

    /* Store the Huffman Code Lengths for the mesh encoding steps */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(this->serialized_entropy_dictionary_.size() * sizeof(uint64_t)));

    /* Store the Huffman Code Lengths for the intra element coding */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(this->serialized_intra_element_entropy_dictionary_.size() * sizeof(uint64_t)));

    /* Store the length of the global mesh encoding */
    cmc_assert(this->global_mesh_encoding_.size() == ComputeGlobalMeshEncodingLength(this->num_elements_per_level_));

    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(this->global_mesh_encoding_.size() * sizeof(uint64_t))));

    /* Store the length if the global error mesh encoding */
    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(static_cast<SizeType>(this->error_mesh_encoding_size_bytes_)));

    /* At last, we store the reference coordinates if there is an intra-element compression */
    if constexpr (N > 1)
    {
        static_assert(sizeof(uint32_t) == sizeof(float));

        uint64_t packed_data{0};
        int front_back_indicator{0};
        /* Iterate over all reference coordinates */
        for (const cmc::util::idw::Coordinate<DIM>& coords : this->reference_coordinates_)
        {
            /* Iterate over all dimensional coordinates */
            for (auto dim_iter = coords.coordinates.begin(); dim_iter != coords.coordinates.end(); ++dim_iter)
            {
                if (front_back_indicator % 2 == 0)
                {
                    /* Push it to the front */
                    packed_data = (static_cast<uint64_t>(std::bit_cast<uint32_t>(*dim_iter)) << 32);
                } else
                {
                    /* Push it to the back and store it */
                    packed_data |= static_cast<uint64_t>(std::bit_cast<uint32_t>(*dim_iter));
                    stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(packed_data));
                }
                /* Update the indicator for the next iteration */
                ++front_back_indicator;
            }
        }
        /* Potentially, push the last incomplete uint64_t to the stream */
        if (front_back_indicator % 2 == 1)
        {
            /* Store the incomplete value */
            stream.push_back(cmc::bits::ConvertToBigEndian<SizeType>(packed_data));
        }
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<PartitionInfo>
CompressionVariableMultiData<T, DIM, N>::GatherPartitionInfo()
{
    /* Number of overall encdoing steps */
    const int num_global_encoding_steps = this->levelwise_encoded_data_.size() + (this->HasIntraElementCompression() ? 1 : 0);
    cmc_assert(static_cast<size_t>(num_global_encoding_steps) == this->level_partitioning_info_.size());

    /* Compute the global partition table */
    const std::vector<PartitionInfo> global_partition_table = 
        cmc::par::GatherPartitionInfo(this->level_partitioning_info_,
                                      this->comm_,
                                      this->comm_size_);

    /* Number of element levels */
    const int num_levels = this->coarsening_indications_.size();

    /* Compute the global number of elements per level */
    std::vector<uint64_t> global_elems_per_level = GetGlobalNumberOfElemsPerLevel(global_partition_table, num_global_encoding_steps, 
                                                                                  num_levels, this->comm_size_);

    /* Store the number of global elements per level */
    this->num_elements_per_level_ = std::move(global_elems_per_level);

    return global_partition_table;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::CollectMeshEncodingOnTheRootRank(const std::vector<PartitionInfo>& global_partition_table)
{

    const int kRecvRank = 0;

    /* Number of overall encdoing steps */
    const int num_global_encoding_steps = this->levelwise_encoded_data_.size() + (this->HasIntraElementCompression() ? 1 : 0);

    /* Number of mesh encoding steps */
    const int num_global_mesh_encoding_steps = this->levelwise_encoded_data_.size();

    /* Compute the offseted mesh encodings */
    const std::vector<std::vector<uint64_t>> offseted_level_mesh_encodings =
        cmc::par::AdjustEncodedMeshLevelEncodings(global_partition_table,
                                                  this->coarsening_indications_,
                                                  num_global_mesh_encoding_steps,
                                                  num_global_encoding_steps,
                                                  this->comm_rank_);

    /* Compute the global mesh encoding */
    std::vector<uint64_t> global_mesh_encoding =
        cmc::par::CollectMeshEncodingOnRank(kRecvRank, this->comm_,
                                            offseted_level_mesh_encodings,
                                            global_partition_table,
                                            this->num_elements_per_level_,
                                            num_global_encoding_steps);

    /* Store the global mesh encoding on the root rank */
    this->global_mesh_encoding_ = std::move(global_mesh_encoding);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
uint64_t
CompressionVariableMultiData<T, DIM, N>::ComputeGlobalFileSize(const std::vector<PartitionInfo>& global_partition_info) const
{
    /* Number of mesh encoding steps */
    const int num_global_mesh_encoding_steps = this->levelwise_encoded_data_.size();

    /* Number of overall encdoing steps */
    const int num_global_encoding_steps = this->levelwise_encoded_data_.size() + (this->HasIntraElementCompression() ? 1 : 0);

    /* Determine the start_offset, e.g. the number of bytes that will be prepended by the root rank to the compressed data */
    const uint64_t start_encoding_offset_ = GetVarHeaderSize<DIM, N>(num_global_mesh_encoding_steps, this->HasIntraElementCompression())
                                            + GetPartitionTableSize(num_global_mesh_encoding_steps, this->HasIntraElementCompression(), this->comm_size_)
                                            + this->serialized_entropy_dictionary_.size() * sizeof(uint64_t)
                                            + this->serialized_intra_element_entropy_dictionary_.size() * sizeof(uint64_t)
                                            + ComputeGlobalMeshEncodingLength(this->num_elements_per_level_) * sizeof(uint64_t)
                                            + this->error_mesh_encoding_size_bytes_;

    /* Start encoding offset */
    uint64_t current_byte_offset{start_encoding_offset_};

    /* Determine process-locally the offsets writing the data to the file */
    for (int mesh_lvl_idx{0}; mesh_lvl_idx < num_global_mesh_encoding_steps; ++mesh_lvl_idx)
    {
        /* On each mesh encoding level, each process has the opportunity to write data */
        for (int rank_id{0}; rank_id < this->comm_size_; ++rank_id)
        {
            /* Add up the encoding lengths of all processes */
            const int allgather_access_idx = rank_id * num_global_encoding_steps + mesh_lvl_idx;
            /* Add the length of the corresponding stream */
            current_byte_offset += global_partition_info[allgather_access_idx].num_bytes_encoding;
        }
    }

    /* Potentially, add the intra element compression */
    if (this->HasIntraElementCompression())
    {
        /* Iterate over all ranks and let them store their intra element coding */
        for (int rank_id{0}; rank_id < this->comm_size_; ++rank_id)
        {
            const int allgather_access_idx = rank_id * num_global_encoding_steps + num_global_mesh_encoding_steps;
            /* Add the length of the corresponding stream */
            current_byte_offset += global_partition_info[allgather_access_idx].num_bytes_encoding;
        }
    }

    /* Now after storing the offsets of each rank on each level, we are left with the overall byte count of this compressed variable */
    return static_cast<uint64_t>(current_byte_offset);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::GenerateOuputStreams(const std::vector<PartitionInfo>& global_partition_info)
{
    cmc_assert(this->output_streams_.empty() == true);
    cmc_assert(this->comm_size_ * this->level_partitioning_info_.size() == global_partition_info.size());

    /* Number of mesh encoding steps */
    const int num_global_mesh_encoding_steps = this->levelwise_encoded_data_.size();

    /* Number of overall encdoing steps */
    const int num_global_encoding_steps = this->levelwise_encoded_data_.size() + (this->HasIntraElementCompression() ? 1 : 0);
    
    /* Collect the global level-wise mesh encoding on the root rank */
    this->CollectMeshEncodingOnTheRootRank(global_partition_info);

    /* Allocate a vector for the data output */
    this->output_streams_.reserve(num_global_encoding_steps);

    /* Determine the start_offset, e.g. the number of bytes that will be prepended by the root rank to the compressed data */
    const uint64_t start_encoding_offset_ = GetVarHeaderSize<DIM, N>(num_global_mesh_encoding_steps, this->HasIntraElementCompression())
                                            + GetPartitionTableSize(num_global_mesh_encoding_steps, this->HasIntraElementCompression(), this->comm_size_)
                                            + this->serialized_entropy_dictionary_.size() * sizeof(uint64_t)
                                            + this->serialized_intra_element_entropy_dictionary_.size() * sizeof(uint64_t)
                                            + ComputeGlobalMeshEncodingLength(this->num_elements_per_level_) * sizeof(uint64_t)
                                            + this->error_mesh_encoding_size_bytes_;
    uint64_t current_byte_offset{start_encoding_offset_};

    /* Define an iterator to the local encoded data */
    auto lvl_iter = levelwise_encoded_data_.begin();

    /* Determine process-locally the offsets writing the data to the file */
    for (int mesh_lvl_idx{0}; mesh_lvl_idx < num_global_mesh_encoding_steps; ++mesh_lvl_idx)
    {
        /* On each mesh encoding level, each process has the opportunity to write data */
        for (int rank_id{0}; rank_id < this->comm_size_; ++rank_id)
        {
            /* Check if it is this processes turn to write data */
            if (rank_id == this->comm_rank_)
            {
                /* If we match the turn of the serialized ouput, we store the current offset */
                output_streams_.emplace_back(static_cast<MPI_Offset>(current_byte_offset), std::move(*lvl_iter));
                
                /* Check if the local length coincides with the length that has been dsitributed to the other ranks */
                cmc_assert(output_streams_.back().data_stream.size() * sizeof(uint64_t) == global_partition_info[this->comm_rank_ * num_global_encoding_steps + mesh_lvl_idx].num_bytes_encoding);

                /* Add the offset for the current data stream */
                current_byte_offset += output_streams_.back().data_stream.size() * sizeof(uint64_t);

                /* Overwrite the vector from which the data has been moved */
                *lvl_iter = std::vector<uint64_t>();

                /* Move to the next local encoded stream */
                ++lvl_iter;
            } else
            {
                /* In case, it is not this processes turn to write data, we just add to the offset */
                const int allgather_access_idx = rank_id * num_global_encoding_steps + mesh_lvl_idx;
                /* Add the length of the corresponding stream */
                current_byte_offset += global_partition_info[allgather_access_idx].num_bytes_encoding;
            }
        }
    }

    /* Potentially, add the intra element compression */
    if (this->HasIntraElementCompression())
    {
        /* Iterate over all ranks and let them store their intra element coding */
        for (int rank_id{0}; rank_id < this->comm_size_; ++rank_id)
        {
            /* Check if it is this processes turn to write data */
            if (rank_id == this->comm_rank_)
            {
                /* If we match the turn of the serialized ouput, we store the current offset */
                this->output_streams_.emplace_back(static_cast<MPI_Offset>(current_byte_offset), std::move(this->intra_elem_encoded_data_));
                
                /* Check if the local length coincides with the length that has been dsitributed to the other ranks */
                cmc_assert(this->output_streams_.back().data_stream.size() * sizeof(uint64_t) == global_partition_info[this->comm_rank_ * num_global_encoding_steps + num_global_mesh_encoding_steps].num_bytes_encoding);

                /* Add the offset for the current data stream */
                current_byte_offset += this->output_streams_.back().data_stream.size() * sizeof(uint64_t);
                
                /* Overwrite the vector from which the data has been moved */
                this->intra_elem_encoded_data_ = std::vector<uint64_t>();
            } else
            {
                /* In case, it is not this processes turn to write data, we just add to the offset */
                const int allgather_access_idx = rank_id * num_global_encoding_steps + num_global_mesh_encoding_steps;
                /* Add the length of the corresponding stream */
                current_byte_offset += global_partition_info[allgather_access_idx].num_bytes_encoding;
            }
        }
    }

    /* Now after storing the offsets of each rank on each level, we are left with the overall byte count of this compressed variable */
    cmc_assert(this->global_compressed_byte_count_ == current_byte_offset);

    /* In case of the root rank, we need to exchange the root level encoding and offset,
     * with an updated stream consisting of the variable header, partition table, huffman codes and level offsets, etc. */
    if (this->comm_rank_ == kRootRank)
    {
        /* Compute the bytes per level */
        const std::vector<SizeType> global_bytes_per_level = ComputeGlobalBytesPerLevel(global_partition_info, num_global_encoding_steps, this->comm_size_);

        /* Allocate a new vector which collects the start stream for the root rank */
        std::vector<uint64_t> root_rank_start_stream;
        root_rank_start_stream.reserve(start_encoding_offset_ / sizeof(uint64_t) + this->output_streams_[0].data_stream.size());

        /* Append the variable header */
        this->AppendVariableHeaderToStream(root_rank_start_stream, this->global_compressed_byte_count_, start_encoding_offset_, num_global_mesh_encoding_steps, global_bytes_per_level);

        /* Append the partition table */
        AppendPartitionTableToStream(root_rank_start_stream, global_partition_info, num_global_encoding_steps, this->comm_size_);

        /* Append the Huffman codes from the mesh encoding steps */
        std::copy_n(this->serialized_entropy_dictionary_.begin(), this->serialized_entropy_dictionary_.size(), std::back_inserter(root_rank_start_stream));

        /* Append the Huffman Codes from the intra-element encoding step */
        std::copy_n(this->serialized_intra_element_entropy_dictionary_.begin(), this->serialized_intra_element_entropy_dictionary_.size(), std::back_inserter(root_rank_start_stream));

        /* Append the mesh encoding */
        std::copy_n(this->global_mesh_encoding_.begin(), this->global_mesh_encoding_.size(), std::back_inserter(root_rank_start_stream));

        /* Append the error mesh encoding */
        cmc_assert(this->error_mesh_encoding_.size() * sizeof(uint64_t) == this->error_mesh_encoding_size_bytes_);
        std::copy_n(this->error_mesh_encoding_.begin(), this->error_mesh_encoding_.size(), std::back_inserter(root_rank_start_stream));

        /* Check the anticipated offset for correctness */
        cmc_debug_msg("Computed Byte-Start-Offset for Level-wise encodings: ", start_encoding_offset_, "; Actual Root-Rank File-Header-Byte-Length: ", root_rank_start_stream.size() * sizeof(uint64_t));

        cmc_assert(start_encoding_offset_ == root_rank_start_stream.size() * sizeof(uint64_t));

        /* Append the root level encoding of the root rank */
        std::copy_n(this->output_streams_[0].data_stream.begin(), this->output_streams_[0].data_stream.size(), std::back_inserter(root_rank_start_stream));

        /* Store the adjusted offset and the new data stream for the root rank */
        this->output_streams_[0].offset = 0;
        this->output_streams_[0].data_stream = std::move(root_rank_start_stream);
    }

    /* Now, all offsets and encoding streams have been added, and the ouput data is fully prepared for writing */
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::WriteCompressedData(const std::string& file_name)
{
    if (not this->is_already_compressed_)
    {
        cmc_err_msg("The data needs to be compressed first, before writing it to disk!");
    }
    
    /* Exchange the global level-wise partition tables */
    const std::vector<PartitionInfo> global_partition_info = this->GatherPartitionInfo();

    /* Compute the expected global fiel size */
    this->global_compressed_byte_count_ = this->ComputeGlobalFileSize(global_partition_info);

    /* Potentially, delete the file if it already exists */
    const std::filesystem::path output_file_path(file_name);
    if (this->comm_rank_ == kRootRank && std::filesystem::exists(output_file_path))
    {
        const int rv_delete = MPI_File_delete(file_name.c_str(), MPI_INFO_NULL);
        MPICheckError(rv_delete);
    }

    /* Let all processes wait until the file has been deleted */
    const int rv_barrier_delete = MPI_Barrier(this->comm_);
    MPICheckError(rv_barrier_delete);

    /* Allocate a MPI file handle */
    MPI_File fhandle;

    /* Open the file */
    constexpr int opening_mode = MPI_MODE_CREATE | MPI_MODE_WRONLY | MPI_MODE_EXCL;
    const int rv_open = MPI_File_open(this->comm_, file_name.c_str(), opening_mode, MPI_INFO_NULL, &fhandle);
    MPICheckError(rv_open);

    cmc_debug_msg(this->comm_, "The file ", file_name, " has been opened.");

    /* Set the native data representation */
    const int rv_file_view = MPI_File_set_view(fhandle, 0, MPI_BYTE, MPI_BYTE, "native", MPI_INFO_NULL);
    MPICheckError(rv_file_view);

    /* Pre-Allocate global file storage */
    cmc_assert(this->global_compressed_byte_count_ % sizeof(uint64_t) == 0);
    const uint64_t preallocation_size = this->global_compressed_byte_count_ + (this->global_compressed_byte_count_ % sizeof(uint64_t) != 0 ? (sizeof(uint64_t) - (this->global_compressed_byte_count_ % sizeof(uint64_t))) : 0);

    const int rv_file_prealloc = MPI_File_preallocate(fhandle, preallocation_size);
    MPICheckError(rv_file_prealloc);
    cmc_debug_msg(this->comm_, "The file has been pre-allocated.");
    
    /* Generate the output streams for writing the data to disk */
    this->GenerateOuputStreams(global_partition_info);

    /* Allocate a MPI status object */
    MPI_Status status;

    /* Iterate over all data streams and place them in the file */
    for (const auto& stream : this->output_streams_)
    {
        cmc_debug_msg("Rank ", this->comm_rank_, " writes ", stream.data_stream.size() * sizeof(uint64_t), " bytes at the (byte-)offset ", stream.offset, " into the compressed file.");
        /* Move the file handle to the correct position within the file */
        const int rv_pos_fhandle = MPI_File_seek(fhandle, stream.offset, MPI_SEEK_SET);
        MPICheckError(rv_pos_fhandle);

        /* Write the current stream to the file */
        const int rv_write_data_buffer = MPI_File_write(fhandle, stream.data_stream.data(), stream.data_stream.size(), MPI_UINT64_T, &status);
        MPICheckError(rv_write_data_buffer);
        CheckMPIWriteCorrectness(&status, MPI_UINT64_T, static_cast<int>(stream.data_stream.size()));
    }

    /* Close the file */
    const int rv_close = MPI_File_close(&fhandle);
    MPICheckError(rv_close);

    cmc_debug_msg(this->comm_, "The file ", file_name, " has been closed.");
    cmc_global_msg("The compressed data has been written to: ", file_name);
}


}