namespace cmc::par::lossy::multi_res::idw::trixi
{


template<ArithmeticType T, int32_t DIM, int32_t N>
void
DecompressionVariableMultiData<T, DIM, N>::InquireCompressionInfo()
{
    /* Read the first two SizeTypes from the file */
    std::array<uint64_t, 2> num_bytes{};

    MPI_Status status;

    /* We read the beginning from the header only on the root rank */
    /* Move to the start of the file */
    const int rv_seek_start = MPI_File_seek(this->fhandle_, 0, MPI_SEEK_SET);
    MPICheckError(rv_seek_start);

    /* Read the first two SizeTypes */
    const int rv_start_bytes = MPI_File_read(this->fhandle_, num_bytes.data(), 2, MPI_UINT64_T, &status);
    MPICheckError(rv_start_bytes);
    CheckMPIReadCorrectness(&status, MPI_UINT64_T, 2);
    
    /* Read the second value from the file which gives the number of preamble bytes */
    const SizeType num_preamble_bytes = cmc::bits::ConvertBigEndianToNativeEndianness<SizeType>(num_bytes[1]);

    const MPI_Aint stream_length_in_bytes = (this->shm_rank_ != kRootRank ? 0 : num_preamble_bytes);
    cmc_assert(stream_length_in_bytes % sizeof(uint64_t) == 0); //The stream length is a multiple of 64 bit
    const MPI_Aint stream_length = stream_length_in_bytes / sizeof(uint64_t);

    /* Allocate a shared window for the compression preamble */
    /* Since the data is relatively small, we allocate it from the root rank only and read it from this process only */
    const int rv_win_alloc = MPI_Win_allocate_shared(stream_length_in_bytes, sizeof(uint64_t), MPI_INFO_NULL, this->shm_comm_, &(this->compression_info_.shared_data_init_ptr), &(this->compression_info_.shared_data));
    MPICheckError(rv_win_alloc);

    if (this->shm_rank_ == kRootRank)
    {
        /* Move to the start of the file */
        const int rv_seek_start_again = MPI_File_seek(this->fhandle_, 0, MPI_SEEK_SET);
        MPICheckError(rv_seek_start_again);

        /* Read the complete preamble from the root rank of the shared communicator */
        const int rv_read_data = MPI_File_read(this->fhandle_, this->compression_info_.shared_data_init_ptr, stream_length, MPI_UINT64_T, &status);
        MPICheckError(rv_read_data);
        CheckMPIReadCorrectness(&status, MPI_UINT64_T, stream_length);
    }

    /* Next, we synchronize the window */
    const int rv_sync_win = MPI_Win_sync(this->compression_info_.shared_data);
    MPICheckError(rv_sync_win);

    /* Impose an additional barrier on the shared communicator */
    const int rv_shm_barrier = MPI_Barrier(this->shm_comm_);
    MPICheckError(rv_shm_barrier);

    /* Setup the decoding start for this level correctly */
    //const SizeType num_preamble_vals = num_preamble_bytes / sizeof(uint64_t);
    //this->compression_info_.shared_data_init_ptr -= (this->shm_rank_ != kRootRank ? num_preamble_vals : 0);
    [[maybe_unused]] MPI_Aint root_mem_size{0};
    [[maybe_unused]] int root_disp_unit{0};
    const int rv_bp_root_rank = MPI_Win_shared_query(this->compression_info_.shared_data, MPI_PROC_NULL, &root_mem_size, &root_disp_unit,
                                                     &(this->compression_info_.shared_data_init_ptr));
    MPICheckError(rv_bp_root_rank);

    /* Decode and store the compression info struct */
    DecodeCompressionInfoStruct(this->compression_info_);

    /* Set up the reference coordinates properly */
    if constexpr (N > 1)
    {
        cmc_assert(static_cast<size_t>(integral_pow<DIM>(N) * DIM) == this->compression_info_.reference_coordinates.size());
        
        constexpr int num_points_per_elem = integral_pow<DIM>(N);

        /* Allocate the reference coordinates */
        this->reference_coordinates_.reserve(num_points_per_elem);

        /* Assing the coordinates correctly */
        int access_idx{0};
        for (int data_idx{0}; data_idx < num_points_per_elem; ++data_idx)
        {
            /* Cosntruct a new coordinate */
            this->reference_coordinates_.emplace_back();

            /* Fill the dimensional coordinates of this point */
            for (int dim_idx{0}; dim_idx < DIM; ++dim_idx)
            {
                this->reference_coordinates_.back().coordinates[dim_idx] = this->compression_info_.reference_coordinates[access_idx];
                ++access_idx;
            }
        }
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
const uint64_t*
DecompressionVariableMultiData<T, DIM, N>::OpenSharedLevelDataWindow(const int level)
{
    cmc_assert(this->compression_info_.global_level_bytes.size() > static_cast<size_t>(level) && level >= 0);

    /* Compute equal distributions for the whole data level */
    const SizeType num_global_lvl_vals = this->compression_info_.global_level_bytes[level] / sizeof(uint64_t);

    cmc_debug_msg("Num global uint64_ts on encoded level: ", num_global_lvl_vals);

    const SizeType proc_offset_val_stream = static_cast<SizeType>(((static_cast<double>(this->shm_rank_) * static_cast<long double>(num_global_lvl_vals)) / static_cast<double>(this->shm_size_)));
    const SizeType next_proc_offset_val_stream = static_cast<SizeType>(((static_cast<double>(this->shm_rank_ + 1) * static_cast<long double>(num_global_lvl_vals)) / static_cast<double>(this->shm_size_)));
    cmc_assert(proc_offset_val_stream <= next_proc_offset_val_stream);
    const int val_stream_length = static_cast<int>(next_proc_offset_val_stream - proc_offset_val_stream);
    const int byte_stream_length = val_stream_length * sizeof(uint64_t);

    /* Allocate a window on the shared memory communicators */
    uint64_t* shm_mem{nullptr};
    const int rv_win_alloc = MPI_Win_allocate_shared(static_cast<MPI_Aint>(byte_stream_length), sizeof(uint64_t), MPI_INFO_NULL, this->shm_comm_, &shm_mem, &(this->lvl_window_));
    MPICheckError(rv_win_alloc);

    /* Move to the correct position in the file for the current level on the current process */
    const MPI_Offset var_level_offset = std::accumulate(this->compression_info_.global_level_bytes.begin(), std::next(this->compression_info_.global_level_bytes.begin(), level), 0);
    const MPI_Offset file_offset = this->compression_info_.offset_start_encoding + var_level_offset + proc_offset_val_stream * sizeof(uint64_t);
    
    cmc_debug_msg("File Offset: ", file_offset);

    const int rv_seek_start = MPI_File_seek(this->fhandle_, file_offset, MPI_SEEK_SET);
    MPICheckError(rv_seek_start);

    /* Read the corresponding data */
    MPI_Status status;
    const int rv_read_data = MPI_File_read(this->fhandle_, shm_mem, val_stream_length, MPI_UINT64_T, &status);
    MPICheckError(rv_read_data);
    CheckMPIReadCorrectness(&status, MPI_UINT64_T, val_stream_length);

    /* Next, we synchronize the window */
    const int rv_sync_win = MPI_Win_sync(this->lvl_window_);
    MPICheckError(rv_sync_win);

    /* Impose an additional barrier on the shared communicator */
    const int rv_shm_barrier = MPI_Barrier(this->shm_comm_);
    MPICheckError(rv_shm_barrier);

    /* Setup the decoding start for this level correctly */
    //const uint64_t* global_var_start = shm_mem - proc_offset_val_stream;
    uint64_t* global_var_start{nullptr};
    [[maybe_unused]] MPI_Aint root_mem_size{0};
    [[maybe_unused]] int root_disp_unit{0};
    const int rv_bp_root_rank = MPI_Win_shared_query(this->lvl_window_, MPI_PROC_NULL, &root_mem_size, &root_disp_unit,
                                                     &(global_var_start));
    MPICheckError(rv_bp_root_rank);

    return global_var_start;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
DecompressionVariableMultiData<T, DIM, N>::CloseSharedLevelDataWindow()
{
    /* Impose a barrier to finish all outstanding reads */
    const int rv_shm_barrier = MPI_Barrier(this->shm_comm_);
    MPICheckError(rv_shm_barrier);

    /* Free the allocated window */
    const int rv_win_free = MPI_Win_free(&(this->lvl_window_));
    MPICheckError(rv_win_free);
}

}
