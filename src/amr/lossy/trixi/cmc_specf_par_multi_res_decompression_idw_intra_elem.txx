namespace cmc::par::lossy::multi_res::idw::trixi
{

template<ArithmeticType T, int32_t DIM, int32_t N>
struct RefinementIntraElementData
{
    RefinementIntraElementData(const std::span<T> current_data, cmc::bits::StreamDecoder<SymbolType>& stream_decoder_)
    : data(current_data), stream_decoder{stream_decoder_}
    {
        static_assert(N >= 1);

        fine_elem_data.reserve(current_data.size() * kGetNumPointsPerElement<DIM, N>());
    }

    void PerformRefinement(const int coarse_value_id, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates);

    const std::span<T> data;
    cmc::bits::StreamDecoder<SymbolType>& stream_decoder;
    std::vector<T> fine_elem_data;
};


template<ArithmeticType T, int32_t DIM, int32_t N>
std::array<T, kGetNumPointsPerElement<DIM, N>()>
PerformElementDecoding(cmc::bits::StreamDecoder<SymbolType>& stream_decoder, const T coarse_predictor, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
{
    constexpr int kNumControlPoints = kNumIntraElemControlValues<DIM>;
    constexpr int kNumInitPredictionPoints = kNumInitDataPredictions<DIM, N>;

    /* Allocate the predicted data on the element */
    std::array<T, kGetNumPointsPerElement<DIM, N>()> predictions;

    cmc_assert(reference_coordinates.size() == static_cast<size_t>(kGetNumPointsPerElement<DIM, N>()));

    /* Create the prediction control values */
    std::vector<cmc::util::idw::PointData<T, DIM>> prediction_control_values(kNumControlPoints);

    {
    /* Get the indices of the control values */
    constexpr std::array<int, kNumControlPoints> control_val_indices = GetControlValueIndices<DIM, N>();

    /* Assign the correct reference coordinates to the control values */
    for (int cidx{0}; cidx < kNumIntraElemControlValues<DIM>; ++cidx)
    {
        prediction_control_values[cidx].coordinates = reference_coordinates[control_val_indices[cidx]];
    }
    
    /* Recreate the control values */
    for (int cidx{0}; cidx < kNumControlPoints; ++cidx)
    {
        /* Get the entropy symbol */
        SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

        /* Check first entropy symbol for "ProcessEnd", elements are coded contiguously and there cannot be a partition bound wihtin an element */
        if (cidx == 0 && symbol == kProcessEndSymbol) [[unlikely]]
        {
            while (symbol == kProcessEndSymbol)
            {
                stream_decoder.ApplyProcessEndSymbol64Bit();
                symbol = stream_decoder.DecodeNextEntropySymbol();
            }
        }

        /* Check, if the value was un-predictable */
        if (symbol == kFlagUnpredictable) [[unlikely]]
        {
            /* Get the unpredicted value from the stream */
            const T unpredicted_value = cmc::par::lossy::multi_res::idw::trixi::GetUnpredictableValue<T>(stream_decoder);

            /* We store the unpredicted value */
            predictions[control_val_indices[cidx]] = unpredicted_value;

        } else
        {
            /* Get the quantization bin from the entropy code */
            const auto [was_prediction_greater, quant_bin] = GetQuantizationBinFromEntropySymbol(symbol);

            /* Apply the de-quantization */
            predictions[control_val_indices[cidx]] = coarse_predictor + ((was_prediction_greater ? -2.0 : +2.0) * permitted_abs_error * quant_bin);
        }

        /* Store the predicted values as a control value */
        prediction_control_values[cidx].data = predictions[control_val_indices[cidx]];
    }

    }

    /* Get the prediction indices */
    constexpr std::array<int, kNumInitPredictionPoints> prediciton_indices = GetPredictionReferenceCoordinates<DIM, N>();

    /* For the second prediciton step, we do perform an IDW prediction on the reference coordinates */
    for (int iidx{0}; iidx < kNumInitPredictionPoints; ++iidx)
    {
        /* Decode the next entropy symbol, since the whole element is encoded contiguously, there cannot be a "ProcessEnd"-Symbol in between */
        const SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();
        
        /* Check if it is an unpredictable value */
        if (symbol == cmc::par::lossy::multi_res::kFlagUnpredictable) [[unlikely]]
        {
            /* Get the unpredicted value from the stream */
            const T unpredicted_value = cmc::par::lossy::multi_res::idw::trixi::GetUnpredictableValue<T>(stream_decoder);

            /* We store the unpredicted value */
            predictions[prediciton_indices[iidx]] = unpredicted_value;

        } else
        {
            /* Get the quantization bin */
            const auto [was_prediction_greater, quant_bin] = GetQuantizationBinFromEntropySymbol(symbol);

            /* Perform the IDW prediction */
            const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T, DIM>(prediction_control_values, reference_coordinates[prediciton_indices[iidx]]);

            /* Perform the de-quantization */
            predictions[prediciton_indices[iidx]] = prediction + ((was_prediction_greater ? -2.0 : +2.0) * permitted_abs_error * quant_bin);
        }
    }

    return predictions;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline void
RefinementIntraElementData<T, DIM, N>::PerformRefinement(const int coarse_value_id, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
{
    /* Perform the element decoding */
    const std::array<T, kGetNumPointsPerElement<DIM, N>()> elem_data = PerformElementDecoding<T, DIM, N>(this->stream_decoder, this->data[coarse_value_id], permitted_abs_error, reference_coordinates);

    /* Copy the data to the fine value output */
    std::copy_n(elem_data.begin(), kGetNumPointsPerElement<DIM, N>(), std::back_inserter(this->fine_elem_data));
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
SkipToNextCompressedElement(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
{
    /* We always need to skip the first level prediction control values and afterwards the second level predictions of the init data */
    constexpr int kNumControlPoints = kNumIntraElemControlValues<DIM>;
    constexpr int kNumInitPredictionPoints = kNumInitDataPredictions<DIM, N>;

    /* Iterate over all control values */
    for (int cidx{0}; cidx < kNumControlPoints; ++cidx)
    {
        /* Decode the next entropy symbol */
        SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

        if (cidx == 0 && symbol == kProcessEndSymbol) [[unlikely]]
        {
            while (symbol == kProcessEndSymbol)
            {
                stream_decoder.ApplyProcessEndSymbol64Bit();
                symbol = stream_decoder.DecodeNextEntropySymbol();
            }
        }
        
        /* Check if it is an unpredictable value */
        if (symbol == cmc::par::lossy::multi_res::kFlagUnpredictable) [[unlikely]]
        {
            /* In that case, we need to skip the the full unpredictable value */
            stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);
        }
    }

    /* Iterate over all prediction data points */
    for (int iidx{0}; iidx < kNumInitPredictionPoints; ++iidx)
    {
        /* Decode the next entropy symbol */
        SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();
        
        /* Check if it is an unpredictable value */
        if (symbol == cmc::par::lossy::multi_res::kFlagUnpredictable) [[unlikely]]
        {
            /* In that case, we need to skip the the full unpredictable value */
            stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);
        }
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
DecompressionVariableMultiData<T, DIM, N>::SetStartPositionForIntraElemStreamDecoder(cmc::bits::StreamDecoder<SymbolType>& stream_decoder, const cmc::bits::vector_view level_encoding, const std::vector<LevelPartition>& level_partition_info, const SizeType mesh_offset, [[maybe_unused]] const SizeType num_local_elems)
{   
    /* Find first (potential non-local) partition bound */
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
    const SizeType first_partition_bound_offset = level_partition_info[first_part_idx].elem_offset;

    /* Set the start to the first relevant partition bound */
    const SizeType level_entropy_offset = level_partition_info[first_part_idx].coding_byte_offset;

    /* Set the level stream decoder correctly */
    cmc::bits::vector_view adjusted_level_data = level_encoding;

    adjusted_level_data.MoveToOffsetBitInStream(level_entropy_offset * cmc::bits::kCharBit);

    /* Set the adjusted in the stream decoder */
    stream_decoder.StartDecoding(adjusted_level_data);

    /* And now, we need to skip the number of entropy codes for a fixed amount of elements */
    const int num_elems_to_skip = mesh_offset - first_partition_bound_offset;

    for (int elem_idx{0}; elem_idx < num_elems_to_skip; ++elem_idx)
    {
        /* Skip this elements significant bits in the encoded stream */
        SkipToNextCompressedElement<T, DIM, N>(stream_decoder);
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
DecompressionVariableMultiData<T, DIM, N>::DecodeIntraElementSteps()
{
    cmc_assert(this->compression_info_.intra_elem_compression_levels == 1);

    /* Set up the Huffman decoder within the stream decoder */
    this->stream_decoder_.StartHuffmanCodesDecoding(this->compression_info_.GetIntraElementCompressionHuffmanCodes());

    const int num_mesh_compression_levels = this->compression_info_.mesh_compression_levels;
    /* Currently, there is only one intra-element compression iteration */
    cmc_assert(this->compression_info_.intra_elem_compression_levels == 1);
    const int intra_lvl = 0;
    
    cmc_debug_msg("The intra element decompression step ", num_mesh_compression_levels + intra_lvl," starts...");
    /****** Get the correct view on this level for each process ******/
    /* Get the Level partition information */
    const std::vector<LevelPartition> intra_level_data_partition = this->compression_info_.GetLevelPartition(num_mesh_compression_levels + intra_lvl);

    /* Get the global offset of the first element */
    const SizeType mesh_offset = (SizeType) t8_forest_get_first_local_leaf_element_id(mesh_.GetMesh());
    const SizeType num_local_elems = (SizeType) t8_forest_get_local_num_leaf_elements(mesh_.GetMesh());

    /* Open shared data window on this levels encoding */
    const uint64_t* shared_intra_lvl_start_ptr = this->OpenSharedLevelDataWindow(num_mesh_compression_levels + intra_lvl);

    /* Create an encoded level data view */
    cmc::bits::vector_view intra_level_data_encoding(shared_intra_lvl_start_ptr);

    /* Setup intra element decompression view */
    this->SetStartPositionForIntraElemStreamDecoder(this->stream_decoder_, intra_level_data_encoding, intra_level_data_partition, mesh_offset, num_local_elems);
    
    /* Setup the decompressor */
    RefinementIntraElementData<T, DIM, N> intra_level_decompressor(std::span<T>(this->data_), this->stream_decoder_);

    /* Get the forest's scheme */
    const t8_scheme_c* scheme = t8_forest_get_scheme(this->mesh_.GetMesh());

    /* Get the number of local trees in the mesh */
    const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(this->mesh_.GetMesh());

    int elem_offset{0};

    /* Iterate over all elements in all trees */
    for (int tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
    {
        /* Get the class of the tree */
        const t8_eclass_t tree_class = t8_forest_get_tree_class (this->mesh_.GetMesh(), tree_idx);

        /* Get the number of elements in the tree */
        const t8_locidx_t  num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (this->mesh_.GetMesh(), tree_idx);

        /* Get the global tree id */
        const int global_tree_id = t8_forest_global_tree_id (this->mesh_.GetMesh(), tree_idx);

        /* Iterate over all tree-local elements and encode them */
        for (int elem_idx = 0; elem_idx < num_elements_in_tree; ++elem_idx)
        {
            /* Get the current element */
            const t8_element_t* element = t8_forest_get_leaf_element_in_tree (this->mesh_.GetMesh(), tree_idx, elem_idx);

            /* Get the permmitted absolute error for this element */
            const float permitted_abs_error = this->error_mesh_->GetPermittedAbsError(scheme, global_tree_id, tree_class, element);

            /* Perform the element-wise intra decompression */
            intra_level_decompressor.PerformRefinement(elem_offset, permitted_abs_error, this->reference_coordinates_);

            /* Update the offsets */
            ++elem_offset;
        }
    }
    
    /* Store the output data */
    this->data_ = std::move(intra_level_decompressor.fine_elem_data);

    /* CLose this levels data window */
    this->CloseSharedLevelDataWindow();

    /* Update the decompression count */
    ++(this->decompression_step_idx_);
    cmc_debug_msg("The intra element decompression step ", num_mesh_compression_levels + intra_lvl, " has been completed.");
}

}
