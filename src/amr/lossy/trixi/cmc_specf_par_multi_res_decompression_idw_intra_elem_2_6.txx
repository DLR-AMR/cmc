namespace cmc::par::lossy::multi_res::idw::trixi
{

template<ArithmeticType T>
struct RefinementIntraElementData<T, 2, 6>
{
    /* In 2D with four points per dim, we have in total 16 DOFs per element.
     * The prediciton follows in three stages.
     * We start from a single value and predict two new control values (=DOFs).
     * The prediciton of 2 additional control values is performed.
     * This yields 4 control points whcih are utilized to predict 4 new control values.
     * Finally, this yields 8 control values which are used to predict the remaining eight DOFs.
      */
    constexpr static int32_t kNumStage1PredictionPoints() {return 2;}
    constexpr static int32_t kNumStage1ControlPoints() {return 2;}
    constexpr static int32_t kNumStage2PredictionPoints() {return 2;}
    constexpr static int32_t kNumStage2ControlPoints() {return 4;}
    constexpr static int32_t kNumStage3PredictionPoints() {return 16;}
    constexpr static int32_t kNumStage3ControlPoints() {return 20;}
    constexpr static int32_t kNumInitPredictionPoints() {return 16;}
    constexpr static int32_t kNumDataPerElem() {return integral_pow<kDimTwo>(kPPDSix);}
    constexpr static int32_t kNumMaxControlPoints() {return 20;}

    constexpr static std::array<int32_t, kNumStage1PredictionPoints()> GetStage1PredictionValuesMask()
    {
        return std::array<int32_t, kNumStage1PredictionPoints()>{0, 35};
    }
    constexpr static std::array<int32_t, kNumStage1ControlPoints()> GetStage1ControlValuesMask()
    {
        return std::array<int32_t, kNumStage1ControlPoints()>{0, 35};
    }

    constexpr static std::array<int32_t, kNumStage2PredictionPoints()> GetStage2PredictionValuesMask()
    {
        return std::array<int32_t, kNumStage2PredictionPoints()>{5, 30};
    }
    constexpr static std::array<int32_t, kNumStage2ControlPoints()> GetStage2ControlValuesMask()
    {
        return std::array<int32_t, kNumStage2ControlPoints()>{0, 5, 30, 35};
    }

    constexpr static std::array<int32_t, kNumStage3PredictionPoints()> GetStage3PredictionValuesMask()
    {
        return std::array<int32_t, kNumStage3PredictionPoints()>{2, 3, 7, 10, 12, 14, 15, 17, 18, 20, 21, 23, 25, 28, 32, 33};
    }
    constexpr static std::array<int32_t, kNumStage3ControlPoints()> GetStage3ControlValuesMask()
    {
        return std::array<int32_t, kNumStage3ControlPoints()>{0, 2, 3, 5, 7, 10, 12, 14, 15, 17, 18, 20, 21, 23, 25, 28, 30, 32, 33, 35};
    }

    constexpr static std::array<int32_t, kNumInitPredictionPoints()> GetInitPredictionValuesMask()
    {
        return std::array<int32_t, kNumInitPredictionPoints()>{1, 4, 6, 8, 9, 11, 13, 16, 19, 22, 24, 26, 27, 29, 31, 34};
    }

    RefinementIntraElementData(const std::span<T> avg_data_, cmc::bits::StreamDecoder<SymbolType>& stream_decoder_)
    : avg_data(avg_data_), stream_decoder{stream_decoder_}
    {

        decompressed_data.reserve(avg_data.size() * this->kNumDataPerElem());
    }

    const std::span<T> avg_data;
    cmc::bits::StreamDecoder<SymbolType>& stream_decoder;
    std::vector<T> decompressed_data;;
};

template<ArithmeticType T, int32_t DIM, int32_t N>
void
SkipToNextCompressedElement(cmc::bits::StreamDecoder<SymbolType>& stream_decoder)
requires (DIM == 2 && N == 6)
{
    /* Skip the first stage */
    {
        constexpr int kNumStage1Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage1PredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check first entropy symbol for "ProcessEnd", elements are coded contiguously and there cannot be a partition bound wihtin an element */
            if (pred_idx == 0 && symbol == kProcessEndSymbol) [[unlikely]]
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
                /* In that case, we need to skip the the full unpredictable value */
                stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);

            }
        }
    }

    /* Skip the second stage */
    {
        constexpr int kNumStage2Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage2PredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            const SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* In that case, we need to skip the the full unpredictable value */
                stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);
            }
        }
    }

    /* Predict the third stage */
    {
        constexpr int kNumStage3Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage3PredictionPoints();
        constexpr std::array<int32_t, RefinementIntraElementData<T, DIM, N>::kNumStage3PredictionPoints()> stage3_prediction_idx = RefinementIntraElementData<T, DIM, N>::GetStage3PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            const SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* In that case, we need to skip the the full unpredictable value */
                stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);
            }
        }
    }

    /* Predict the remaining initial values */
    {
        constexpr int kNumInitPredictions = RefinementIntraElementData<T, DIM, N>::kNumInitPredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumInitPredictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            const SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* In that case, we need to skip the the full unpredictable value */
                stream_decoder.SkipNextBits(sizeof(T) * cmc::bits::kCharBit);
            }
        }
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline T
DeQuantizePrediction(const T prediction, const SymbolType entropy_symbol, const float permitted_abs_error)
requires (DIM == 2 && N == 6)
{
    cmc_assert(entropy_symbol != cmc::par::lossy::multi_res::kFlagUnpredictable);

    /* Get the quantization bin */
    const auto [was_prediction_greater, quant_bin] = GetQuantizationBinFromEntropySymbol(entropy_symbol);

    return prediction + (was_prediction_greater ? -2.0 : +2.0) * permitted_abs_error * quant_bin;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::array<T, RefinementIntraElementData<T, DIM, N>::kNumDataPerElem()>
PerformElementDecoding(cmc::bits::StreamDecoder<SymbolType>& stream_decoder, const T avg_elem_data, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
requires (DIM == 2 && N == 6)
{
    /* Process-End Symbols cannot occur within the element, since all intra-elem values were local */

    /* Allocate the decompressed data for the element */
    std::array<T, RefinementIntraElementData<T, DIM, N>::kNumDataPerElem()> decompressed_values{};

    /* Create the prediction control values */
    std::vector<cmc::util::idw::PointData<T, DIM>> prediction_control_values;
    prediction_control_values.reserve(RefinementIntraElementData<T, DIM, N>::kNumMaxControlPoints());

    /* Predict the first stage with the average */
    {
        constexpr int kNumStage1Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage1PredictionPoints();
        constexpr std::array<int32_t, RefinementIntraElementData<T, DIM, N>::kNumStage1PredictionPoints()> stage1_prediction_idx =  RefinementIntraElementData<T, DIM, N>::GetStage1PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check first entropy symbol for "ProcessEnd", elements are coded contiguously and there cannot be a partition bound wihtin an element */
            if (pred_idx == 0 && symbol == kProcessEndSymbol) [[unlikely]]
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
                decompressed_values[stage1_prediction_idx[pred_idx]] = unpredicted_value;

            } else
            {
                /* Apply the de-quantization */
                const T decompressed_val = DeQuantizePrediction<T, DIM, N>(avg_elem_data, symbol, permitted_abs_error);

                /* Store the de-quantized/decompressed value */
                decompressed_values[stage1_prediction_idx[pred_idx]] = decompressed_val;
            }
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage1_prediction_idx[pred_idx]], reference_coordinates[stage1_prediction_idx[pred_idx]]);
        }
    }

    /* Predict the second stage */
    {
        constexpr int kNumStage2Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage2PredictionPoints();
        constexpr std::array<int32_t, RefinementIntraElementData<T, DIM, N>::kNumStage2PredictionPoints()> stage2_prediction_idx = RefinementIntraElementData<T, DIM, N>::GetStage2PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* Get the unpredicted value from the stream */
                const T unpredicted_value = cmc::par::lossy::multi_res::idw::trixi::GetUnpredictableValue<T>(stream_decoder);

                /* We store the unpredicted value */
                decompressed_values[stage2_prediction_idx[pred_idx]] = unpredicted_value;
            } else
            {
                /* Perform the prediction */
                const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[stage2_prediction_idx[pred_idx]]);

                /* Apply the de-quantization */
                const T decompressed_val = DeQuantizePrediction<T, DIM, N>(prediction, symbol, permitted_abs_error);

                /* Store the de-quantized/decompressed value */
                decompressed_values[stage2_prediction_idx[pred_idx]] = decompressed_val;
            }
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage2_prediction_idx[pred_idx]], reference_coordinates[stage2_prediction_idx[pred_idx]]);
        }
    }


    /* Predict the third stage */
    {
        constexpr int kNumStage3Predictions = RefinementIntraElementData<T, DIM, N>::kNumStage3PredictionPoints();
        constexpr std::array<int32_t, RefinementIntraElementData<T, DIM, N>::kNumStage3PredictionPoints()> stage3_prediction_idx = RefinementIntraElementData<T, DIM, N>::GetStage3PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* Get the unpredicted value from the stream */
                const T unpredicted_value = cmc::par::lossy::multi_res::idw::trixi::GetUnpredictableValue<T>(stream_decoder);

                /* We store the unpredicted value */
                decompressed_values[stage3_prediction_idx[pred_idx]] = unpredicted_value;
            } else
            {
                /* Perform the prediction */
                const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[stage3_prediction_idx[pred_idx]]);

                /* Apply the de-quantization */
                const T decompressed_val = DeQuantizePrediction<T, DIM, N>(prediction, symbol, permitted_abs_error);

                /* Store the de-quantized/decompressed value */
                decompressed_values[stage3_prediction_idx[pred_idx]] = decompressed_val;
            }
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage3_prediction_idx[pred_idx]], reference_coordinates[stage3_prediction_idx[pred_idx]]);
        }
    }

    /* Predict the remaining initial values */
    {
        constexpr int kNumInitPredictions = RefinementIntraElementData<T, DIM, N>::kNumInitPredictionPoints();
        constexpr std::array<int32_t, RefinementIntraElementData<T, DIM, N>::kNumInitPredictionPoints()> init_prediction_idx = RefinementIntraElementData<T, DIM, N>::GetInitPredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumInitPredictions; ++pred_idx)
        {
            /* Get the entropy symbol */
            SymbolType symbol = stream_decoder.DecodeNextEntropySymbol();

            /* Check, if the value was un-predictable */
            if (symbol == kFlagUnpredictable) [[unlikely]]
            {
                /* Get the unpredicted value from the stream */
                const T unpredicted_value = cmc::par::lossy::multi_res::idw::trixi::GetUnpredictableValue<T>(stream_decoder);

                /* We store the unpredicted value */
                decompressed_values[init_prediction_idx[pred_idx]] = unpredicted_value;
            } else
            {
                /* Perform the prediction */
                const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[init_prediction_idx[pred_idx]]);

                /* Apply the de-quantization */
                const T decompressed_val = DeQuantizePrediction<T, DIM, N>(prediction, symbol, permitted_abs_error);

                /* Store the de-quantized/decompressed value */
                decompressed_values[init_prediction_idx[pred_idx]] = decompressed_val;
            }
        }
    }

    return decompressed_values;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
DecompressionVariableMultiData<T, DIM, N>::DecodeIntraElementSteps()
requires (DIM == 2 && N == 6)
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

    std::vector<T> decompressed_data;
    decompressed_data.reserve(num_local_elems * RefinementIntraElementData<T, DIM, N>::kNumDataPerElem());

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

            /* Get the current value (single value per element) */
            const T avg_value = this->data_[elem_offset];
            
            /* Perform the element-wise intra decompression */
            const std::array<T, RefinementIntraElementData<T, DIM, N>::kNumDataPerElem()> elem_data = PerformElementDecoding<T, DIM, N>(this->stream_decoder_, avg_value, permitted_abs_error, this->reference_coordinates_);

            /* Copy the data to the fine value output */
            std::copy_n(elem_data.begin(), RefinementIntraElementData<T, DIM, N>::kNumDataPerElem(), std::back_inserter(decompressed_data));

            /* Update the offsets */
            ++elem_offset;
        }
    }
    
    /* Store the output data */
    this->data_ = std::move(decompressed_data);

    /* CLose this levels data window */
    this->CloseSharedLevelDataWindow();

    /* Update the decompression count */
    ++(this->decompression_step_idx_);
    cmc_debug_msg("The intra element decompression step ", num_mesh_compression_levels + intra_lvl, " has been completed.");
}

}
