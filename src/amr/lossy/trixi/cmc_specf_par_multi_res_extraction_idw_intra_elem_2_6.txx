namespace cmc::par::lossy::multi_res::idw::trixi
{
/** Intra-Element-Specification for Dimensionality: 2 and Points Per Dimension: 6 **/
constexpr int32_t kPPDSix = 6;

/**** Sepcialized Implementations ****/
#if 0
/* Specialization for DIM=2 and PointsPerDim=6 */
template<ArithmeticType T>
struct IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>
{
    /* In 2D with six points per dim, we have in total 36 DOFs per element.
     * The prediciton follows in three stages.
     * We start from a single value and  predict four new control values (=DOFs).
     * The prediciton of 16 additional control values is performed.
     * Therefore, within the last stage, we utilize 20 control values to predict
     * the remaining 16 DOFs.
      */
    constexpr static int32_t kNumStage1PredictionPoints() {return 4;}
    constexpr static int32_t kNumStage1ControlPoints() {return 4;}
    constexpr static int32_t kNumStage2PredictionPoints() {return 16;}
    constexpr static int32_t kNumStage2ControlPoints() {return 20;}
    constexpr static int32_t kNumInitPredictionPoints() {return 16;}
    constexpr static int32_t kNumDataPerElem() {return integral_pow<kDimTwo>(kPPDSix);}

    constexpr static std::array<T, kNumStage1ControlPoints()> GetStage1ControlValuesMask() const
    {
        return std::array<T, kNumStage1ControlPoints()>{0, 5, 30, 35};
    }
    constexpr static std::array<T, kNumStage1PredictionPoints()> GetStage1PredictionValuesMask() const
    {
        return std::array<T, kNumStage1PredictionPoints()>{0, 5, 30, 35};
    }
    constexpr static std::array<T, kNumStage2ControlPoints()> GetStage2ControlValuesMask() const
    {
        return std::array<T, kNumStage2ControlPoints()>{0, 2, 3, 5, 7, 10, 12, 14, 15, 17, 18, 20, 21, 23, 25, 28, 30, 32, 33, 35};
    }
    constexpr static std::array<T, kNumStage2PredictionPoints()> GetStage2PredictionValuesMask() const
    {
        return std::array<T, kNumStage2PredictionPoints()>{2, 3, 7, 10, 12, 14, 15, 17, 18, 20, 21, 23, 25, 28, 32, 33};
    }

    constexpr static std::array<T, kNumStage2ControlPoints()> GetInitPredictionValuesMask() const
    {
        return std::array<T, kNumInitPredictionPoints()>{1, 4, 6, 8, 9, 11, 13, 16, 19, 22, 24, 26, 27, 29, 31, 34};
    }

    std::array<SymbolType, kNumStage1PredictionPoints()> stage1_prediction_quantization_bins{};
    std::array<SymbolType, kNumStage2PredictionPoints()> stage2_prediction_quantization_bins{};
    std::array<SymbolType, kNumInitPredictionPoints()> init_prediction_quantization_bins{};
    std::vector<T> unpredictable_values{};
};
#endif
/* Specialization for DIM=2 and PointsPerDim=6 */
template<ArithmeticType T>
struct IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>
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

    std::array<SymbolType, kNumStage1PredictionPoints()> stage1_prediction_quantization_bins{};
    std::array<SymbolType, kNumStage2PredictionPoints()> stage2_prediction_quantization_bins{};
    std::array<SymbolType, kNumStage3PredictionPoints()> stage3_prediction_quantization_bins{};
    std::array<SymbolType, kNumInitPredictionPoints()> init_prediction_quantization_bins{};
};

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>>
ExchangeIntraElementEntropySymbols(const std::vector<IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>>& intra_elem_encodings, const MPI_Comm comm)
requires (DIM == 2 && N == 6)
{
    /* Get the number of all possible entropy symbols */
    constexpr int num_entropy_symbols = GetNumEntropySymbols();

    /* Get the number of quantiozations bins per stage*/
    constexpr int kNumQuantBinsStage1 = IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage1PredictionPoints();
    constexpr int kNumQuantBinsStage2 = IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage2PredictionPoints();
    constexpr int kNumQuantBinsStage3 = IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage3PredictionPoints();
    constexpr int kNumInitQuantBins = IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumInitPredictionPoints();

    /* Set the array and zero initialize the frequencies */
    std::array<uint64_t, num_entropy_symbols> entropy_symbol_frequencies{};

    /* Iterate through all entropy codes and accumulate their frequencies */
    for (size_t elem_idx{0}; elem_idx < intra_elem_encodings.size(); ++elem_idx)
    {
        /* Iterate first over the Stage1 control points */
        for (int cidx{0}; cidx < kNumQuantBinsStage1; ++cidx)
        {
            /* Convert the symbol to the corresponding array index */
            const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].stage1_prediction_quantization_bins[cidx]);
            /* Update the frequency */
            ++entropy_symbol_frequencies[array_idx];
        }

        /* Iterate second over the Stage2 control points */
        for (int cidx{0}; cidx < kNumQuantBinsStage2; ++cidx)
        {
            /* Convert the symbol to the corresponding array index */
            const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].stage2_prediction_quantization_bins[cidx]);
            /* Update the frequency */
            ++entropy_symbol_frequencies[array_idx];
        }

        /* Iterate second over the Stage2 control points */
        for (int cidx{0}; cidx < kNumQuantBinsStage3; ++cidx)
        {
            /* Convert the symbol to the corresponding array index */
            const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].stage3_prediction_quantization_bins[cidx]);
            /* Update the frequency */
            ++entropy_symbol_frequencies[array_idx];
        }
        
        /* Iterate afterwards over the init data prediction points */
        for (int iidx{0}; iidx < kNumInitQuantBins; ++iidx)
        {
            /* Convert the symbol to the corresponding array index */
            const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].init_prediction_quantization_bins[iidx]);
            /* Update the frequency */
            ++entropy_symbol_frequencies[array_idx];
        }
    }

    /* Add the process end symbol */
    AddProcessEndSymbol(entropy_symbol_frequencies, 1);

    /* After all entropy symbol frequencies have been collected, we exchange them */
    std::array<uint64_t, num_entropy_symbols> exchanged_entropy_symbol_frequencies{};

    /* Exchange the frequencies */
    const int rv_allreduce = MPI_Allreduce(entropy_symbol_frequencies.data(), exchanged_entropy_symbol_frequencies.data(), num_entropy_symbols, MPI_UINT64_T, MPI_SUM, comm);
    MPICheckError(rv_allreduce);

    /* Replicate the global entropy frequencies locally */
    std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>> global_symbol_frequencies;
    global_symbol_frequencies.reserve(num_entropy_symbols);

    for (int idx{0}; idx < num_entropy_symbols; ++idx)
    {
        /* Convert the index back to the entropy symbol */
        const SymbolType entropy_symbol = MapArrayIndexToEntropySymbol<T>(idx);

        /* Store the symbol with the global frequency */
        global_symbol_frequencies.emplace_back(entropy_symbol, exchanged_entropy_symbol_frequencies[idx]);
    }

    return global_symbol_frequencies;
}


template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<T>
CompressionVariableMultiData<T, DIM, N>::CollectIntraElementPredictionPyramid(const int num_local_mesh_elems)
requires ((DIM == 2) && (N == 6))
{
    static_assert(N > 1);

    /* In case more than a single value is given on each element, the local data need to match all local DOFs */
    [[maybe_unused]] const size_t num_local_data = num_local_mesh_elems * cmc::par::lossy::multi_res::idw::trixi::IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumDataPerElem();
    cmc_assert(static_cast<int64_t>(this->init_data_.size()) == num_local_data);

    /* Store the offsets of the mesh (this is needed in order to perform the prediction later on correctly) */
    const SizeType mesh_offset = static_cast<SizeType>(t8_forest_get_first_local_leaf_element_id(this->mesh_.GetMesh()));
    this->level_partition_offset_.push_back(mesh_offset);

    std::vector<T> avg_elem_data;
    avg_elem_data.reserve(num_local_mesh_elems);

    int elem_data_offset{0};

    /* Iterate over all elements*/
    for (int elem_id{0}; elem_id < num_local_mesh_elems; ++elem_id)
    {
        /* Craete a view onto the current element */
        const std::span<T> elem_data(&(this->init_data_[elem_data_offset]), IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumDataPerElem());

        /* Get the mask for the stage 1 prediction points */
        constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage2ControlPoints()> mask = IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::GetStage2ControlValuesMask();
        
        /* Get the initial DOFs at those positions */
        std::array<int32_t, IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage2ControlPoints()> values{};
        for (int idx{0}; idx < IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage2ControlPoints(); ++idx)
        {
            values[idx] = elem_data[mask[idx]];
        }

        /* Extract the single value per element */
        const T single_val = std::reduce(values.begin(), values.end(), static_cast<T>(0)) / static_cast<T>(IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumStage2ControlPoints());
        avg_elem_data.push_back(single_val);

        /* Update the offset to the next element */
        elem_data_offset += IntraElemSpecfEncodingData<T, kDimTwo, kPPDSix>::kNumDataPerElem();
    }

    return avg_elem_data;
}

template<ArithmeticType T>
inline std::pair<T, SymbolType>
ProcessPrediction_2_4(const T prediction, const T init_value, const float permitted_abs_error)
{
    cmc_assert(pred_idx >= M);

    /* Compute the abslute residual */
    const T residual = GetAbsResidual<T>(prediction, init_value);

    /* Determine whether the prediction is in line with the permitted error */
    if (residual <= permitted_abs_error) [[unlikely]]
    {
        /* Return the prediction with lies within the error-bound */
        return std::make_pair(prediction, kPredictionWithinBound);
    } else if (residual <= kResidualMaxDeviationFactor * permitted_abs_error) [[likely]]
    {
        /* If the residual is within the permitted error interval such that the error can be met by quantization */
        const SymbolType bin = static_cast<SymbolType>(std::floor(residual / (2.0 * permitted_abs_error) + 0.5));

        /* Check in which direction the quantization goes */
        const bool is_prediction_greater = (prediction >= init_value);

        /* Create the entropy symbol from the information above */
        const SymbolType entropy_symbol = CreateEntropySymbolFromQuantizationBin(bin, is_prediction_greater); 

        /* De-Quantize the value */
        const T decompressed_value = prediction + (is_prediction_greater ? -2.0 : +2.0) * permitted_abs_error * bin;

        /* Return the de-quantized value */
        return std::make_pair(decompressed_value, entropy_symbol);
    } else
    {
        /* We flag the value as unpredictable */
        return std::make_pair(init_value, kFlagUnpredictable);
    }
}


template<ArithmeticType T, int32_t DIM, int32_t N>
IntraElemSpecfEncodingData<T, DIM, N>
ComputeIntraElementEncoding(const T single_val, const std::span<const T>& init_data, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
requires (DIM == 2 && N == 6)
{
    cmc_assert(kNumIntraElemControlValues<DIM> == control_values.size());

    /* Allocate memory for the intra element compression computations */
    IntraElemSpecfEncodingData<T, DIM, N> intra_elem_coding;

    /* Set up an array to collect the decompressed control values */
    std::array<T, IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem()> decompressed_values;
    std::copy_n(init_data.begin(), IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem(), decompressed_values.begin());

    /* Create the prediction control values */
    std::vector<cmc::util::idw::PointData<T, DIM>> prediction_control_values;
    prediction_control_values.reserve(IntraElemSpecfEncodingData<T, DIM, N>::kNumMaxControlPoints());

    /* Predict the first stage with the average */
    {
        constexpr int kNumStage1Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage1PredictionPoints();
        constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage1PredictionPoints()> stage1_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage1PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            /* Compute the quantization bin and the de-quantized value which will utilized in the reconstruction */
            const auto [decompressed_value, entropy_symbol] = ProcessPrediction_2_4<T>(single_val, decompressed_values[stage1_prediction_idx[pred_idx]], permitted_abs_error);

            /* Store the decompressed value */
            decompressed_values[stage1_prediction_idx[pred_idx]] = decompressed_value;

            /* Store the entropy symbol */
            intra_elem_coding.stage1_prediction_quantization_bins[pred_idx] = entropy_symbol;
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage1_prediction_idx[pred_idx]], reference_coordinates[stage1_prediction_idx[pred_idx]]);
        }
    }

    /* Predict the second stage */
    {
        constexpr int kNumStage2Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage2PredictionPoints();
        constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage2PredictionPoints()> stage2_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage2PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            /* Perform the prediction */
            const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[stage2_prediction_idx[pred_idx]]);

            /* Compute the quantization bin and the de-quantized value which will utilized in the reconstruction */
            const auto [decompressed_value, entropy_symbol] = ProcessPrediction_2_4<T>(prediction, decompressed_values[stage2_prediction_idx[pred_idx]], permitted_abs_error);

            /* Store the decompressed value */
            decompressed_values[stage2_prediction_idx[pred_idx]] = decompressed_value;

            /* Store the entropy symbol */
            intra_elem_coding.stage2_prediction_quantization_bins[pred_idx] = entropy_symbol;
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage2_prediction_idx[pred_idx]], reference_coordinates[stage2_prediction_idx[pred_idx]]);
        }
    }


    /* Predict the third stage */
    {
        constexpr int kNumStage3Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage3PredictionPoints();
        constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage3PredictionPoints()> stage3_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage3PredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            /* Perform the prediction */
            const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[stage3_prediction_idx[pred_idx]]);

            /* Compute the quantization bin and the de-quantized value which will utilized in the reconstruction */
            const auto [decompressed_value, entropy_symbol] = ProcessPrediction_2_4<T>(prediction, decompressed_values[stage3_prediction_idx[pred_idx]], permitted_abs_error);

            /* Store the decompressed value */
            decompressed_values[stage3_prediction_idx[pred_idx]] = decompressed_value;

            /* Store the entropy symbol */
            intra_elem_coding.stage3_prediction_quantization_bins[pred_idx] = entropy_symbol;
        }

        /* Add the new control points */
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            prediction_control_values.emplace_back(decompressed_values[stage3_prediction_idx[pred_idx]], reference_coordinates[stage3_prediction_idx[pred_idx]]);
        }
    }

    /* Predict the remaining initial values */
    {
        constexpr int kNumInitPredictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumInitPredictionPoints();
        constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumInitPredictionPoints()> init_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetInitPredictionValuesMask();
        for (int pred_idx{0}; pred_idx < kNumInitPredictions; ++pred_idx)
        {
            /* Perform the prediction */
            const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[init_prediction_idx[pred_idx]]);

            /* Compute the quantization bin and the de-quantized value which will utilized in the reconstruction */
            const auto [decompressed_value, entropy_symbol] = ProcessPrediction_2_4<T>(prediction, decompressed_values[init_prediction_idx[pred_idx]], permitted_abs_error);

            /* Store the decompressed value */
            decompressed_values[init_prediction_idx[pred_idx]] = decompressed_value;

            /* Store the entropy symbol */
            intra_elem_coding.init_prediction_quantization_bins[pred_idx] = entropy_symbol;
        }
    }

    return intra_elem_coding;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
template<vector_iterator Iter>
void
CompressionVariableMultiData<T, DIM, N>::PerformIntraElementCompression(std::vector<T>& elem_avg_data, [[maybe_unused]] Iter intra_elem_data_lvl, const SizeType partition_bound)
requires (DIM == 2 && N == 6)
{
    using TVector = std::iter_value_t<Iter>;

    /* We access the data directly via the initial data span and do not use any intra_elem_lvl_iterator,
     * since the data_pyramid_ has not been extended in this specification */

    /* Get the current mesh with one value per element */
    t8_forest_t mesh = this->mesh_.GetMesh();

    /* Get the number of current mesh elements */
    const t8_locidx_t current_local_elems = t8_forest_get_local_num_leaf_elements(mesh);

    cmc_assert(current_local_elems == static_cast<t8_locidx_t>(elem_avg_data.size()));

    /* Create an sc_array_t wrapper of the variable's local element data */
    sc_array_t* in_data = sc_array_new_data (static_cast<void*>(elem_avg_data.data()), sizeof(T), current_local_elems);

    /* Keep the not-partitioned forest */
    t8_forest_ref(mesh);

    t8_forest_t init_mesh;
    t8_forest_init (&init_mesh);

    /* Set the forest for partitioning */
    t8_forest_set_partition (init_mesh, mesh, 0);

    /* Set the partition bound explicitly */
    t8_forest_set_partition_offset (init_mesh, static_cast<t8_gloidx_t>(partition_bound));

    /* Commit the forest, this step will perform the partitioning and ghost layer creation. */
    t8_forest_commit (init_mesh);
    
    /* Get the number of local elements after partitioning */
    const t8_locidx_t num_local_elements = t8_forest_get_local_num_leaf_elements(init_mesh);

    /* Allocate an output vector for the partitioned data */
    std::vector<T> partitioned_data(num_local_elements);

    /* Create a wrapper for the freshly allocated partitioned data */
    sc_array_t* out_data = sc_array_new_data (static_cast<void*>(partitioned_data.data()), sizeof(T), num_local_elements);

    /* Partition the variables local element data */
    t8_forest_partition_data(mesh, init_mesh, in_data, out_data);

    /* Destroy the array wrappers */
    sc_array_destroy(in_data);
    sc_array_destroy(out_data);

    /* Free the former forest */
    t8_forest_unref(&mesh);

    int elem_offset{0};
    int init_value_offset{0};

    this->intra_elem_encodings_ = std::vector<IntraElemSpecfEncodingData<T, DIM, N>>();
    this->intra_elem_encodings_.reserve(num_local_elements);

    /* Get the forest's scheme */
    const t8_scheme_c* scheme = t8_forest_get_scheme(init_mesh);

    /* Get the number of local trees in the mesh */
    const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(init_mesh);

    /* Iterate over all elements in all trees */
    for (int tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
    {
        /* Get the class of the tree */
        const t8_eclass_t tree_class = t8_forest_get_tree_class (init_mesh, tree_idx);

        /* Get the number of elements in the tree */
        const t8_locidx_t  num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (init_mesh, tree_idx);

        /* Get the global tree id */
        const int global_tree_id = t8_forest_global_tree_id (init_mesh, tree_idx);

        /* Iterate over all tree-local elements and encode them */
        for (int elem_idx = 0; elem_idx < num_elements_in_tree; ++elem_idx)
        {
            /* Get the current element */
            const t8_element_t* element = t8_forest_get_leaf_element_in_tree (init_mesh, tree_idx, elem_idx);

            /* Get the permmitted absolute error for this element */
            const float permitted_abs_error = this->error_mesh_->GetPermittedAbsError(scheme, global_tree_id, tree_class, element);

            /* Get the element's corresponding data */
            const T avg_val = partitioned_data[elem_offset];

            /* Create the span onto the initial data of this element */
            const std::span<const T> init_values(this->init_data_.data() + init_value_offset, IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem());

            /* Compute the encoding data */
            this->intra_elem_encodings_.emplace_back(ComputeIntraElementEncoding<T, DIM, N>(avg_val, init_values, permitted_abs_error, this->reference_coordinates_));

            /* Update the offsets */
            ++elem_offset;
            init_value_offset += IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem();
        }
    }

    /* Store the final mesh after compression */
    this->mesh_.SetMesh(init_mesh);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<uint64_t>
CompressionVariableMultiData<T, DIM, N>::EncodeIntraElemData(cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& intra_elem_entropy_coder)
requires (DIM == 2 && N == 6)
{
    /* Get the prediction indices from the different stages */
    constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage1PredictionPoints()> stage1_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage1PredictionValuesMask();
    constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage2PredictionPoints()> stage2_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage2PredictionValuesMask();
    constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumStage3PredictionPoints()> stage3_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetStage3PredictionValuesMask();
    constexpr std::array<int32_t, IntraElemSpecfEncodingData<T, DIM, N>::kNumInitPredictionPoints()> init_prediction_idx = IntraElemSpecfEncodingData<T, DIM, N>::GetInitPredictionValuesMask();

    /* Create a reference on the intra element data for the ease of notation */
    const std::vector<IntraElemSpecfEncodingData<T, DIM, N>>& intra_elem_codings = this->intra_elem_encodings_;

    /* Allocate an encoding vector (allocate loosely one byte per value) */
    cmc::bits::vector intra_elem_data;
    intra_elem_data.Reserve(intra_elem_codings.size() * IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem() * cmc::bits::kCharBit);

    int64_t data_elem_accessor{0};

    /* Iterate over the intra element encodings and serialize them */
    for (size_t elem_idx{0}; elem_idx < intra_elem_codings.size(); ++elem_idx)
    {
        /** We encode the predictions and corrections in the order induced by the stages of the intra-element compression **/

        /* Encode the first stage */
        constexpr int kNumStage1Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage1PredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumStage1Predictions; ++pred_idx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].stage1_prediction_quantization_bins[pred_idx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].stage1_prediction_quantization_bins[pred_idx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Compute the offset of the unpredictable value in the initial data */
                const int64_t unpredictable_data_accessor = data_elem_accessor + stage1_prediction_idx[pred_idx];

                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(this->init_data_[unpredictable_data_accessor]), 0, 0);
            }
        }

        /* Encode the second stage */
        constexpr int kNumStage2Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage2PredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumStage2Predictions; ++pred_idx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].stage2_prediction_quantization_bins[pred_idx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].stage2_prediction_quantization_bins[pred_idx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Compute the offset of the unpredictable value in the initial data */
                const int64_t unpredictable_data_accessor = data_elem_accessor + stage2_prediction_idx[pred_idx];

                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(this->init_data_[unpredictable_data_accessor]), 0, 0);
            }
        }

        /* Encode the third stage */
        constexpr int kNumStage3Predictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumStage3PredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumStage3Predictions; ++pred_idx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].stage3_prediction_quantization_bins[pred_idx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].stage3_prediction_quantization_bins[pred_idx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Compute the offset of the unpredictable value in the initial data */
                const int64_t unpredictable_data_accessor = data_elem_accessor + stage3_prediction_idx[pred_idx];

                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(this->init_data_[unpredictable_data_accessor]), 0, 0);
            }
        }

        /* Encode the remaining initial values */
        constexpr int kNumInitPredictions = IntraElemSpecfEncodingData<T, DIM, N>::kNumInitPredictionPoints();
        for (int pred_idx{0}; pred_idx < kNumInitPredictions; ++pred_idx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].init_prediction_quantization_bins[pred_idx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].init_prediction_quantization_bins[pred_idx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Compute the offset of the unpredictable value in the initial data */
                const int64_t unpredictable_data_accessor = data_elem_accessor + init_prediction_idx[pred_idx];

                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(this->init_data_[unpredictable_data_accessor]), 0, 0);
            }
        }

        /* Update the offset */
        data_elem_accessor += IntraElemSpecfEncodingData<T, DIM, N>::kNumDataPerElem();
    }

    /* At the end of the local encoding of the level, we append the process-end symbol */
    const cmc::entropy_coding::huffman::HuffmanCode process_lvl_end_code = intra_elem_entropy_coder.EncodeSymbol(kProcessEndSymbol);

    /* Serialize the encoded process end symbol */
    intra_elem_data.AppendBits(process_lvl_end_code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - process_lvl_end_code.code_length), 0);

    return intra_elem_data.GetSerializedByteStreamBE();
}

/**** End Of Sepcialized Implementations ****/

}
