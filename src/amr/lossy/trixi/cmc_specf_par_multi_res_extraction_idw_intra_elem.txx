namespace cmc::par::lossy::multi_res::idw::trixi
{

constexpr int32_t kDimTwo = 2;
constexpr int32_t kDimThree = 3;

/**** General Implementations ****/

/* Generic struct */
template<ArithmeticType T, int32_t DIM, int32_t N>
struct IntraElemSpecfEncodingData
{
    std::array<SymbolType, kNumIntraElemControlValues<DIM>> control_quantization_bins{};
    std::array<SymbolType, kNumInitDataPredictions<DIM, N>> init_quantization_bins{};
    std::vector<T> unpredictable_values{};
};

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>>
ExchangeIntraElementEntropySymbols([[maybe_unused]] const std::vector<IntraElemSpecfEncodingData<T, DIM, N>>& intra_elem_encodings, [[maybe_unused]] const MPI_Comm comm)
{
    if constexpr (N > 1)
    {
        /* Get the number of all possible entropy symbols */
        constexpr int num_entropy_symbols = GetNumEntropySymbols();

        /* Set the array and zero intialiaze the frequencies */
        std::array<uint64_t, num_entropy_symbols> entropy_symbol_frequencies{};

        constexpr int kNumControlPoints = kNumIntraElemControlValues<DIM>;
        constexpr int kNumInitPredictionPoints = kNumInitDataPredictions<DIM, N>;

        /* Iterate through all entropy codes and accumulate their frequencies */
        for (size_t elem_idx{0}; elem_idx < intra_elem_encodings.size(); ++elem_idx)
        {
            /* Iterate first over the control points */
            for (int cidx{0}; cidx < kNumControlPoints; ++cidx)
            {
                /* Convert the symbol to the corresponding array index */
                const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].control_quantization_bins[cidx]);
                /* Update the frequency */
                ++entropy_symbol_frequencies[array_idx];
            }

            /* Iterate afterwards over the init data prediction points */
            for (int iidx{0}; iidx < kNumInitPredictionPoints; ++iidx)
            {
                /* Convert the symbol to the corresponding array index */
                const int array_idx = MapEntropySymbolToArrayIndex<T>(intra_elem_encodings[elem_idx].init_quantization_bins[iidx]);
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
    } else
    {
        /* In case there is no intra-element compression, we return an empty vector */
        return std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>>();
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline std::vector<T>
CompressionVariableMultiData<T, DIM, N>::CollectIntraElementPredictionPyramid(const int num_local_mesh_elems)
{
    static_assert(N > 1);

    /* In case more than a single value is given on each element */
    cmc_assert(static_cast<int64_t>(this->init_data_.size()) == num_local_mesh_elems * integral_pow<DIM>(N));

    /* Store the initial data in the data pyramid */
    std::vector<T> initial_data;
    initial_data.reserve(this->init_data_.size());
    std::copy_n(this->init_data_.begin(), this->init_data_.size(), std::back_inserter(initial_data));
    this->data_pyramid_.push_back(std::move(initial_data));

    /* Only for N > 2, there is an additional prediction step for the intra element coding */
    if constexpr (N > 2)
    {
        /* In the next step, we store the prediction coefficients in the pyramid */
        constexpr int num_control_points = GetNumIntraElemControlValues<DIM>();

        std::vector<T> first_lvl_data;
        first_lvl_data.reserve(num_local_mesh_elems * num_control_points);

        /* Get the array indices to extract the control values */
        constexpr std::array<int, kNumIntraElemControlValues<DIM>> control_indices = GetControlValueIndices<DIM, N>();

        int32_t data_offset{0};

        for (int elem_idx{0}; elem_idx < num_local_mesh_elems; ++elem_idx)
        {
            /* Add the control values from this element to the prediction data */
            for (int idx{0}; idx < kNumIntraElemControlValues<DIM>; ++idx)
            {
                first_lvl_data.push_back(this->init_data_[data_offset + control_indices[idx]]);
            }

            /* Get the offset to the next element */
            data_offset += integral_pow<DIM>(N);
        }

        /* Store the data in the prediction pyramid */
        this->data_pyramid_.push_back(std::move(first_lvl_data));
    }

    constexpr int num_control_points = GetNumIntraElemControlValues<DIM>();
    
    int32_t data_offset{0};

    /* Emplace the single-data-per-element-vector to the data pyramid */
    std::vector<T> avg_elem_data;
    std::vector<T>& second_lvl_data = avg_elem_data;
    second_lvl_data.reserve(num_local_mesh_elems);

    /* Get a reference to the previous element values */
    const std::vector<T>& first_lvl_vals = *(std::prev(this->data_pyramid_.end()));

    /* Extract a single value per element */
    for (int elem_idx{0}; elem_idx < num_local_mesh_elems; ++elem_idx)
    {
        /* Compute the element's mean value */
        const T mean_value = static_cast<T>(
            static_cast<double>(std::reduce(first_lvl_vals.data() + data_offset, first_lvl_vals.data() + data_offset + num_control_points)) / static_cast<double>(num_control_points)
        );

        /* Store the mean value in the data pyramid */
        second_lvl_data.push_back(mean_value);

        /* Move the offset to the next element's control values */
        data_offset += num_control_points;
    }

    /* Store the offsets of the mesh (this is needed in order to perform the prediction later on correctly) */
    const SizeType mesh_offset = static_cast<SizeType>(t8_forest_get_first_local_leaf_element_id(this->mesh_.GetMesh()));
    this->level_partition_offset_.push_back(mesh_offset);

    return avg_elem_data;
}


template<ArithmeticType T, int32_t DIM, int32_t N>
IntraElemSpecfEncodingData<T, DIM, N>
ComputeIntraElementEncoding(const T single_val, const std::span<const T>& control_values, const std::span<const T>& init_data, const float permitted_abs_error, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
{ 
    cmc_assert(kNumIntraElemControlValues<DIM> == control_values.size());

    /* Allocate memory for the intra element compression computations */
    IntraElemSpecfEncodingData<T, DIM, N> intra_elem_coding;

    /* First, we need to predict the element's control values with a constant interpolation */
    constexpr int num_control_values = kNumIntraElemControlValues<DIM>;

    /* Allocate the predicted control values (needed for the prediciton of the init data) */
    std::array<T, num_control_values> control_values_predictions;

    /* Perform the refinement prediciton of the control values */
    for (int control_elem_idx{0}; control_elem_idx < num_control_values; ++control_elem_idx)
    {
        /* Compute the residual between the control value and constant interpolation value */
        const T residual = GetAbsResidual<T>(single_val, control_values[control_elem_idx]);

        /* Determine whether the prediction is in line with the permitted error */
        if (residual <= permitted_abs_error)
        {
            /* If the residual is within the permitted error bound */
            intra_elem_coding.control_quantization_bins[control_elem_idx] = kPredictionWithinBound;

            /* We store the prediction */
            control_values_predictions[control_elem_idx] = single_val;

        } else if (residual <= kResidualMaxDeviationFactor * permitted_abs_error)
        {
            /* If the residual is within the permitted error interval such that the error can be met by quantization */
            const SymbolType bin = static_cast<SymbolType>(std::floor(residual / (2.0 * permitted_abs_error) + 0.5));

            /* Check in which direction the quantization goes */
            const bool is_prediction_greater = (single_val >= control_values[control_elem_idx]);

            /* Create the entropy symbol from the information above */
            const SymbolType entropy_symbol = CreateEntropySymbolFromQuantizationBin(bin, is_prediction_greater); 

            /* In this case, we do not need to store anything apart the quantization bin */
            intra_elem_coding.control_quantization_bins[control_elem_idx] = entropy_symbol;

            /* De-Quantize the value */
            const T decompressed_value = single_val + (is_prediction_greater ? -2.0 : +2.0) * permitted_abs_error * bin;

            /* We store the de-quantized value */
            control_values_predictions[control_elem_idx] = decompressed_value;

        } else
        {
            /* In this case, the value is unpredictable and we store it, as it is */
            /* We flag the value as unpredictable */
            intra_elem_coding.control_quantization_bins[control_elem_idx] = kFlagUnpredictable;
            
            /* And we store the actual value */
            intra_elem_coding.unpredictable_values.push_back(control_values[control_elem_idx]);
            control_values_predictions[control_elem_idx] = control_values[control_elem_idx];
        }
    }

    /** After the control values have been predicted, we are able to predict the initial element values based on the reference coordinates **/

    /* We obtain the the indices of the control values regarding the ordering respective to the reference coordinates */
    std::array<int, kNumIntraElemControlValues<DIM>> control_value_indices = GetControlValueIndices<DIM, N>();

    /* Create the prediction control values */
    std::vector<cmc::util::idw::PointData<T, DIM>> prediction_control_values(kNumIntraElemControlValues<DIM>);
    for (int cidx{0}; cidx < kNumIntraElemControlValues<DIM>; ++cidx)
    {
        prediction_control_values[cidx].data = control_values_predictions[cidx];
        prediction_control_values[cidx].coordinates = reference_coordinates[control_value_indices[cidx]];
    }

    /* Get the reference coordinates of the to-be-predicted data points */
    constexpr std::array<int, kNumInitDataPredictions<DIM, N>> prediction_reference_coord_ids = GetPredictionReferenceCoordinates<DIM, N>();

    /* We iterate over the prediction element values and try to predict them with an IDW interpolation */
    for (int data_idx{0}; data_idx < kNumInitDataPredictions<DIM, N>; ++data_idx)
    {
        /* Perform the prediction */
        const T prediction = cmc::par::lossy::idw::util::ComputePrediction<T>(prediction_control_values, reference_coordinates[prediction_reference_coord_ids[data_idx]]);

        /* Compute the residual between the initial value and interpolated prediction value */
        const T residual = GetAbsResidual<T>(prediction, init_data[prediction_reference_coord_ids[data_idx]]);

        /* Determine whether the prediction is in line with the permitted error */
        if (residual <= permitted_abs_error)
        {
            /* If the residual is within the permitted error bound */
            intra_elem_coding.init_quantization_bins[data_idx] = kPredictionWithinBound;
        } else if (residual <= kResidualMaxDeviationFactor * permitted_abs_error)
        {
            /* If the residual is within the permitted error interval such that the error can be met by quantization */
            const SymbolType bin = static_cast<SymbolType>(std::floor(residual / (2.0 * permitted_abs_error) + 0.5));

            /* Check in which direction the quantization goes */
            const bool is_prediction_greater = (prediction >= init_data[prediction_reference_coord_ids[data_idx]]);

            /* Create the entropy symbol from the information above */
            const SymbolType entropy_symbol = CreateEntropySymbolFromQuantizationBin(bin, is_prediction_greater); 

            /* In this case, we do not need to store anything apart the quantization bin */
            intra_elem_coding.init_quantization_bins[data_idx] = entropy_symbol;
        } else
        {
            /* In this case, the value is unpredictable and we store it, as it is */
            /* We flag the value as unpredictable */
            intra_elem_coding.init_quantization_bins[data_idx] = kFlagUnpredictable;
            
            /* And we store the actual value */
            intra_elem_coding.unpredictable_values.push_back(init_data[prediction_reference_coord_ids[data_idx]]);
        }
    }

    return intra_elem_coding;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
template<vector_iterator Iter>
void
CompressionVariableMultiData<T, DIM, N>::PerformIntraElementCompression(std::vector<T>& elem_avg_data, Iter intra_elem_data_lvl, const SizeType partition_bound)
{
    using TVector = std::iter_value_t<Iter>;

    /* Get the prediciton data */
    const TVector& intra_elem_prediction_data = *intra_elem_data_lvl;

    /* Get the initial data */
    const TVector& init_data = *(std::next(intra_elem_data_lvl));

    /* Get the current mesh with one value per element */
    t8_forest_t mesh = this->mesh_.GetMesh();

    /* Get the number of current mesh elements */
    const t8_locidx_t current_local_elems = t8_forest_get_local_num_leaf_elements(mesh);

    cmc_assert(current_local_elems == static_cast<t8_locidx_t>(elem_avg_data.size()));

    /* Create an sc_array_t wrapper of the variable's local element data */
    sc_array_t* in_data = sc_array_new_data (static_cast<void*>(elem_avg_data.data()), sizeof(T), current_local_elems);

    /* Keep the not-partitioned forest */
    t8_forest_ref(mesh);

    /** Partition the forest correctly and build a halo layer **/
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
    int control_value_offset{0};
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
            const T single_val = partitioned_data[elem_offset];
            const std::span<const T> control_values(intra_elem_prediction_data.data() + control_value_offset, kNumIntraElemControlValues<DIM>);
            const std::span<const T> init_values(init_data.data() + init_value_offset, kGetNumPointsPerElement<DIM, N>());

            /* Compute the encoding data */
            this->intra_elem_encodings_.emplace_back(ComputeIntraElementEncoding<T, DIM, N>(single_val, control_values, init_values, permitted_abs_error, this->reference_coordinates_));

            /* Update the offsets */
            ++elem_offset;
            control_value_offset += kNumIntraElemControlValues<DIM>;
            init_value_offset += kGetNumPointsPerElement<DIM, N>();
        }
    }

    /* Store the final mesh after compression */
    this->mesh_.SetMesh(init_mesh);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<uint64_t>
CompressionVariableMultiData<T, DIM, N>::EncodeIntraElemData(cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& intra_elem_entropy_coder)
{
/* At last, we do encode the intra element coding */
    const std::vector<IntraElemSpecfEncodingData<T, DIM, N>>& intra_elem_codings = this->intra_elem_encodings_;

    /* Allocate an encoding vector */
    cmc::bits::vector intra_elem_data;
    intra_elem_data.Reserve((intra_elem_codings.size() * sizeof(IntraElemSpecfEncodingData<T, DIM, N>) * cmc::bits::kCharBit) / 2);

    constexpr int kNumControlPoints = kNumIntraElemControlValues<DIM>;
    constexpr int kNumInitPredictionPoints = kNumInitDataPredictions<DIM, N>;

    /* Iterate over the intra element encodings and serialize them */
    for (size_t elem_idx{0}; elem_idx < intra_elem_codings.size(); ++elem_idx)
    {
        int unpredictable_idx{0};

        /* Iterate over all control values */
        for (int cidx{0}; cidx < kNumControlPoints; ++cidx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].control_quantization_bins[cidx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].control_quantization_bins[cidx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(intra_elem_codings[elem_idx].unpredictable_values[unpredictable_idx]), 0, 0);
                ++unpredictable_idx;
            }
        }

        /* Iterate over all prediction data points */
        for (int iidx{0}; iidx < kNumInitPredictionPoints; ++iidx)
        {
            /* Encode the entropy symbol */
            const cmc::entropy_coding::huffman::HuffmanCode code = intra_elem_entropy_coder.EncodeSymbol(intra_elem_codings[elem_idx].init_quantization_bins[iidx]);

            /* Serialize the encoded entropy symbol */
            intra_elem_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
        
            /* If the data is not predicatble, we need to store the actual value */
            if (intra_elem_codings[elem_idx].init_quantization_bins[iidx] == kFlagUnpredictable) [[unlikely]]
            {
                /* Append the not-predictable value fully */
                intra_elem_data.AppendBits(TransformToUInteger<T>(intra_elem_codings[elem_idx].unpredictable_values[unpredictable_idx]), 0, 0);
                ++unpredictable_idx;
            }
        }
    }

    /* At the end of the local encoding of the level, we append the process-end symbol */
    const cmc::entropy_coding::huffman::HuffmanCode process_lvl_end_code = intra_elem_entropy_coder.EncodeSymbol(kProcessEndSymbol);

    /* Serialize the encoded process end symbol */
    intra_elem_data.AppendBits(process_lvl_end_code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - process_lvl_end_code.code_length), 0);

    return intra_elem_data.GetSerializedByteStreamBE();
}

/**** End Of General Implementations ****/

/**** Sepcialized Implementations ****/


/**** End Of Sepcialized Implementations ****/

}
