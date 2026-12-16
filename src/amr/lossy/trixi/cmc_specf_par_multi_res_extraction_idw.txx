namespace cmc::par::lossy::multi_res::idw::trixi
{
constexpr int32_t kDimTwo = 2;
constexpr int32_t kDimThree = 3;
}

/* Include the member functions for the intra-element compression */
#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw_intra_elem_2_4.txx"
#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw_intra_elem_2_6.txx"
#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw_intra_elem.txx"

/* Include the member function for writing the compressed output data */
#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw_output.txx"

namespace cmc::par::lossy::multi_res::idw::trixi
{

template<ArithmeticType T, int32_t DIM, int32_t N>
CompressionVariableMultiData<T, DIM, N>::CompressionVariableMultiData(std::string name, t8_forest_t forest, const std::span<T> data, const std::vector<ErrorDomain>& error_domains, const std::vector<cmc::util::idw::Coordinate<DIM>>& reference_coordinates)
: name_(name), mesh_(forest), init_data_(data), error_domains_(error_domains), reference_coordinates_(reference_coordinates)
{
    static_assert(DIM >= 1 && DIM <= 4, "Unsupported dimensionality!");
    if (integral_pow<static_cast<uint32_t>(DIM)>(N) != static_cast<int>(reference_coordinates_.size()))
    {
        cmc_err_msg("The number of reference coordinates does not match the expected number of data points per element.");
    }
    /* Get the MPI communicator from the mesh */
    this->comm_ = t8_forest_get_mpicomm(forest);
    /* Get the rank and the size of the communicator */
    const int rv_size = MPI_Comm_size(this->comm_, &(this->comm_size_));
    MPICheckError(rv_size);
    const int rv_rank = MPI_Comm_rank(this->comm_, &(this->comm_rank_));
    MPICheckError(rv_rank);
    /* Increment the reference count, since we do not have ownership of the forest mesh */
    t8_forest_ref(forest);
    /* Get the cmesh */
    t8_cmesh_t cmesh = t8_forest_get_cmesh (this->mesh_.GetMesh());
    /* Check whether the dimensionality matches */
    const int mesh_dimension = t8_cmesh_get_dimension (cmesh);
    if (mesh_dimension != DIM)
    {
        cmc_err_msg("The suppplied dimension (", DIM, ") does not match the dimension of the mesh (", mesh_dimension, ")!");
    }
    /* Get the number of initial global elemens */
    this->num_global_init_elements_ = static_cast<uint64_t>(t8_forest_get_global_num_leaf_elements(forest));
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline bool
CompressionVariableMultiData<T, DIM, N>::HasIntraElementCompression() const
{
    return (N > 1);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline void
CompressionVariableMultiData<T, DIM, N>::SetMaximumInitialElementLevel(const int max_init_elem_level)
{
    if (max_init_elem_level <= 0 || max_init_elem_level > kMaxPossibleInitialRefinementLevel)
    {
        cmc_err_msg("The supplied refinemenet level ", max_init_elem_level, " is not in line with the supported features!");
    }
    max_init_elem_level_ = max_init_elem_level;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline void
CompressionVariableMultiData<T, DIM, N>::SetIsMeshAlreadyPartitionedForCoarsening(const bool is_partitioned_for_coarsening)
{
    is_initially_partitioned_for_coarsening_ = is_partitioned_for_coarsening;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline bool
CompressionVariableMultiData<T, DIM, N>::IsAlreadyPartitionedForCoarsening() const
{
    return is_initially_partitioned_for_coarsening_;
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline bool
CompressionVariableMultiData<T, DIM, N>::IsCoarsePredictorExtractionProgressing() const
{
    return (mesh_.GetNumberGlobalElements() > mesh_.GetNumberGlobalTrees());
}

template<ArithmeticType T, int32_t DIM>
struct CoarsePredictorIterationData
{
    CoarsePredictorIterationData(const std::span<T> current_data, const int32_t init_max_level, const int32_t coarsening_step)
    : data(current_data), current_coarsening_level{init_max_level - coarsening_step}
    {
        cmc_assert(init_max_level >= coarsening_step);

        coarse_level_data.reserve(current_data.size() / 4 + 1);
        coarsening_indications.Reserve(current_data.size() / 4 + 1);
    }

    void LeaveElementUnchanged(const int local_idx)
    {
        /* Indicate that corsening has been performed */
        this->coarsening_indications.AppendUnsetBit();
        /* The element's value is dragged along until we are able to caorsen it */
        this->coarse_level_data.push_back(this->data[local_idx]);
    }

    void PerformExtraction(const int local_idx)
    {
        /* Indicate that corsening has been performed */
        this->coarsening_indications.AppendSetBit();
        /* We extract the first family element's value as a coarse predictor */
        this->coarse_level_data.push_back(this->data[local_idx]);
    }

    const std::span<T> data;
    const int64_t current_coarsening_level;
    std::vector<T> coarse_level_data;
    cmc::bits::vector coarsening_indications;

};

constexpr bool
CheckIfElementIsEligibleForCoarsening(const int current_coarsening_level, const int element_level)
{
    return (current_coarsening_level == element_level);
}

template<typename T, int32_t DIM>
inline t8_locidx_t
CollectCoarsePredictors (t8_forest_t forest,
                         t8_forest_t forest_from,
                         t8_locidx_t which_tree,
                         const t8_eclass_t tree_class,
                         t8_locidx_t lelement_id,
                         const t8_scheme_c * ts,
                         const int is_family,
                         [[maybe_unused]] const int num_elements,
                         t8_element_t * elements[])
{
    /* Retrieve the adapt_data */
    CoarsePredictorIterationData<T, DIM>* adapt_data = static_cast<CoarsePredictorIterationData<T, DIM>*>(t8_forest_get_user_data(forest));
    cmc_assert(adapt_data != nullptr);

    /* Compute the start offset in the local contiguous array of the data*/
    const int local_start_index = t8_forest_get_tree_element_offset (forest_from, which_tree) + lelement_id;

    /* Check if a family is supplied to the adaptation function */
    if (is_family == 0 || (not CheckIfElementIsEligibleForCoarsening(adapt_data->current_coarsening_level, ts->element_get_level(tree_class, elements[0]))))
    {
        /* If there is no family, the element stays unchanged */
        adapt_data->LeaveElementUnchanged(local_start_index);
        return cmc::t8::kLeaveElementUnchanged;
    } else
    {
        /* Extract a value of the family and coarsen it */
        adapt_data->PerformExtraction(local_start_index);
        return cmc::t8::kCoarsenElements;
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline std::pair<t8_forest_t, std::vector<T>>
CompressionVariableMultiData<T, DIM, N>::Repartition(t8_forest_t adapted_mesh, std::vector<T>& adapted_data)
{
    /** Partition the mesh **/
    /* Keep the not-partitioned forest */
    t8_forest_ref(adapted_mesh);

    /* Allocate a forest */
    t8_forest_t partitioned_forest;
    t8_forest_init(&partitioned_forest);

    /* Partition the forest */
    constexpr int partition_for_coarsening = 1;
    t8_forest_set_partition(partitioned_forest, adapted_mesh, partition_for_coarsening);
    t8_forest_commit(partitioned_forest);

    /** Partition the adapted data **/
    /* Create an sc_array_t wrapper of the variable's data */
    sc_array_t* in_data = sc_array_new_data (static_cast<void*>(adapted_data.data()), sizeof(T), adapted_data.size());

    /* Allocate an output vector for the partitioned data */
    std::vector<T> partitioned_data(t8_forest_get_local_num_leaf_elements(partitioned_forest));

    /* Create a wrapper for the freshly allocated partitioned data */
    sc_array_t* out_data = sc_array_new_data (static_cast<void*>(partitioned_data.data()), sizeof(T), partitioned_data.size());

    /* Partition the variables data */
    t8_forest_partition_data(adapted_mesh, partitioned_forest, in_data, out_data);

    /* Destroy the array wrappers */
    sc_array_destroy(in_data);
    sc_array_destroy(out_data);

    /* Free the former forest and store the adapted/repartitioned mesh */
    t8_forest_unref(&adapted_mesh);

    return std::make_pair(partitioned_forest, partitioned_data);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline std::pair<t8_forest_t, std::vector<T>>
CompressionVariableMultiData<T, DIM, N>::Repartition(t8_forest_t adapted_mesh, std::vector<T>& adapted_data, const SizeType partition_bound)
{
    /** Partition the mesh **/
    /* Keep the not-partitioned forest */
    t8_forest_ref(adapted_mesh);

    /* Allocate a forest */
    t8_forest_t partitioned_forest;
    t8_forest_init(&partitioned_forest);

    /* Partition the forest */
    t8_forest_set_partition(partitioned_forest, adapted_mesh, 0);

    /* Set the partition bound explicitly */
    t8_forest_set_partition_offset (partitioned_forest, static_cast<t8_gloidx_t>(partition_bound));

    t8_forest_commit(partitioned_forest);

    /** Partition the adapted data **/
    /* Create an sc_array_t wrapper of the variable's data */
    sc_array_t* in_data = sc_array_new_data (static_cast<void*>(adapted_data.data()), sizeof(T), adapted_data.size());

    /* Allocate an output vector for the partitioned data */
    std::vector<T> partitioned_data(t8_forest_get_local_num_leaf_elements(partitioned_forest));

    /* Create a wrapper for the freshly allocated partitioned data */
    sc_array_t* out_data = sc_array_new_data (static_cast<void*>(partitioned_data.data()), sizeof(T), partitioned_data.size());

    /* Partition the variables data */
    t8_forest_partition_data(adapted_mesh, partitioned_forest, in_data, out_data);

    /* Destroy the array wrappers */
    sc_array_destroy(in_data);
    sc_array_destroy(out_data);

    /* Free the former forest and store the adapted/repartitioned mesh */
    t8_forest_unref(&adapted_mesh);

    return std::make_pair(partitioned_forest, partitioned_data);
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::CollectCoarseLevelPredictionPyramid()
{

    /* Allocate for the expected levelwise data-streams */
    this->coarsening_indications_.reserve(this->max_init_elem_level_ + 1);
    this->level_partition_offset_.reserve(this->max_init_elem_level_ + 1 + (N > 1 ? 1 : 0));

    // Coarsen until the root level predictors have been reached
    while(this->IsCoarsePredictorExtractionProgressing())
    {
        cmc_debug_msg("A coarsening iteration is initialized in order to extract the predictors.");

        /* Allocate a coarse predictor extraction struct */
        CoarsePredictorIterationData<T, DIM> adapt_data(std::span(this->data_pyramid_.back()), this->max_init_elem_level_, this->mesh_coarsening_steps_);

        /* Coarsen the mesh and the data */
        t8_forest_t coarse_mesh = t8_forest_new_adapt(this->mesh_.GetMesh(), CollectCoarsePredictors<T, DIM>, 0, 0, static_cast<void*>(&adapt_data));

        /* Store the new offsets of the coarser mesh (this is needed in order to perform the prediction later on correctly) */
        const SizeType mesh_offset = static_cast<SizeType>(t8_forest_get_first_local_leaf_element_id(coarse_mesh));
        this->level_partition_offset_.push_back(mesh_offset);

        /* Store the coarsening/refinement indications */
        this->coarsening_indications_.push_back(std::move(adapt_data.coarsening_indications));

        /* Partition the mesh and the data for the next coarsening step */
        //TODO: Repartition would not be needed at the last extraction step, since we need to re-partition it to the manual bound directly
        //when the compression starts (but then, the repartition in the first compression iterations needs to be put out as well)
        auto [partitioned_mesh, partitioned_data] = this->Repartition(coarse_mesh, adapt_data.coarse_level_data);

        /* Set the partitioned mesh */
        this->mesh_.SetMesh(partitioned_mesh);

        /* Store the extracted coarse level predictors */
        this->data_pyramid_.push_back(std::move(partitioned_data));

        if constexpr (kWriteVTKCompressionStep)
        {
            const std::string file_prefix = std::string("cmc_compression_coarse_predictor_") + this->name_ + std::string("_") + std::to_string(this->mesh_coarsening_steps_);
            WriteDataToVTK<T>(this->mesh_.GetMesh(), this->data_pyramid_.back(), this->name_, file_prefix);
        }

        /* Increment the step counter */
        ++(this->mesh_coarsening_steps_);
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline bool
CompressionVariableMultiData<T, DIM, N>::IsMeshCompressionProgressing() const
{
    return (this->compression_step_ < this->mesh_coarsening_steps_);
}

template<ArithmeticType T, int32_t DIM>
struct CompressionIterationData
{
    CompressionIterationData() = delete;
    CompressionIterationData(const std::span<T> current_data, const std::span<T> data_to_predict, const cmc::bits::vector& refinement_indications, const std::unique_ptr<ErrorMesh>& error_mesh_, const int32_t init_max_level, const int32_t coarsening_step)
    : data(current_data), data_predict(data_to_predict), refinement_indications(refinement_indications), error_mesh{error_mesh_}, current_coarsening_level{init_max_level - coarsening_step}
    {
        cmc_assert(init_max_level >= coarsening_step);

        elem_encodings.reserve(current_data.size());
    }

    bool WillNextElementBeRefined()
    {
        return refinement_indications.GetNextBit();
    }

    T GetData(const int idx) const {return data[idx];}
    
    inline float GetPermittedAbsError(const t8_scheme_c* scheme, const int global_tree_id, const t8_eclass_t tree_class, const t8_element_t* element) const
    {
        return error_mesh->GetPermittedAbsError(scheme, global_tree_id, tree_class, element);
    }

    void LeaveElementUnchanged(const int local_idx);

    void PerformRefinementPrediction(const std::span<T> initial_values, const std::vector<cmc::util::idw::PointData<T, DIM>>& control_values, const std::vector<cmc::util::idw::Coordinate<DIM>>& eval_coords, const std::vector<float>& permitted_abs_error);


    const std::span<T> data;
    const std::span<T> data_predict;
    cmc::bits::vector_view_in_memory refinement_indications;
    const std::unique_ptr<ErrorMesh>& error_mesh;
    const int64_t current_coarsening_level;
    std::vector<T> next_level_data_;
    std::vector<ElemEncodingData<T, DIM>> elem_encodings;
    int local_data_accessor_{0};
};

template<ArithmeticType T, int32_t DIM>
void
CompressionIterationData<T, DIM>::LeaveElementUnchanged(const int local_index)
{
    /* Just copy the data over to the next level */
    this->next_level_data_.push_back(this->data[local_index]);
}

template<ArithmeticType T, int32_t DIM>
inline void 
CompressionIterationData<T, DIM>::PerformRefinementPrediction(const std::span<T> initial_values, const std::vector<cmc::util::idw::PointData<T, DIM>>& control_values,  const std::vector<cmc::util::idw::Coordinate<DIM>>& eval_coords, const std::vector<float>& permitted_abs_error)
{
    const int num_elems = static_cast<int>(eval_coords.size());

    /* Create the predictions vector for this family of elements */
    /** The first child element is always equal to the first control point **/
    std::vector<T> fam_predictions;
    fam_predictions.reserve(eval_coords.size());
    fam_predictions.push_back(control_values[0].data);

    /* The first child's prediction is equal to the family control value */
    for (int child_idx{1}; child_idx < num_elems; ++child_idx)
    {
        /* Compute the prediction for the refined children elements */
        fam_predictions.push_back(cmc::par::lossy::idw::util::ComputePrediction<T>(control_values, eval_coords[child_idx]));
    }

    this->elem_encodings.emplace_back();

    /* Check the deviation between the predicted and intial values */
    cmc_assert(static_cast<size_t>(num_elems) == initial_values.size());

    for (int elem_idx{0}; elem_idx < num_elems; ++elem_idx)
    {
        /* Compute the residual between initial value and predicted value */
        const T residual = GetAbsResidual<T>(fam_predictions[elem_idx], initial_values[elem_idx]);

        /* Determine whether the prediction is in line with the permitted error */
        if (residual <= permitted_abs_error[elem_idx])
        {
            /* If the residual is within the permitted error bound */
            this->elem_encodings.back().quantization_bins[elem_idx] = kPredictionWithinBound;

            /* We store the prediction */
            this->next_level_data_.push_back(fam_predictions[elem_idx]);

        } else if (residual <= kResidualMaxDeviationFactor * permitted_abs_error[elem_idx])
        {
            /* If the residual is within the permitted error interval such that the error can be met by quantization */
            const SymbolType bin = static_cast<SymbolType>(std::floor(residual / (2.0 * permitted_abs_error[elem_idx]) + 0.5));

            /* Check in which direction the quantization goes */
            const bool is_prediction_greater = (fam_predictions[elem_idx] >= initial_values[elem_idx]);

            /* Create the entropy symbol from the information above */
            const SymbolType entropy_symbol = CreateEntropySymbolFromQuantizationBin(bin, is_prediction_greater); 

            /* De-Quantize the value */
            const T decompressed_value = cmc::par::lossy::multi_res::DeQuantizePrediction<T>(fam_predictions[elem_idx], entropy_symbol, permitted_abs_error[elem_idx]);

            /* Check if the decompression complies to the error bound */
            if (not cmc::par::IsWithinErrorBound<T>(decompressed_value, initial_values[elem_idx], permitted_abs_error[elem_idx])) [[unlikely]]
            {
                /* We flag the value as unpredictable */
                this->elem_encodings.back().quantization_bins[elem_idx] = kFlagUnpredictable;
                
                /* And we store the actual value */
                this->elem_encodings.back().unpredictable_values[elem_idx] = initial_values[elem_idx];
                this->next_level_data_.push_back(initial_values[elem_idx]);
                continue;
            }

            /* In this case, we do not need to store anything apart the quantization bin */
            this->elem_encodings.back().quantization_bins[elem_idx] = entropy_symbol;

            /* We store the de-quantized value */
            this->next_level_data_.push_back(decompressed_value);

        } else
        {
            /* In this case, the value is unpredictable and we store it, as it is */
            /* We flag the value as unpredictable */
            this->elem_encodings.back().quantization_bins[elem_idx] = kFlagUnpredictable;
            
            /* And we store the actual value */
            this->elem_encodings.back().unpredictable_values[elem_idx] = initial_values[elem_idx];
            this->next_level_data_.push_back(initial_values[elem_idx]);
        }
    }

    /* Store the number of elements */
    this->elem_encodings.back().num_elements = num_elems;
}

template<ArithmeticType T, int32_t DIM>
inline t8_locidx_t
LossyMultiResCompression (t8_forest_t forest,
                          t8_forest_t forest_from,
                          t8_locidx_t which_tree,
                          const t8_eclass_t tree_class,
                          t8_locidx_t lelement_id,
                          const t8_scheme_c * ts,
                          [[maybe_unused]] const int is_family,
                          [[maybe_unused]] const int num_elements,
                          t8_element_t * elements[])
{
    /* Retrieve the adapt_data */
    CompressionIterationData<T, DIM>* adapt_data = static_cast<CompressionIterationData<T, DIM>*>(t8_forest_get_user_data(forest));
    cmc_assert(adapt_data != nullptr);
    
    /* Compute the start offset in the local contiguous array of the data */
    const int local_start_index = t8_forest_get_tree_element_offset (forest_from, which_tree) + lelement_id;

    /* Check if the current element will be refined/performs a prediction */
    if (adapt_data->WillNextElementBeRefined())
    {
        /** The element will be refined and the children elements need to be predicted **/

        /* Convert the local to a global tree id */
        const int global_tree_idx = t8_forest_global_tree_id (forest_from, which_tree);

        /* Get the number of children elements that need to be predicted */
        const int num_children = t8_element_get_num_children(ts, tree_class, elements[0]);
        cmc_assert(num_children <= kNumMaxChildrenElements<DIM>);

        /* Allocate storage for the children elements */
        std::vector<t8_element_t*> child_elements(num_children, nullptr);
        t8_element_new (ts, tree_class, num_children, child_elements.data());

        /* Create the children */
        t8_element_get_children(ts, tree_class, elements[0], num_children, child_elements.data());

        /* Compute the evaluation coords of the constructed children elements */
        std::vector<cmc::util::idw::Coordinate<DIM>> eval_coords;
        eval_coords.reserve(child_elements.size());

        for (int child_idx{0}; child_idx < num_children; ++child_idx)
        {
            eval_coords.emplace_back(cmc::par::lossy::idw::util::FillElementChildIDWCoordinates<DIM>(forest_from, which_tree, child_elements[child_idx]));
        }

        /* Get the number of faces of this element */
        const int num_faces = t8_element_get_num_faces(ts, tree_class, elements[0]);

        /* Allocate the control points */
        std::vector<cmc::util::idw::PointData<T, DIM>> control_points;
        control_points.reserve(num_faces + 1);

        /* Create a point value for the family's control value */
        control_points.emplace_back();
        control_points.back().data = adapt_data->GetData(local_start_index);
        control_points.back().coordinates = eval_coords[0];

        /* Allocate some variables to be filled by the face neighbor calls */
        const t8_element_t** neighbor_leaves;
        int* dual_faces;
        int num_neighbors{0};
        t8_locidx_t* neighbor_element_indices;
        t8_eclass_t neighbor_tree_class;
        t8_gloidx_t gneigh_tree;
        int orientation;

        /* Iterate over all faces and fill the control points */
        for (int face_idx{0}; face_idx < num_faces; ++face_idx)
        {
            /* Gather the face neighbor via this face */
            t8_forest_leaf_face_neighbors_ext (forest_from, which_tree, elements[0], &neighbor_leaves, face_idx, &dual_faces, &num_neighbors,
                                               &neighbor_element_indices, &neighbor_tree_class, &gneigh_tree, &orientation);

            for (int neigh_idx{0}; neigh_idx < num_neighbors; ++neigh_idx)
            {
                /* Convert to ghost local tree id (it is either a local or a ghost tree) */
                const t8_locidx_t neigh_tree_idx = t8_forest_get_local_or_ghost_id(forest_from, gneigh_tree);
                cmc_assert(neigh_tree_idx >= 0);
                
                /* Add a new control value via this face */
                control_points.emplace_back();
                control_points.back().data = adapt_data->GetData(neighbor_element_indices[neigh_idx]);
                control_points.back().coordinates = cmc::par::lossy::idw::util::FillElementNeighborIDWCoordinates<DIM>(forest_from, ts, neighbor_tree_class, neigh_tree_idx, neighbor_leaves[neigh_idx]);
            }

            /* Deallocate the memory for the face neighbor construction */
            if (num_neighbors > 0) {
                T8_FREE (neighbor_leaves);
                T8_FREE (neighbor_element_indices);
                T8_FREE (dual_faces);
            }
        }

        /* We need to get the permitted errors for the children elements that will be constructed */
        std::vector<float> permitted_abs_errors;
        permitted_abs_errors.reserve(num_children);


        /* Get the permitted errors for the child elements */
        for (int child_idx{0}; child_idx < num_children; ++child_idx)
        {
            permitted_abs_errors.emplace_back(adapt_data->GetPermittedAbsError(ts, global_tree_idx, tree_class, child_elements[child_idx]));
        }

        /* Create a span on the initial data */
        const std::span<T> init_data(&(adapt_data->data_predict[adapt_data->local_data_accessor_]), num_children);

        /* Perform the prediction and get the data for encoding */
        adapt_data->PerformRefinementPrediction(init_data, control_points, eval_coords, permitted_abs_errors);

        /* Destroy the constructed elements */
        t8_element_destroy(ts, tree_class, num_children, child_elements.data());

        /* Update the local accessor index */
        adapt_data->local_data_accessor_ += num_children;

        return cmc::t8::kRefineElement;
    } else
    {
        /**  The element remains unchanged, therefore no prediction needs to be made **/
        adapt_data->LeaveElementUnchanged(local_start_index);
        
        /* Update the accessor for the prediction data */
        ++(adapt_data->local_data_accessor_);

        return cmc::t8::kLeaveElementUnchanged;
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::pair<t8_forest_t, std::vector<T>>
CompressionVariableMultiData<T, DIM, N>::RepartitionForCompressionIteration(t8_forest_t mesh, std::vector<T>& data, const SizeType previous_bound)
{
    const t8_locidx_t current_local_elems = t8_forest_get_local_num_leaf_elements(mesh);
    [[maybe_unused]] const t8_locidx_t current_ghost_elems = t8_forest_get_num_ghosts (mesh);

    cmc_assert(current_local_elems + current_ghost_elems == static_cast<t8_locidx_t>(data.size()));

    /* Keep the not-partitioned forest */
    t8_forest_ref(mesh);

    /** Partition the forest correctly and build a halo layer **/
    t8_forest_t partitioned_ghost_mesh;
    t8_forest_init (&partitioned_ghost_mesh);

    /* Set the forest for partitioning */
    t8_forest_set_partition (partitioned_ghost_mesh, mesh, 0);

    /* Set the partition bound explicitly */
    t8_forest_set_partition_offset (partitioned_ghost_mesh, static_cast<t8_gloidx_t>(previous_bound));

    /* Set the forest for creating a face ghost layer */
    t8_forest_set_ghost (partitioned_ghost_mesh, 1, T8_GHOST_FACES);

    /* Commit the forest, this step will perform the partitioning and ghost layer creation. */
    t8_forest_commit (partitioned_ghost_mesh);

    /** Exchange the data corectly to set up the halo layer **/
    /* Get the number of local elements */
    const t8_locidx_t num_local_elements = t8_forest_get_local_num_leaf_elements(partitioned_ghost_mesh);
    
    /* Get the number of ghost elements of the mesh */
    const t8_locidx_t num_ghost_elements = t8_forest_get_num_ghosts (partitioned_ghost_mesh);

    /* Create an sc_array_t wrapper of the variable's local element data */
    sc_array_t* in_data = sc_array_new_data (static_cast<void*>(data.data()), sizeof(T), current_local_elems);

    /* Allocate an output vector for the partitioned data */
    std::vector<T> partitioned_ghost_data(num_local_elements + num_ghost_elements);

    /* Create a wrapper for the freshly allocated partitioned data */
    sc_array_t* out_data = sc_array_new_data (static_cast<void*>(partitioned_ghost_data.data()), sizeof(T), num_local_elements);

    /* Partition the variables local element data */
    t8_forest_partition_data(mesh, partitioned_ghost_mesh, in_data, out_data);

    /* Destroy the array wrappers */
    sc_array_destroy(in_data);
    sc_array_destroy(out_data);

    /* Free the former forest */
    t8_forest_unref(&mesh);

    /* Create a wrapper for the ghost exchange */
    sc_array_t* ghost_exchange_data = sc_array_new_data (partitioned_ghost_data.data(), sizeof(T), num_local_elements + num_ghost_elements);

    /* Exchange the ghost data for the newly partitioned data */
    t8_forest_ghost_exchange_data (partitioned_ghost_mesh, ghost_exchange_data);

    /* Destroy the array wrapper */
    sc_array_destroy(ghost_exchange_data);

    return std::make_pair(partitioned_ghost_mesh, std::move(partitioned_ghost_data));
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::Compress()
{
    if (this->is_already_compressed_) [[unlikely]]
    {
        cmc_err_msg("The variable has already been compressed!");
    }

    cmc_global_msg("The lossy multi-resolution compression of the Trixi variable ", this->name_, " starts.");

    /* Potentially, gather the maximum present element level */
    this->DetermineMaxInitElementLevel();

    /* Create the error mesh */
    this->error_mesh_ = std::make_unique<ErrorMesh>(this->mesh_.GetMesh(), this->error_domains_, this->init_data_, kGetNumPointsPerElement<DIM, N>());

    /* Get the number of initial local elements */
    const int num_local_elements = t8_forest_get_local_num_leaf_elements(this->mesh_.GetMesh());
    
    /* Perfom Intra Element Coarse-Predictor Extraction */
    std::vector<T> avg_elem_data = this->CollectIntraElementPredictionPyramid(num_local_elements);
    this->data_pyramid_.push_back(std::move(avg_elem_data));

    /* Potentially, perform partition for coarsening */
    if (not this->IsAlreadyPartitionedForCoarsening())
    {
        auto [partitioned_mesh, partitioned_data] = this->Repartition(this->mesh_.GetMesh(), this->data_pyramid_.back());

        /* Set the partitioned mesh and data */
        this->mesh_.SetMesh(partitioned_mesh);
        this->data_pyramid_.back() = std::move(partitioned_data);
    }

    /* Collect the coarse level predictors from the mesh coarsening steps */
    this->CollectCoarseLevelPredictionPyramid();
 
    this->compression_step_ = 0;

    /* Start on the coarsest level of the data pyramid */
    auto coarse_data_iter = this->data_pyramid_.rbegin();
    auto level_partition_iter = this->level_partition_offset_.rbegin();
    auto refinement_indicator_iter = this->coarsening_indications_.rbegin();

    /* We start with the prediction on the root level */
    this->data_ = *coarse_data_iter;
    ++coarse_data_iter;

    // Compress until the leaf level
    while(this->IsMeshCompressionProgressing())
    {
        cmc_debug_msg("A coarsening iteration is initialized.");

        /* Repartition the data to the manual bound in order to perform the process-local compression correctly */
        auto [partitioned_ghost_mesh, partitioned_ghost_data] = this->RepartitionForCompressionIteration(this->mesh_.GetMesh(), this->data_, *level_partition_iter);

        // We need to store the number of local elements before the adaptation/refinement/prediction for the partition info 
        this->level_partitioning_info_.emplace_back(static_cast<uint64_t>(t8_forest_get_local_num_leaf_elements(partitioned_ghost_mesh)));

        /* Set the mesh and the data */
        this->mesh_.SetMesh(partitioned_ghost_mesh);
        this->data_ = std::move(partitioned_ghost_data);

        // 1) Allocate a compression iteration 
        CompressionIterationData<T, DIM> adapt_data(std::span(this->data_), *coarse_data_iter, *refinement_indicator_iter, this->error_mesh_, this->max_init_elem_level_, this->compression_step_);

        // 2)  Adapt
        /* Perform a refinement/prediction iteration */
        t8_forest_t adapted_forest = t8_forest_new_adapt(this->mesh_.GetMesh(), LossyMultiResCompression<T, DIM>, 0, 0, static_cast<void*>(&adapt_data));
        cmc_debug_msg("The mesh adaptation step is finished; resulting in ", t8_forest_get_global_num_leaf_elements(adapted_forest), " global elements");

        // 3) Store data to be encoded later
        this->level_elements_encodings_.push_back(std::move(adapt_data.elem_encodings));

        // 4) Set the data/control values for the next iteration 
        this->data_ = std::move(adapt_data.next_level_data_);

        // Set the adapted forest for the next iteration 
        this->mesh_.SetMesh(adapted_forest);

        if constexpr (kWriteVTKCompressionStep)
        {
            const std::string file_prefix = std::string("cmc_compression_predicted_data_") + this->name_ + std::string("_") + std::to_string(this->compression_step_);
            WriteDataToVTK<T>(this->mesh_.GetMesh(), this->data_, this->name_, file_prefix);
        }
        
        /* Update the counter and iterators */
        ++(this->compression_step_);
        ++(coarse_data_iter);
        ++(level_partition_iter);
        ++(refinement_indicator_iter);
    }

    /* Perfom Intra Element Compression */
    if constexpr (N > 1)
    {
        /* Repartition the data to the manual bound in order to perform the process-local compression correctly */
        auto [partitioned_mesh, partitioned_data] = this->Repartition(this->mesh_.GetMesh(), this->data_, *level_partition_iter);

        /* Set the partitioned data and mesh */
        this->data_ = std::move(partitioned_data);
        this->mesh_.SetMesh(partitioned_mesh);

        // We need to store the number of local elements before the intra-element prediction for the partition info 
        this->level_partitioning_info_.emplace_back(static_cast<uint64_t>(t8_forest_get_local_num_leaf_elements(this->mesh_.GetMesh())));

        /* Perform the intra element compression */
        this->PerformIntraElementCompression(this->data_, coarse_data_iter, *level_partition_iter);
    }

    /* Encode the data that has been collected */
    this->EncodeData();

    /* Clean-up the error mesh MPI-allocations after the encoding of the error mesh */
    this->error_mesh_->DestructErrorMeshCollectively();

    cmc_global_msg("The lossy multi-resolution compression of variable ", this->name_, " has been completed.");

    /* Set the flag, that the compression has been carried out */
    this->is_already_compressed_ = true;
}

template<ArithmeticType T, int32_t DIM>
std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>>
ExchangeEntropySymbols(const std::vector<std::vector<ElemEncodingData<T, DIM>>>& levelwise_encodings, const MPI_Comm comm)
{
    /* Get the number of all possible entropy symbols */
    constexpr int num_entropy_symbols = GetNumEntropySymbols();

    /* Set the array and zero intialiaze the frequencies */
    std::array<uint64_t, num_entropy_symbols> entropy_symbol_frequencies{};

    /* Iterate through all entropy codes and accumulate their frequencies */
    for (size_t lvl_idx{0}; lvl_idx < levelwise_encodings.size(); ++lvl_idx)
    {
        /* Iterate through all coarsening data on this level */
        for (size_t coarsening_idx{0}; coarsening_idx < levelwise_encodings[lvl_idx].size(); ++coarsening_idx)
        {
            /* Iterate over all entropy codes from this coarsening data */
            for (unsigned entropy_sym_idx{0}; entropy_sym_idx < levelwise_encodings[lvl_idx][coarsening_idx].num_elements; ++entropy_sym_idx)
            {
                /* Convert the symbol to the corresponding array index */
                const int array_idx = MapEntropySymbolToArrayIndex<T>(levelwise_encodings[lvl_idx][coarsening_idx].quantization_bins[entropy_sym_idx]);
                /* Update the frequency */
                ++entropy_symbol_frequencies[array_idx];
            }
        }
    }

    /* Add the process end symbol */
    AddProcessEndSymbol(entropy_symbol_frequencies, levelwise_encodings.size());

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

template<OneByteArithmeticType T>
inline std::vector<uint64_t>
PerformRootLevelEncoding(const std::vector<T>& data_)
{
    cmc::bits::vector root_lvl_encoding;
    root_lvl_encoding.Reserve(data_.size() * sizeof(T));
    
    for (size_t idx{0}; idx < data_.size(); ++idx)
    {
        /* Store the value */
        root_lvl_encoding.AppendBits<OneByteResidualType>(std::bit_cast<OneByteResidualType>(data_[idx]), 0, 0);
    }
    return root_lvl_encoding.GetSerializedByteStreamBE();
}

template<TwoByteArithmeticType T>
inline std::vector<uint64_t>
PerformRootLevelEncoding(const std::vector<T>& data_)
{
    cmc::bits::vector root_lvl_encoding;
    root_lvl_encoding.Reserve(data_.size() * sizeof(T));
    
    for (size_t idx{0}; idx < data_.size(); ++idx)
    {
        /* Store the value */
        root_lvl_encoding.AppendBits<TwoByteResidualType>(std::bit_cast<TwoByteResidualType>(data_[idx]), 0, 0);
    }
    return root_lvl_encoding.GetSerializedByteStreamBE();
}

template<FourByteArithmeticType T>
inline std::vector<uint64_t>
PerformRootLevelEncoding(const std::vector<T>& data_)
{
    cmc::bits::vector root_lvl_encoding;
    root_lvl_encoding.Reserve(data_.size() * sizeof(T));
    
    for (size_t idx{0}; idx < data_.size(); ++idx)
    {
        /* Store the value */
        root_lvl_encoding.AppendBits<FourByteResidualType>(std::bit_cast<FourByteResidualType>(data_[idx]), 0, 0);
    }
    return root_lvl_encoding.GetSerializedByteStreamBE();
}

template<EightByteArithmeticType T>
inline std::vector<uint64_t>
PerformRootLevelEncoding(const std::vector<T>& data_)
{
    cmc::bits::vector root_lvl_encoding;
    root_lvl_encoding.Reserve(data_.size() * sizeof(T));
    
    for (size_t idx{0}; idx < data_.size(); ++idx)
    {
        /* Store the value */
        root_lvl_encoding.AppendBits<EightByteResidualType>(std::bit_cast<EightByteResidualType>(data_[idx]), 0, 0);
    }
    return root_lvl_encoding.GetSerializedByteStreamBE();
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<uint64_t>
CompressionVariableMultiData<T, DIM, N>::EncodeRootLevelData() const
{   
    /* The lastly added vector to the data pyramid resembles the root level */
    return PerformRootLevelEncoding<T>(this->data_pyramid_.back());
}

template<ArithmeticType T, int32_t DIM, int32_t N>
std::vector<uint64_t>
CompressionVariableMultiData<T, DIM, N>::EncodeMeshLevelData(const size_t num_elems, cmc::bits::vector_view_in_memory& lvl_view, const std::vector<ElemEncodingData<T, DIM>>& lvl_encoding_data, cmc::entropy_coding::huffman::HuffmanCoder<SymbolType>& entropy_coder)
{
    int data_enc_idx{0};

    /* Allocate a bits::vector to store this level's encoded data */
    cmc::bits::vector lvl_data;
    lvl_data.Reserve((lvl_encoding_data.size() * sizeof(ElemEncodingData<T, DIM>) * cmc::bits::kCharBit) / 2);

    /* Iterate over this level's refinement indications */
    for (size_t elem_idx{0}; elem_idx < num_elems; ++elem_idx)
    {
        if (lvl_view.GetNextBit() == true)
        {
            /* Define a reference for the ease of notation */
            const ElemEncodingData<T, DIM>& enc_data = lvl_encoding_data[data_enc_idx];

            /* Encode the quantization bins and potentially interleave the unpredicted values */
            for (int child_elem_idx{0}; child_elem_idx < static_cast<int>(enc_data.num_elements); ++child_elem_idx)
            {
                /* Encode the entropy symbol */
                const cmc::entropy_coding::huffman::HuffmanCode code = entropy_coder.EncodeSymbol(enc_data.quantization_bins[child_elem_idx]);

                /* Serialize the encoded entropy symbol */
                lvl_data.AppendBits(code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - code.code_length), 0);
            
                /* If the data is not predicatble, we need to store the actual value */
                if (enc_data.quantization_bins[child_elem_idx] == kFlagUnpredictable) [[unlikely]]
                {
                    /* Append the not-predictable value fully */
                    lvl_data.AppendBits(TransformToUInteger<T>(enc_data.unpredictable_values[child_elem_idx]), 0, 0);
                }
            }

            /* Update the data encoding accessing index */
            ++data_enc_idx;
        }
    }

    /* At the end of the local encoding of the level, we append the process-end symbol */
    const cmc::entropy_coding::huffman::HuffmanCode process_lvl_end_code = entropy_coder.EncodeSymbol(kProcessEndSymbol);

    /* Serialize the encoded process end symbol */
    lvl_data.AppendBits(process_lvl_end_code.code_word, static_cast<int>(sizeof(cmc::entropy_coding::huffman::HuffmanCodeWord) * cmc::bits::kCharBit - process_lvl_end_code.code_length), 0);

    return lvl_data.GetSerializedByteStreamBE();
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::EncodeData()
{
    /* Store the encoding of the error mesh */
    this->error_mesh_encoding_ = this->error_mesh_->GetSerializedErrorMesh();
    this->error_mesh_encoding_size_bytes_ = this->error_mesh_->GetSerializedErrorMeshEncodingSizeBytes();

    /* Collect and exchange the intra-element entropy symbols */
    [[maybe_unused]] const std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>> intra_elem_entropy_symbols = ExchangeIntraElementEntropySymbols<T, DIM, N>(this->intra_elem_encodings_, this->comm_);

    /* Collect and exchange all mesh-level entropy symbols */
    const std::vector<cmc::entropy_coding::huffman::EntropySymbol<SymbolType>> entropy_symbols = ExchangeEntropySymbols<T>(this->level_elements_encodings_, this->comm_);
    
    /* Create a Huffman encoder for the mesh levels  */
    cmc::entropy_coding::huffman::HuffmanCoder<SymbolType> entropy_coder(entropy_symbols);

    /* Store the serialized Huffman coder of the mesh levels */
    this->serialized_entropy_dictionary_ = entropy_coder.SerializeHuffmanCodesBEPadded();

    /* Number of overall encoding steps */
    const int num_encoding_steps = this->coarsening_indications_.size() + 1;

    /* Allocate an output vector for the levelwise encoding */
    this->levelwise_encoded_data_.reserve(num_encoding_steps);

    /* We need to encode the data resididng on the root level */
    this->levelwise_encoded_data_.push_back(this->EncodeRootLevelData());

    /* We insert a partition table on the root level at the beginning as well for completeness */
    this->level_partitioning_info_.insert(this->level_partitioning_info_.begin(), PartitionInfo(this->data_pyramid_.back().size(), this->levelwise_encoded_data_.back().size() * sizeof(uint64_t)));

    /* We encode the data from the root level to the leaf level (therefore, we access the indications in reverse, since they are collected during the coarsening) */
    auto lvl_iter = this->coarsening_indications_.rbegin();
    auto enc_iter = this->level_elements_encodings_.begin();

    /* Iterate over all compression levels (Without the root level and the intra element level) */
    for (size_t step_idx{1}; step_idx <= this->coarsening_indications_.size(); ++step_idx, ++lvl_iter, ++enc_iter)
    {
        /* Get the number of indication bits */
        const size_t num_indication_bits = lvl_iter->size();

        /* We define a view onto refinement indications */
        cmc::bits::vector_view_in_memory lvl_view(*lvl_iter);

        /* Define a reference on the coarsening data for the ease of notation */
        const std::vector<ElemEncodingData<T, DIM>>& lvl_encoding_data = *enc_iter;

        /* Encode the level-wise data */
        std::vector<uint64_t> level_encoding = this->EncodeMeshLevelData(num_indication_bits, lvl_view, lvl_encoding_data, entropy_coder); 

        /* We store this level's encoding in the variable's buffer */
        this->levelwise_encoded_data_.push_back(std::move(level_encoding));

        /* We store the encoding length in the partition info */
        this->level_partitioning_info_[step_idx].num_bytes_encoding = levelwise_encoded_data_.back().size() * sizeof(uint64_t);
    }

    if constexpr (N > 1)
    {
        /** In case there is an intra element compression step **/
        /* Create the intra element Huffman coder */
        cmc::entropy_coding::huffman::HuffmanCoder<SymbolType> intra_elem_entropy_coder(intra_elem_entropy_symbols);

        /* Store the serialized Huffman coder of the intra element coding */
        this->serialized_intra_element_entropy_dictionary_ = intra_elem_entropy_coder.SerializeHuffmanCodesBEPadded();

        /* Perform the intra-element encoding */
        std::vector<uint64_t> intra_elem_data = this->EncodeIntraElemData(intra_elem_entropy_coder);

        /* We store this level's encoding in the variable's buffer */
        this->intra_elem_encoded_data_ = std::move(intra_elem_data);

        /* We store the encoding length in the partition info */
        this->level_partitioning_info_.back().num_bytes_encoding = this->intra_elem_encoded_data_.size() * sizeof(uint64_t);
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
void
CompressionVariableMultiData<T, DIM, N>::DetermineMaxInitElementLevel()
{
    /* If the maximum initial element level is not known, we need to gather it */
    if (this->max_init_elem_level_ == kMaxPresentElementLevelUnknown)
    {
        t8_forest_t mesh = mesh_.GetMesh();
        const t8_scheme_c* scheme =  t8_forest_get_scheme(mesh);

        const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(mesh);

        int32_t max_elem_lvl{0};

        /* Iterate over all elements in all trees */
        for (t8_locidx_t tree_idx = 0; tree_idx < num_local_trees; ++tree_idx)
        {
            const t8_eclass_t tree_class = t8_forest_get_tree_class (mesh, tree_idx);
            const t8_locidx_t  num_elements_in_tree = t8_forest_get_tree_num_leaf_elements (mesh, tree_idx);
            for (t8_locidx_t elem_idx = 0; elem_idx < num_elements_in_tree; ++elem_idx)
            {
                /* Get the current element */
                const t8_element_t* element = t8_forest_get_leaf_element_in_tree (mesh, tree_idx, elem_idx);

                /* Get the level of the element */
                const int32_t elem_level = scheme->element_get_level(tree_class, element);

                /* Check if the level is larger than the maximum previous level */
                if (max_elem_lvl < elem_level) [[unlikely]]
                {
                    max_elem_lvl = elem_level;
                }
            }
        }

        /* Exchange the maximum present refinement level */
        const int rv_allredc = MPI_Allreduce(&max_elem_lvl, &(this->max_init_elem_level_), 1, MPI_INT32_T, MPI_MAX, this->comm_);
        MPICheckError(rv_allredc);

        cmc_debug_msg("The maximum present element refinement level is ", this->max_init_elem_level_);
    }
}

template<ArithmeticType T, int32_t DIM, int32_t N>
inline std::vector<T>
CompressionVariableMultiData<T, DIM, N>::CollectIntraElementPredictionPyramid([[maybe_unused]] const int num_local_mesh_elems)
requires (N == 1)
{
    /* The function to call in case there is no intra element compression */
    /* Store the initial data in the data pyramid */
    std::vector<T> initial_data;
    initial_data.reserve(this->init_data_.size());
    std::copy_n(this->init_data_.begin(), this->init_data_.size(), std::back_inserter(initial_data));
    return initial_data;
}


}