/* System test for the lossy multi-resolution IDW compression and decompression.
 * One data point per value and no intra-element compression/decompression.
 *
 * We test several cases differing in the underlying mesh and the data type of the variables.
 * 
 * Usage:
 *   cmc_par_amr_lossy_compression compress   <case> <float|double> <compressed_file>
 *   cmc_par_amr_lossy_compression decompress <case> <float|double> <compressed_file> <output_file>
 *
 * Cases (default in 2D; for the three-dimensional variant "_3d" is appended, e.g. "hybrid_adaptive_3d"):
 *   hybrid_adaptive       Hybrid cmesh, adaptively refined (elements of different levels)
 *   hybrid_root           Hybrid cmesh, level 0 only (no coarsening step, mixed element classes)
 *
 * The example data is an analytic function evaluated at the element centroids, so it does not depend
 * on the partitioning. The "decompress" checks the error bound and the data size on every rank and
 * writes the decompressed data in global element order to <output_file>. Comparing these files
 * between runs with different numbers of ranks detects rank-count-dependent errors bit-exactly.
 */

#include "cmc.hxx"
#include "test/cmc_test.hxx"
#include "amr/lossy/cmc_par_multi_res_extraction_idw.hxx"
#include "amr/lossy/cmc_par_multi_res_decompression_idw.hxx"

#include <t8.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace cmc::test::lossy::amr
{

constexpr float kAbsError = 1.0e-3;
constexpr float kRelError = 0.03;

/* Define the supported mesh cases */
enum class MeshCase {HybridAdaptive, HybridRoot};

MeshCase
GetMeshCase(const std::string& name)
{
    if (name == "hybrid_adaptive") {return MeshCase::HybridAdaptive;}
    if (name == "hybrid_root") {return MeshCase::HybridRoot;}

    cmc::cmc_err_msg("The supplied mesh case is unknown!");
}

struct TestCase
{
    MeshCase mesh_case;
    int dim;
};

TestCase
GetTestCase(std::string name)
{
    const std::string suffix_3d{"_3d"};
    if (name.size() > suffix_3d.size() && name.ends_with(suffix_3d))
    {
        name.erase(name.size() - suffix_3d.size());
        return TestCase{GetMeshCase(name), 3};
    }

    return TestCase{GetMeshCase(name), 2};
}
/* Compression and decompression must build the same coarse mesh */
t8_cmesh_t
CreateCmesh(const TestCase& test_case, MPI_Comm comm)
{
    switch (test_case.mesh_case)
    {
        case MeshCase::HybridAdaptive:
            [[fallthrough]];
        case MeshCase::HybridRoot:
            if (test_case.dim == 2)
            {
                t8_cmesh_t cmesh;
                t8_cmesh_init(&cmesh);
                t8_cmesh_new_2D_hypercube_hybrid (cmesh, comm);
                return cmesh;
            } else if (test_case.dim == 3)
            {
                t8_cmesh_t cmesh;
                t8_cmesh_init(&cmesh);
                t8_cmesh_new_hypercube_hybrid(cmesh, comm, 0);
                return cmesh;
            }
        break;
    }
    cmc::cmc_err_msg("The test case is not recognized!");
}


struct RefinementData
{
    MeshCase mesh_case;
    int max_level;
    double z_center;
};

t8_locidx_t
RefineCallback(t8_forest_t forest,
               t8_forest_t forest_from,
               t8_locidx_t which_tree,
               const t8_eclass_t tree_class,
               [[maybe_unused]] t8_locidx_t lelement_id,
               const t8_scheme_c* scheme,
               [[maybe_unused]] const int is_family,
               [[maybe_unused]] const int num_elements,
               t8_element_t* elements[])
{
    const RefinementData* refinement_data = static_cast<const RefinementData*>(t8_forest_get_user_data(forest));
    const int level = scheme->element_get_level(tree_class, elements[0]);

    /* Do not exceed the defined  max level */
    if (level >= refinement_data->max_level)
    {
        return 0;
    }

    /* Otherwise, in the adaptive case, we refine along a circle yielding elements of several levels */
    double centroid[3];
    t8_forest_element_centroid(forest_from, which_tree, elements[0], centroid);
    const double distance = std::hypot(centroid[0] - 0.4, centroid[1] - 0.6, centroid[2] - refinement_data->z_center);
    return ((std::abs(distance - 0.25) < 0.5 / static_cast<double>(1 << level)) ? 1 : 0);
}

t8_forest_t
CreateForest(const TestCase& test_case, MPI_Comm comm)
{
    /* Construct the forest mesh from the supplied mesh case with a default scheme */
    t8_forest_t forest = t8_forest_new_uniform(CreateCmesh(test_case, comm), t8_scheme_new_default(), 0, 0, comm);

    if (test_case.mesh_case == MeshCase::HybridAdaptive)
    {
        const int max_ref_level = (test_case.dim == 3 ? 3 : 4);
        const double z_center = (test_case.dim == 3 ? 0.5 : 0.0);
        RefinementData refinement_data{test_case.mesh_case, max_ref_level, z_center};
        forest = t8_forest_new_adapt(forest, RefineCallback, 1, 0, &refinement_data);

        /* Partiton the refined mesh evenly */
        t8_forest_t partitioned_forest;
        t8_forest_init(&partitioned_forest);
        t8_forest_set_partition(partitioned_forest, forest, 0);
        t8_forest_commit(partitioned_forest);
        forest = partitioned_forest;
    }

    return forest;
}

/* Analytic test function. The point_idx distinguishes the data points within a single element */
inline double
TestVariable(const double x, const double y, const double z)
{
    constexpr double kTwoPi = 2.0 * std::numbers::pi;
    return std::sin(kTwoPi * x) * std::cos(kTwoPi * y) * std::cos(std::numbers::pi * z) + 0.5 * x + 0.05 * std::sin(3.0 * x);
}

/* The function iterates through all local trees and elements and applies the func on all data points
 * of each element. */
template<typename Func>
void
ForEachLocalDataPoint(t8_forest_t forest, Func&& func)
{
    const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(forest);

    for (t8_locidx_t tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
    {
        const t8_locidx_t num_elems_in_tree = t8_forest_get_tree_num_leaf_elements(forest, tree_idx);

        for (t8_locidx_t elem_idx{0}; elem_idx < num_elems_in_tree; ++elem_idx)
        {
            const t8_element_t* element = t8_forest_get_leaf_element_in_tree(forest, tree_idx, elem_idx);
            double centroid[3];
            t8_forest_element_centroid(forest, tree_idx, element, centroid);

            func(centroid);
        }
    }
}

template<typename T, int32_t DIM>
std::vector<T>
CreateTestData(t8_forest_t forest)
{
    std::vector<T> data;
    data.reserve(static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)));
    ForEachLocalDataPoint(forest, [&data](const double* centroid) {
        data.push_back(static_cast<T>(TestVariable(centroid[0], centroid[1], centroid[2])));
    });
    return data;
}

/* Create the global error domains utilizied during the compression */
inline std::vector<cmc::ErrorDomain>
CreateErrorDomains(const double rel_error = kRelError, const double abs_error = kAbsError)
{
    std::vector<cmc::ErrorDomain> error_domains;

    /* Create a relative error domain */
    cmc::ErrorDomain global_rel_error_domain(cmc::PermittedError(cmc::CompressionCriterion::RelativeErrorThreshold, rel_error), cmc::error_domain_fn::GeneralErrorCriterion);
    error_domains.push_back(global_rel_error_domain);

    /* Create an absolute error domain */
    cmc::ErrorDomain global_abs_error_domain(cmc::PermittedError(cmc::CompressionCriterion::AbsoluteErrorThreshold, abs_error), cmc::error_domain_fn::GeneralErrorCriterion);
    error_domains.push_back(global_abs_error_domain);

    return error_domains;
}

/* Gathers the data in global element order on rank 0 and writes it as <uint64 count><raw values> to a file 
 * in order to compare the decompression to the otrher output files */
template<typename T>
void
WriteGlobalData(const std::vector<T>& data, const std::string& output_file, MPI_Comm comm)
{
    int rank{0}, size{1};
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const int local_bytes = static_cast<int>(data.size() * sizeof(T));
    std::vector<int> counts(size), displacements(size);
    MPI_Gather(&local_bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);

    std::vector<char> global_data;
    if (rank == 0)
    {
        for (int idx{1}; idx < size; ++idx)
        {
            displacements[idx] = displacements[idx - 1] + counts[idx - 1];
        }
        global_data.resize(static_cast<size_t>(displacements.back()) + counts.back());
    }

    MPI_Gatherv(data.data(), local_bytes, MPI_BYTE, global_data.data(), counts.data(), displacements.data(), MPI_BYTE, 0, comm);

    if (rank == 0)
    {
        std::ofstream file(output_file, std::ios::binary | std::ios::trunc);
        const uint64_t num_values = global_data.size() / sizeof(T);
        file.write(reinterpret_cast<const char*>(&num_values), sizeof(num_values));
        file.write(global_data.data(), static_cast<std::streamsize>(global_data.size()));
    }
}

template<typename T, int32_t DIM>
int
RunCompression(const TestCase& test_case, const std::string& compressed_file, MPI_Comm comm)
{
    t8_forest_t forest = CreateForest(test_case, comm);
    std::vector<T> data = CreateTestData<T, DIM>(forest);

    /* Perform the compression */
    {
        cmc::par::lossy::multi_res::idw::CompressionVariable<T, DIM>
        variable("test_variable", forest, std::span<T>(data),CreateErrorDomains());
        variable.Compress();
        variable.WriteCompressedData(compressed_file);
    }

    t8_forest_unref(&forest);
    return 0;
}

template<typename T, int32_t DIM>
int
RunDecompression(const TestCase& test_case, const std::string& compressed_file, const std::string& output_file, MPI_Comm comm)
{
    int rank{0};
    MPI_Comm_rank(comm, &rank);

    /* Perform the decompression.
     * The cmesh and the scheme are taken over by the compressor's initial forest. */
    std::pair<t8_forest_t, std::vector<T>> result;
    {
        cmc::par::lossy::multi_res::idw::DecompressionVariable<T, DIM>
        variable(compressed_file, comm, CreateCmesh(test_case, comm), t8_scheme_new_default());
        variable.Decompress();
        result = variable.GetDecompressedData();
    }

    /* Get the decompressed forest */
    t8_forest_t forest = result.first;

    /* Get the decompressed data */
    const std::vector<T>& data = result.second;

    int64_t local_failures{0};
    double local_abs_max_error{0.0};
    double local_rel_max_error{0.0};

    const size_t expected_size = static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest));
    if (data.size() != expected_size)
    {
        cmc_msg("[rank ", rank, "] decompressed data has ", data.size(), " values; expected were ", expected_size, " values");
        ++local_failures;
    } else
    {
        /* Check whether the absolute and relative error bounds have been complied to */
        size_t value_idx{0};
        ForEachLocalDataPoint(forest, [&](const double* centroid) {
            const T expected = static_cast<T>(TestVariable(centroid[0], centroid[1], centroid[2]));
            const double abs_error = std::abs(static_cast<double>(data[value_idx]) - static_cast<double>(expected));
            double rel_error{+0.0};
            if (std::abs(static_cast<double>(expected)) > 1.e-32)
            {
                rel_error = abs_error / static_cast<double>(expected);
            }

            /* Define a small acceptable tolerance due to floating point arithemtic */
            const double abs_err_tolerance = kAbsError + 4.0 * std::numeric_limits<T>::epsilon() * std::max(1.0, std::abs(static_cast<double>(expected)));
            const double rel_err_tolerance = kRelError + 4.0 * std::numeric_limits<T>::epsilon() * std::max(1.0, std::abs(static_cast<double>(expected)));
            
            /* Check whether the compression has violated the error bounds */
            if (abs_error > abs_err_tolerance ||
                rel_error > rel_err_tolerance)
            {
                ++local_failures;
                cmc_msg("Error violation: Init: ",  expected, ", Decompr: ", data[value_idx], ", abs: ", abs_error, ", rel: ", rel_error);
            }

            /* Update the maximum error */
            local_abs_max_error = std::max(local_abs_max_error, abs_error);
            local_rel_max_error = std::max(local_rel_max_error, rel_error);

            ++value_idx;
        });
    }

    int64_t global_failures{0};
    double global_abs_max_error{0.0};
    double global_rel_max_error{0.0};
    MPI_Allreduce(&local_failures, &global_failures, 1, MPI_INT64_T, MPI_SUM, comm);
    MPI_Allreduce(&local_abs_max_error, &global_abs_max_error, 1, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(&local_rel_max_error, &global_rel_max_error, 1, MPI_DOUBLE, MPI_MAX, comm);

    /* The output file will be compared between different runs by the CMake tests */
    WriteGlobalData(data, output_file, comm);

    if (rank == 0)
    {
        cmc_msg("\tMax Abs. Error: ", global_abs_max_error, " (bound: ", kAbsError, ")\n",
                "\tMax Rel. Error: ", global_rel_max_error, " (bound: ", kRelError, ")\n",
                "\tNumber of Error Bound violations: ", global_failures);
    }

    /* Free the decomrpessed forest */
    t8_forest_unref(&forest);

    return (global_failures == 0 ? 0 : 1);
}

template<typename T, int32_t DIM>
int
Run(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    /* Run the compression for the supplied case */
    if (args[0] == "compress" && args.size() == 4)
    {
        return RunCompression<T, DIM>(test_case, args[3], comm);
    }

    /* Run the decompression for the supplied case */
    if (args[0] == "decompress" && args.size() == 5)
    {
        return RunDecompression<T, DIM>(test_case, args[3], args[4], comm);
    }

    throw std::invalid_argument("Invalid mode or number of arguments");
}


template<typename T>
int
DispatchDimension(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    if (test_case.dim == 2)
    {
        return Run<T, 2>(args, test_case, comm);
    }

    return Run<T, 3>(args, test_case, comm);
}

inline int
Dispatch(const std::vector<std::string>& args, MPI_Comm comm)
{
    if (args.size() < 4) {throw std::invalid_argument("Some Arguments are missing!");}
    const TestCase test_case = GetTestCase(args[1]);
    /* Create single precision floating point data */
    if (args[2] == "float") {return DispatchDimension<float>(args, test_case, comm);}
    /* Create double precision floating point data */
    if (args[2] == "double") {return DispatchDimension<double>(args, test_case, comm);}
    throw std::invalid_argument("An unsupported data type has been supplied: " + args[2]);
}

}

int
main(int argc, char** argv)
{
    /* Initialize cmc */
    cmc::CmcInitialize();
    
    int return_value{1};
    {
        MPI_Comm comm = MPI_COMM_WORLD;

        /* Try to perform the compression/decompression pipelines for the supplied cases */
        try
        {
            return_value = cmc::test::lossy::amr::Dispatch(std::vector<std::string>(argv + 1, argv + argc), comm);
        } catch (const std::exception& error)
        {
            cmc::cmc_err_msg("Error: ", error.what());
            return_value = 2;
        }

    }

    /* Finalize cmc */
    cmc::CmcFinalize();
    

    return return_value;
}
