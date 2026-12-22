/* System test for the lossy multi-resolution IDW compression and decompression for Trixi-simulation-similar data.
 *
 * We test several cases differing in the underlying mesh and the data type of the variables.
 * Also variantions with different amounts of intra-element data, specified by the data amount
 * per element per dimension are tested.
 * 
 * Usage:
 *   cmc_par_trixi_lossy_idw_ompression compress   <case> <float|double> <1|2|4|5|6> <compressed_file>
 *   cmc_par_trixi_lossy_idw_ompression decompress <case> <float|double> <1|2|4|5|6> <compressed_file> <output_file>
 *
 * Mesh Cases:
 *   single_tree_uniform   One tree, uniformly refined to kMaxLevel (all leaf elements on kMaxLevel)
 *   single_tree_adaptive  One tree, adaptively refined (leaf elements on different levels)
 *   many_trees_root       Many trees, all leaf elements on level 0 only (no compression mesh hierarchy)
 *   few_trees_root        Two trees, all leaf element on level 0 only (yielding ranks without elements
 *                         if run with > 2 MPI ranks)
 *
 * The example data is an analytic function evaluated at the element centroids, so it does not depend
 * on the partitioning. The "decompress" checks the error bound and the data size on every rank and
 * writes the decompressed data in global element order to <output_file>. Comparing these files
 * between runs with different numbers of ranks detects rank-count-dependent errors bit-exactly.
 */

#include "cmc.hxx"
#include "test/cmc_test.hxx"
#include "amr/lossy/trixi/cmc_specf_par_multi_res_extraction_idw.hxx"
#include "amr/lossy/trixi/cmc_specf_par_multi_res_decompression_idw.hxx"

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

namespace cmc::test::lossy::trixi
{

constexpr float kAbsError = 1.0e-3;
constexpr float kRelError = 0.03;
constexpr int kMaxLevel = 4;

/* Define the supported mesh cases */
enum class MeshCase {SingleTreeUniform, SingleTreeAdaptive, ManyTreesRoot, FewTreesRoot};


/* Refinement level of the single-tree cases (2D: 256 elements, 3D: 512 elements) */
constexpr int
GetMaxRefinementLevelSingleTreeCase(const int dim)
{
    return (dim == 2 ? 4 : 3);
}

MeshCase
GetMeshCase(const std::string& name)
{
    if (name == "single_tree_uniform")
    {
        return MeshCase::SingleTreeUniform;
    }
    if (name == "single_tree_adaptive")
    {
        return MeshCase::SingleTreeAdaptive;
    }
    if (name == "many_trees_root")
    {
        return MeshCase::ManyTreesRoot;
    }
    if (name == "few_trees_root")
    {
        return MeshCase::FewTreesRoot;
    }
    cmc::cmc_err_msg("The supplied mesh case is unknown!");
}

/* A unit square divided into nx * ny (* nz) trees */
t8_cmesh_t
CreateBrickCmesh(MPI_Comm comm, const int dim, const int nx, const int ny, [[maybe_unused]] const int nz)
{
    /* Corner vertices of the square or sphere in t8code's vertex order.
     * In 2D only the first twelve coordinates are of relevance */
    const double boundary[24] = {0.0, 0.0, 0.0,
                                 1.0, 0.0, 0.0,
                                 0.0, 1.0, 0.0,
                                 1.0, 1.0, 0.0,
                                 0.0, 0.0, 1.0,
                                 1.0, 0.0, 1.0,
                                 0.0, 1.0, 1.0,
                                 1.0, 1.0, 1.0};

    /* Create a new cmesh */
    t8_cmesh_t cmesh;
    t8_cmesh_init(&cmesh);

    /* Create the padded hypercube as a cmesh */
    if (dim == 2)
    {
        t8_cmesh_new_hypercube_pad (cmesh, T8_ECLASS_QUAD, comm, boundary, nx, ny, 0, 0);
    } else if (dim == 3)
    {
        t8_cmesh_new_hypercube_pad (cmesh, T8_ECLASS_HEX, comm, boundary, nx, ny, nz, 0);
    }

    return cmesh;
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

/* Compression and decompression must build exactly the same coarse mesh */
t8_cmesh_t
CreateCmesh(const TestCase& test_case, MPI_Comm comm)
{
    /* Choose correct eclass */
    const t8_eclass_t eclass = (test_case.dim == 2 ? T8_ECLASS_QUAD : T8_ECLASS_HEX);

    switch (test_case.mesh_case)
    {
        case MeshCase::SingleTreeUniform:
            [[fallthrough]];
        case MeshCase::SingleTreeAdaptive:
        {
            t8_cmesh_t cmesh;
            t8_cmesh_init(&cmesh);
            t8_cmesh_new_hypercube(&cmesh, eclass, comm, 0, 0, 0);
            return cmesh;
        }
        case MeshCase::ManyTreesRoot:
            if (test_case.dim == 2)
            {
                return CreateBrickCmesh(comm, test_case.dim, 12, 10, 0);
            } else if (test_case.dim == 3)
            {
                return CreateBrickCmesh(comm, test_case.dim, 6, 5, 4);
            }
            break;
        case MeshCase::FewTreesRoot:
            return CreateBrickCmesh(comm, test_case.dim , 2, 1, 1);
    }
    cmc::cmc_err_msg("The supplied mesh case is not supported!");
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

    /* In case of a uniform tree, we always refine if the max level is not reached*/
    if (refinement_data->mesh_case == MeshCase::SingleTreeUniform)
    {
        return 1;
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

    if (test_case.mesh_case == MeshCase::SingleTreeUniform || test_case.mesh_case == MeshCase::SingleTreeAdaptive)
    {
        const int max_ref_level = GetMaxRefinementLevelSingleTreeCase(test_case.dim);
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
TestVariable(const double x, const double y, const double z, const int point_idx)
{
    constexpr double kTwoPi = 2.0 * std::numbers::pi;
    return std::sin(kTwoPi * x) * std::cos(kTwoPi * y) * std::cos(std::numbers::pi * z) + 0.5 * x + 0.05 * std::sin(1.7 * point_idx + 3.0 * x);
}

/* The function iterates through all local trees and elements and applies the func on all data points
 * of each element. */
template<int kNumDataPerElem, typename Func>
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

            for (int point_idx{0}; point_idx < kNumDataPerElem; ++point_idx)
            {
                func(centroid, point_idx);
            }
        }
    }
}

constexpr int
IntegerPow(const int base, const int exponent)
{
    int result{1};
    for (int idx{0}; idx < exponent; ++idx) {result *= base;}
    return result;
}

template<typename T, int32_t DIM, int32_t N>
std::vector<T>
CreateTestData(t8_forest_t forest)
{
    constexpr int kNumDataPerElem = IntegerPow(N, DIM);
    std::vector<T> data;
    data.reserve(static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)) * kNumDataPerElem);
    ForEachLocalDataPoint<kNumDataPerElem>(forest, [&data](const double* centroid, const int point_idx) {
        data.push_back(static_cast<T>(TestVariable(centroid[0], centroid[1], centroid[2], point_idx)));
    });
    return data;
}

/* Wihtin this test, we utilize equdistant reference points in [-1, 1]^2 where x varies the fatest */
template<int32_t DIM, int32_t N>
std::vector<cmc::util::idw::Coordinate<DIM>>
CreateReferenceCoordinates()
{
    constexpr int kNumZPoints = (DIM == 3 ? N : 1);
    constexpr int kNumDataPerElem = IntegerPow(N, DIM);

    std::vector<cmc::util::idw::Coordinate<DIM>> coords(kNumDataPerElem);
    using CoordType = std::remove_cvref_t<decltype(coords[0].coordinates[0])>;
    for (int k{0}; k < kNumZPoints; ++k)
    {
        for (int j{0}; j < N; ++j)
        {
            for (int i{0}; i < N; ++i)
            {
                auto& coordinate = coords[(k * N + j) * N + i];
                coordinate.coordinates[0] = static_cast<CoordType>(N == 1 ? 0.0 : -1.0 + 2.0 * i / (N - 1));
                coordinate.coordinates[1] = static_cast<CoordType>(N == 1 ? 0.0 : -1.0 + 2.0 * j / (N - 1));
                if constexpr (DIM == 3)
                {
                    coordinate.coordinates[2] = static_cast<CoordType>(N == 1 ? 0.0 : -1.0 + 2.0 * k / (N - 1));
                }
            }
        }
    }
    return coords;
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

template<typename T, int32_t DIM, int32_t N>
int
RunCompression(const TestCase& test_case, const std::string& compressed_file, MPI_Comm comm)
{
    t8_forest_t forest = CreateForest(test_case, comm);
    std::vector<T> data = CreateTestData<T, DIM, N>(forest);

    /* Perform the compression */
    {
        cmc::par::lossy::multi_res::idw::trixi::CompressionVariableMultiData<T, DIM, N>
        variable("test_variable", forest, std::span<T>(data),
                 CreateErrorDomains(), CreateReferenceCoordinates<DIM, N>());
        variable.Compress();
        variable.WriteCompressedData(compressed_file);
    }

    t8_forest_unref(&forest);
    return 0;
}

template<typename T, int32_t DIM, int32_t N>
int
RunDecompression(const TestCase& test_case, const std::string& compressed_file, const std::string& output_file, MPI_Comm comm)
{
    constexpr int kNumDataPerElem = IntegerPow(N, DIM);

    int rank{0};
    MPI_Comm_rank(comm, &rank);

    /* Perform the decompression.
     * The cmesh and the scheme are taken over by the compressor's initial forest. */
    std::pair<t8_forest_t, std::vector<T>> result;
    {
        cmc::par::lossy::multi_res::idw::trixi::DecompressionVariableMultiData<T, DIM, N>
        variable(compressed_file, comm, CreateCmesh(test_case, comm), t8_scheme_new_default());
        variable.Decompress();
        result = variable.GetDecompressedData();
    }

    /* Get the decompressed forest */
    t8_forest_t forest = result.first;

    /* Get the decompressed data */
    const std::vector<T>& data = result.second;

    int64_t local_failures{0};
    int64_t local_strict_failures{0};
    double local_abs_max_error{0.0};
    double local_rel_max_error{0.0};

    /* Expect N^DIM values per local element */
    const size_t expected_size = static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)) * kNumDataPerElem;
    if (data.size() != expected_size)
    {
        cmc_msg("[rank ", rank, "] decompressed data has ", data.size(), " values; expected were ", expected_size, " values");
        ++local_failures;
    } else
    {
        /* Check whether the absolute and relative error bounds have been complied to */
        size_t value_idx{0};
        ForEachLocalDataPoint<kNumDataPerElem>(forest, [&](const double* centroid, const int point_idx) {
            const T expected = static_cast<T>(TestVariable(centroid[0], centroid[1], centroid[2], point_idx));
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

            /* Check if the strict bounds have been violated; if the kEnforceStrictErrorBoundChecking is activated,
             * the bounds should be complied to (if the compression and decompression has been performed on the same system) */
            if (abs_error > kAbsError ||
                rel_error > kRelError)
            {
                ++local_strict_failures;
                cmc_msg("Strict error bound violation: Init: ",  expected, ", Decompr: ", data[value_idx], ", abs: ", abs_error, ", rel: ", rel_error);
            }

            /* Update the maximum error */
            local_abs_max_error = std::max(local_abs_max_error, abs_error);
            local_rel_max_error = std::max(local_rel_max_error, rel_error);

            ++value_idx;
        });
    }

    int64_t global_failures{0};
    int64_t global_strict_failures{0};

    double global_abs_max_error{0.0};
    double global_rel_max_error{0.0};
    MPI_Allreduce(&local_failures, &global_failures, 1, MPI_INT64_T, MPI_SUM, comm);
    MPI_Allreduce(&local_strict_failures, &global_strict_failures, 1, MPI_INT64_T, MPI_SUM, comm);
    MPI_Allreduce(&local_abs_max_error, &global_abs_max_error, 1, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(&local_rel_max_error, &global_rel_max_error, 1, MPI_DOUBLE, MPI_MAX, comm);

    /* The output file will be compared between different runs by the CMake tests */
    WriteGlobalData(data, output_file, comm);

    if (rank == 0)
    {
        cmc_msg("\tMax Abs. Error: ", global_abs_max_error, " (bound: ", kAbsError, ")\n",
                "\tMax Rel. Error: ", global_rel_max_error, " (bound: ", kRelError, ")\n",
                "\tNumber of Error Bound violations (with tolerance): ", global_failures,
                "\tNumber of Strict Error Bound violations (without tolerance): ", global_strict_failures);
    }

    /* Free the decomrpessed forest */
    t8_forest_unref(&forest);

    return (global_strict_failures == 0 ? 0 : 1);
}

template<typename T, int32_t DIM, int32_t N>
int
Run(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    /* Run the compression for the supplied case */
    if (args[0] == "compress" && args.size() == 5)
    {
        return RunCompression<T, DIM, N>(test_case, args[4], comm);
    }

    /* Run the decompression for the supplied case */
    if (args[0] == "decompress" && args.size() == 6)
    {
        return RunDecompression<T, DIM, N>(test_case, args[4], args[5], comm);
    }

    throw std::invalid_argument("Invalid mode or number of arguments");
}

template<typename T, int32_t DIM>
inline int
DispatchPointsPerDim(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    /* Run the compression with one data value per element */
    if (args[3] == "1") {return Run<T, DIM, 1>(args, test_case, comm);}
    /* Run the compression with two data values per element */
    if (args[3] == "2") {return Run<T, DIM, 2>(args, test_case, comm);}
    /* Run the compression with four data values per element (specialization) */
    if (args[3] == "4") {return Run<T, DIM, 4>(args, test_case, comm);}
    /* Run the general multi-stage compression with five data values per element (no specialization) */
    if (args[3] == "5") {return Run<T, DIM, 5>(args, test_case, comm);}
    /* Run the compression with six data values per element (specialization) */
    if (args[3] == "6") {return Run<T, DIM, 6>(args, test_case, comm);}

    throw std::invalid_argument("An unsupported number of points per dimension per element has been supplied: " + args[3]);
}

template<typename T>
int
DispatchDimension(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    if (test_case.dim == 2)
    {
        return DispatchPointsPerDim<T, 2>(args, test_case, comm);
    }

    return DispatchPointsPerDim<T, 3>(args, test_case, comm);
}

inline int
Dispatch(const std::vector<std::string>& args, MPI_Comm comm)
{
    if (args.size() < 5) {throw std::invalid_argument("Some Arguments are missing!");}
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
            return_value = cmc::test::lossy::trixi::Dispatch(std::vector<std::string>(argv + 1, argv + argc), comm);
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
