/* A system test for the lossless multi-resolution compression with intra-element data.
 * The test are carried out (amongst others) on hybrid meshes and with 1,4 and 8 values 
 * per element. 
 *
 * The tests are carried out for the data types: float double int32_t int64_t uint32_t uint64_t
 * 
 * Usage:
 *   test_lossless_multi_res compress   <case> <datatype> <analytic|special> <values_per_elem> <compressed_file>
 *   test_lossless_multi_res decompress <case> <datatype> <analytic|special> <values_per_elem> <compressed_file> [output_file]
 *
 * Cases (default in 2D; for the three-dimensional variant "_3d" is appended, e.g. "hybrid_adaptive_3d"):
 *   single_tree_uniform   One tree (quad or hex), uniformly refined
 *   hybrid_uniform        Hybrid cmesh, uniformly refined
 *                         (2D: t8_cmesh_new_2D_hypercube_hybrid, 2 quads + 4 triangles;
 *                          3D: t8_cmesh_new_hypercube_hybrid, 6 tets + 6 prisms + 4 hexes)
 *   hybrid_adaptive       Hybrid cmesh, adaptively refined (elements of different levels)
 *   hybrid_root           Hybrid cmesh, level 0 only (no coarsening step, mixed element classes)
 *   many_trees_root       Many trees, level 0 only (no coarsening step)
 *   few_trees_root        Two trees, level 0 only (ranks without elements when run on more than 2 ranks)
 *
 * Data variants:
 *   analytic  An exemplary analytic function of the element centroid
 *   special   The same function, with roughly every 25th value replaced by a special/extreme value
 *             (float: NaN with payload, +/-inf, -0.0, smallest denormal, largest/lowest finite value;
 *              int32_t: INT32_MAX, INT32_MIN, -1, 0)
 *
 * values_per_elem: 1 or 4 (in 2D) / 8 (in 3D) for the intra-element compression
 *
 * The data only depends on the element centroids, not on the partitioning. The "decompress" checks that every
 * value is bit-identical to the original value. If an output file is given, it additionally writes the
 * decompressed data in the global element order to that file (which may be used for debugging).
 */

#include "amr/lossless/cmc_par_multi_res_extraction.hxx"
#include "amr/lossless/cmc_par_multi_res_decompression.hxx"

#include <t8.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_forest/t8_forest_geometrical.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>

#include <array>
#include <bit>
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

namespace cmc::test::lossless::multi_res
{

/* All tested meshes */
enum class MeshCase {SingleTreeUniform, HybridUniform, HybridAdaptive, HybridRoot, ManyTreesRoot, FewTreesRoot};

/* The selcetion of the data (whether to include extreme/special values or not) */
enum class DataVariant {Analytic, Special};

/* The test case collecting the configuration */
struct TestCase
{
    MeshCase mesh_case;
    int dim;
    DataVariant data_variant;
};

MeshCase
GetMeshCase(const std::string& name)
{
    if (name == "single_tree_uniform") {return MeshCase::SingleTreeUniform;}
    if (name == "hybrid_uniform") {return MeshCase::HybridUniform;}
    if (name == "hybrid_adaptive") {return MeshCase::HybridAdaptive;}
    if (name == "hybrid_root") {return MeshCase::HybridRoot;}
    if (name == "many_trees_root") {return MeshCase::ManyTreesRoot;}
    if (name == "few_trees_root") {return MeshCase::FewTreesRoot;}
    throw std::invalid_argument("An unnknown mesh case has been supplied: " + name);
}

DataVariant
GetDataVariant(const std::string& name)
{
    if (name == "analytic") {return DataVariant::Analytic;}
    if (name == "special") {return DataVariant::Special;}
    throw std::invalid_argument("An unknown data variant has been supplied: " + name);
}

/* A trailing "_3d" selects the three-dimensional variant of a case */
TestCase
GetTestCase(std::string name, const std::string& data_variant)
{
    const std::string suffix_3d{"_3d"};
    int dim{2};
    if (name.size() > suffix_3d.size() && name.ends_with(suffix_3d))
    {
        name.erase(name.size() - suffix_3d.size());
        dim = 3;
    }
    return TestCase{GetMeshCase(name), dim, GetDataVariant(data_variant)};
}

bool
IsRefinedCase(const MeshCase mesh_case)
{
    return (mesh_case == MeshCase::SingleTreeUniform ||
            mesh_case == MeshCase::HybridUniform ||
            mesh_case == MeshCase::HybridAdaptive);
}

bool
IsUniformCase(const MeshCase mesh_case)
{
    return (mesh_case == MeshCase::SingleTreeUniform || mesh_case == MeshCase::HybridUniform);
}

/* Maximum refinement level per test case.
 * The hybrid cmeshes start with more trees, since they are refined less */
int
GetMaxRefinementLevel(const TestCase& test_case)
{
    const bool is_hybrid = (test_case.mesh_case == MeshCase::HybridUniform || test_case.mesh_case == MeshCase::HybridAdaptive);
    if (test_case.dim == 2)
    {
        return (is_hybrid ? 3 : 4);
    }
    return (is_hybrid ? 2 : 3);
}


/* A unit square divided into nx * ny (* nz) trees based ont he dimensionality */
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

/* Compression and decompression must build exactly the same coarse mesh */
t8_cmesh_t
CreateCmesh(const TestCase& test_case, MPI_Comm comm)
{
    switch (test_case.mesh_case)
    {
        case MeshCase::SingleTreeUniform:
        {
            /* Choose correct eclass for test cases  */
            const t8_eclass_t eclass = (test_case.dim == 2 ? T8_ECLASS_QUAD : T8_ECLASS_HEX);
            t8_cmesh_t cmesh;
            t8_cmesh_init(&cmesh);
            t8_cmesh_new_hypercube(&cmesh, eclass, comm, 0, 0, 0);
            return cmesh;
        }
        case MeshCase::HybridUniform:
            [[fallthrough]];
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
        case MeshCase::ManyTreesRoot:
            if (test_case.dim == 2)
            {
                return CreateBrickCmesh(comm, 2, 12, 10, 0);
            } else if (test_case.dim == 3)
            {
                return CreateBrickCmesh(comm, 3, 6, 5, 4);
            }
            break;
        case MeshCase::FewTreesRoot:
            return CreateBrickCmesh(comm, test_case.dim, 2, 1, 1);
    }
    cmc::cmc_err_msg("The test case is not recognized!");
}

struct RefinementData
{
    bool refine_uniformly;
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
    if (refinement_data->refine_uniformly)
    {
        return 1;
    }

    /* Refine along a circle (2D) or a sphere (3D), which yields elements of several levels */
    double centroid[3];
    t8_forest_element_centroid(forest_from, which_tree, elements[0], centroid);
    const double distance = std::hypot(centroid[0] - 0.4, centroid[1] - 0.6, centroid[2] - refinement_data->z_center);
    return (std::abs(distance - 0.25) < 0.5 / static_cast<double>(1 << level)) ? 1 : 0;
}

t8_forest_t
CreateForest(const TestCase& test_case, MPI_Comm comm)
{
    t8_forest_t forest = t8_forest_new_uniform(CreateCmesh(test_case, comm), t8_scheme_new_default(), 0, 0, comm);

    if (IsRefinedCase(test_case.mesh_case))
    {
        const int max_ref_level = GetMaxRefinementLevel(test_case);
        const double z_center = (test_case.dim == 3 ? 0.5 : 0.0);
        RefinementData refinement_data{IsUniformCase(test_case.mesh_case), max_ref_level, z_center};

        /* Adapt the forest */
        forest = t8_forest_new_adapt(forest, RefineCallback, 1, 0, &refinement_data);

        /* Partition the refined froest mesh evenly */
        t8_forest_t partitioned_forest;
        t8_forest_init(&partitioned_forest);
        t8_forest_set_partition(partitioned_forest, forest, 0);
        t8_forest_commit(partitioned_forest);
        forest = partitioned_forest;
    }

    return forest;
}

/* The analytic test function. The value_idx distinguishes the values within an element */
double
TestVariable(const double x, const double y, const double z, const int value_idx)
{
    constexpr double kTwoPi = 2.0 * std::numbers::pi;
    return std::sin(kTwoPi * x) * std::cos(kTwoPi * y) * std::cos(std::numbers::pi * z) + 0.5 * x + 0.05 * std::sin(1.7 * value_idx + 3.0 * x);
}

/* Identifies an element by integers only (independent of the partitioning) */
struct ElementId
{
    t8_gloidx_t global_tree_id;
    int level;
    uint64_t linear_id;
};

/* Deterministic hash of a value from integer identifiers (global tree id, level and linear id) */
uint64_t
HashValue(const ElementId& element_id, const int value_idx)
{
    uint64_t h = static_cast<uint64_t>(element_id.global_tree_id) * 0x9E3779B97F4A7C15ull;
    h ^= element_id.linear_id + 0x632BE59BD9B4E019ull + (h << 6) + (h >> 2);
    h ^= ((static_cast<uint64_t>(element_id.level) << 32) | static_cast<uint32_t>(value_idx)) + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
    /* splitmix64 finalizer */
    h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
    h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
    return h ^ (h >> 31);
}

/* The original value of the data type under test */
template<typename T>
T
TestValue(const double* centroid, const ElementId& element_id, const int value_idx, const DataVariant data_variant)
{
    const double value = TestVariable(centroid[0], centroid[1], centroid[2], value_idx);

    /* For the special data variant, about every 25th value is replaced by a special/extreme value */
    const uint64_t h = (data_variant == DataVariant::Special ? HashValue(element_id, value_idx) : uint64_t{1});
    const bool use_special = (data_variant == DataVariant::Special &&
                              h % 25 == 0);

    /* In case of floating pont data, we insert some special values */
    if constexpr (std::is_same_v<T, float>)
    {
        constexpr std::array<uint32_t, 8> kSpecialValues{
            0x7FC12345u, /* quiet NaN */
            0xFFC00001u, /* negative quiet NaN */
            0x7F800000u, /* +inf */
            0xFF800000u, /* -inf */
            0x80000000u, /* -0.0 */
            0x00000001u, /* smallest denormal */
            0x7F7FFFFFu, /* largest finite value */
            0xFF7FFFFFu  /* lowest finite value */
        };

        if (use_special)
        {
            return std::bit_cast<float>(kSpecialValues[(h >> 8) % kSpecialValues.size()]);
        }

        return static_cast<float>(value);
    } else if constexpr (std::is_same_v<T, int32_t>)
    {
        /* In case of integer data, we also insert some extreme values */
        constexpr std::array<int32_t, 4> kSpecialValues{
            std::numeric_limits<int32_t>::max(),
            std::numeric_limits<int32_t>::min(),
            -1, 
            0
        };

        if (use_special)
        {
            return kSpecialValues[(h >> 8) % kSpecialValues.size()];
        }
        /* The itnerger data is transformed from the floating point values */
        return static_cast<int32_t>(std::lround(value * 1.0e6));
    } else if constexpr (std::is_same_v<T, int64_t>)
    {
        return static_cast<int64_t>(std::lround(value * 1.5e6));
    } else if constexpr (std::is_same_v<T, double>)
    {
        return value;
    } else if constexpr (std::is_same_v<T, uint32_t>)
    {
        return static_cast<uint32_t>(std::lround(std::fabs(value) * 1.0e6));
    } else if constexpr (std::is_same_v<T, uint64_t>)
    {
        return static_cast<uint64_t>(std::lround(std::fabs(value) * 1.5e6));
    }

    cmc::cmc_err_msg("An invalid data type is requested!");
    return T();
}

/* The function iterates through all local trees and elements and applies the func on all data points
 * of each element. */
template<int N, typename Func>
void
ForEachLocalValue(t8_forest_t forest, Func&& func)
{
    const t8_scheme_c* scheme = t8_forest_get_scheme(forest);

    const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(forest);

    for (t8_locidx_t tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
    {
        /* get the tree calss and the global id */
        const t8_eclass_t tree_class = t8_forest_get_tree_class(forest, tree_idx);
        const t8_gloidx_t global_tree_id = t8_forest_global_tree_id(forest, tree_idx);
        
        const t8_locidx_t num_elems_in_tree = t8_forest_get_tree_num_leaf_elements(forest, tree_idx);

        for (t8_locidx_t elem_idx{0}; elem_idx < num_elems_in_tree; ++elem_idx)
        {
            const t8_element_t* element = t8_forest_get_leaf_element_in_tree(forest, tree_idx, elem_idx);

            /* Compute the element's center */
            double centroid[3];
            t8_forest_element_centroid(forest, tree_idx, element, centroid);

            /* get the element's level */
            const int level = scheme->element_get_level(tree_class, element);
            const  t8_linearidx_t linear_id = scheme->element_get_linear_id(tree_class, element, level);

            /* Create the unique element's identifier for the hashing */
            const ElementId element_id{global_tree_id, level, static_cast<uint64_t>(linear_id)};

            for (int value_idx{0}; value_idx < N; ++value_idx)
            {
                func(centroid, element_id, value_idx);
            }
        }
    }
}

template<typename T, int N>
std::vector<T>
CreateTestData(t8_forest_t forest, const DataVariant data_variant)
{
    std::vector<T> data;
    data.reserve(static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)) * N);
    ForEachLocalValue<N>(forest, [&data, data_variant](const double* centroid, const ElementId& element_id, const int value_idx) {
        data.push_back(TestValue<T>(centroid, element_id, value_idx, data_variant));
    });
    return data;
}

/* The bit pattern of a value, so that the comparison is exact (also for -0.0 and NaN payloads) */
template<typename T>
uint64_t
TransformToUint64t(const T value)
{
    if constexpr (sizeof(T) == 4)
    {
        return std::bit_cast<uint32_t>(value);
    } else
    {
        static_assert(sizeof(T) == 8);
        return std::bit_cast<uint64_t>(value);
    }
}

/* For debugging , this function gathers the data in global element order on rank 0 and writes it to disk
 * as <uint64 count><raw values> */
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
        for (int idx{1}; idx < size; ++idx) {displacements[idx] = displacements[idx - 1] + counts[idx - 1];}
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

template<typename T, int DIM, int N>
int
RunCompression(const TestCase& test_case, const std::string& compressed_file, MPI_Comm comm)
{
    t8_forest_t forest = CreateForest(test_case, comm);
    std::vector<T> data = CreateTestData<T, N>(forest, test_case.data_variant);

    /* Perform the compression */
    {
        cmc::par::lossless::multi_res::CompressionVariableMultiData<T, DIM, N> variable(
            "test_variable", forest, std::span<T>(data)
        );
        variable.Compress();
        variable.WriteCompressedData(compressed_file);
    }

    t8_forest_unref(&forest);
    return 0;
}

template<typename T, int DIM, int N>
int
RunDecompression(const TestCase& test_case, const std::string& compressed_file, const std::string& output_file, MPI_Comm comm)
{
    int rank{0};
    MPI_Comm_rank(comm, &rank);

    /* Perform the decompression.
     * The cmesh and the scheme are taken over by the compressor's initial forest. */
    std::pair<t8_forest_t, std::vector<T>> result;
    {
        cmc::par::lossless::multi_res::DecompressionVariableMultiData<T, DIM, N> variable(
            compressed_file, comm, CreateCmesh(test_case, comm), t8_scheme_new_default()
        );
        variable.Decompress();
        result = variable.GetDecompressedData();
    }

    /* Get the decompressed forest */
    t8_forest_t forest = result.first;
    
    /* Get the decompressed data */
    const std::vector<T>& data = result.second;

    /* Expect N values per local element */
    int64_t local_failures{0};
    const size_t expected_size = static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)) * N;
    if (data.size() != expected_size)
    {
        cmc_msg("[rank ", rank, "] decompressed data has ", data.size(), " values; expected were ", expected_size, " values");
        ++local_failures;
    } else
    {
        /* Check whether every value has been recovered bit-identical to the original value */
        size_t idx{0};
        ForEachLocalValue<N>(forest, [&](const double* centroid, const ElementId& element_id, const int value_idx) {
            const T expected = TestValue<T>(centroid, element_id, value_idx, test_case.data_variant);
            if (TransformToUint64t(data[idx]) != TransformToUint64t(expected))
            {
                ++local_failures;
                cmc::cmc_msg("[rank ", rank, "] value ", idx, " (index in element ", value_idx, "): initial bits 0x",
                             std::hex, TransformToUint64t(data[idx]), ", expected bits 0x", TransformToUint64t(expected), std::dec);
            }
            ++idx;
        });
    }

    int64_t global_failures{0};
    MPI_Allreduce(&local_failures, &global_failures, 1, MPI_INT64_T, MPI_SUM, comm);

    int64_t global_num_values{0};
    const int64_t local_num_values = static_cast<int64_t>(data.size());
    MPI_Allreduce(&local_num_values, &global_num_values, 1, MPI_INT64_T, MPI_SUM, comm);

    /* Optional debugging output if a file has been specified */
    if (not output_file.empty())
    {
        WriteGlobalData(data, output_file, comm);
    }

    if (rank == 0)
    {
        cmc::cmc_msg("Number of Decompressed values: ", global_num_values, ", Mismatches: ", global_failures);
    }

    /* Free the decomrpessed forest */
    t8_forest_unref(&forest);
    
    return (global_failures == 0 ? 0 : 1);
}

/* Expected Argument positions:
 *  0 mode, 1 case, 2 type, 3 data variant, 4 values per element, 5 compressed file, 6 optional output file */
template<typename T, int DIM, int N>
int
Run(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    /* Run the compression for the supplied case */
    if (args[0] == "compress" && args.size() == 6)
    {
        return RunCompression<T, DIM, N>(test_case, args[5], comm);
    }

    /* Run the decompression for the supplied case */
    if (args[0] == "decompress" && (args.size() == 6 || args.size() == 7))
    {
        return RunDecompression<T, DIM, N>(test_case, args[5], (args.size() == 7 ? args[6] : std::string{}), comm);
    }

    throw std::invalid_argument("Invalid mode or number of arguments");
}

template<typename T, int DIM>
int
DispatchValuesPerElement(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    constexpr int kIntraValues = (DIM == 2 ? 4 : 8);
    const int values_per_elem = std::stoi(args[4]);

    if (values_per_elem == 1)
    {
        return Run<T, DIM, 1>(args, test_case, comm);
    }

    if (values_per_elem == kIntraValues)
    {
        return Run<T, DIM, kIntraValues>(args, test_case, comm);
    }

    throw std::invalid_argument("An unsupported number of values per element has been supplied" + args[4]);
}

template<typename T>
int
DispatchDimension(const std::vector<std::string>& args, const TestCase& test_case, MPI_Comm comm)
{
    if (test_case.dim == 2)
    {
        return DispatchValuesPerElement<T, 2>(args, test_case, comm);
    } else if (test_case.dim == 3)
    {
        return DispatchValuesPerElement<T, 3>(args, test_case, comm);
    }
    throw std::invalid_argument("An unsupported dimensionality has been supplied!");
}

int
Dispatch(const std::vector<std::string>& args, MPI_Comm comm)
{
    if (args.size() < 6)
    {
        throw std::invalid_argument("Expected: <compress|decompress> <case> <float|double|int32_t|int64_t|uint32_t|uint64_t> <analytic|special> <values_per_elem> <compressed_file> [output_file]");
    }
    const TestCase test_case = GetTestCase(args[1], args[3]);
    if (args[2] == "float") {return DispatchDimension<float>(args, test_case, comm);}
    if (args[2] == "double") {return DispatchDimension<double>(args, test_case, comm);}
    if (args[2] == "int32_t") {return DispatchDimension<int32_t>(args, test_case, comm);}
    if (args[2] == "int64_t") {return DispatchDimension<int64_t>(args, test_case, comm);}
    if (args[2] == "uint32_t") {return DispatchDimension<uint32_t>(args, test_case, comm);}
    if (args[2] == "uint64_t") {return DispatchDimension<uint64_t>(args, test_case, comm);}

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
        /* Try to perform the compression/decompression pipelines for the supplied cases */
        try
        {
            return_value = cmc::test::lossless::multi_res::Dispatch(std::vector<std::string>(argv + 1, argv + argc), MPI_COMM_WORLD);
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
