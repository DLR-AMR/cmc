/* A system test for the mesh compression and decompression.
 *
 * For every cmesh constructor in t8code's t8_cmesh_examples.h, a uniform and an adaptive forest is built,
 * compressed with one number of MPI ranks and decompressed with another. The decompressed mesh has to be
 * identical to the original mesh: same global trees, and the same elements (element class, level, linear id)
 * in the same global order. There is no data attached to the elements.
 *
 * Usage:
 *   cmc_par_amr_mesh_compression list
 *   cmc_par_amr_mesh_compression compress   <case> <uniform|adaptive> <compressed_file>
 *   cmc_par_amr_mesh_compression decompress <case> <uniform|adaptive> <compressed_file>
 */

#include "cmc.hxx"
#include "test/cmc_test.hxx"
#include "cmc_amr_mesh_compression.hxx"

#include <t8.h>
#include <t8_cmesh/t8_cmesh.h>
#include <t8_cmesh/t8_cmesh_examples.h>
#include <t8_forest/t8_forest_general.h>
#include <t8_schemes/t8_scheme.h>
#include <t8_schemes/t8_scheme.hxx>
#include <t8_schemes/t8_default/t8_default.hxx>
#include <p4est_connectivity.h>
#include <p8est_connectivity.h>
#include <sc.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

/* Refinement specification describes how the forest is built from the cmesh.
 * Everything only depends on global tree ids and element linear ids, so it is independent of the
 * partitioning and works for every geometry. */
struct RefinementInfo
{
    int uniform_level{0};  /* Every element is refined at least to this level */
    int max_level{0};      /* Adaptive refinement beyond the uniform level stops at this level */
    bool adaptive{false};  /* If true, elements between uniform_level and max_level are refined somehow */
};

/* Deterministic hash of an element (independent of the partitioning and reproducible setting) */
uint64_t
HashElement(const t8_gloidx_t global_tree_id, const uint64_t linear_id, const int level)
{
    uint64_t h = static_cast<uint64_t>(global_tree_id) * 0x9E3779B97F4A7C15ull ^ (linear_id + 0x632BE59BD9B4E019ull) ^ (static_cast<uint64_t>(level) << 56);
    /* splitmix64 finalizer */
    h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
    h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
    return h ^ (h >> 31);
}

int
RefineCallback(t8_forest_t forest, t8_forest_t forest_from, t8_locidx_t which_tree, const t8_eclass_t tree_class,
               [[maybe_unused]] t8_locidx_t lelement_id, const t8_scheme_c* scheme, [[maybe_unused]] const int is_family,
               [[maybe_unused]] const int num_elements, t8_element_t* elements[])
{
    const RefinementInfo* refine_info = static_cast<const RefinementInfo*>(t8_forest_get_user_data(forest));
    const int level = scheme->element_get_level(tree_class, elements[0]);

    if (level < refine_info->uniform_level)
    {
        return 1;
    }
    
    if (not refine_info->adaptive || level >= refine_info->max_level)
    {
        return 0;
    }

    /* Refine roughly every third element, on every level again. This yields several levels next to each other */
    const t8_gloidx_t global_tree_id = t8_forest_global_tree_id(forest_from, which_tree);
    const uint64_t linear_id = static_cast<uint64_t>(scheme->element_get_linear_id(tree_class, elements[0], level));
    return (HashElement(global_tree_id, linear_id, level) % 3 == 0) ? 1 : 0;
}

/* Builds the forest from a committed cmesh. The forest takes ownership of cmesh and scheme. */
t8_forest_t
BuildForest(t8_cmesh_t cmesh, const t8_scheme_c* scheme, const RefinementInfo& refine_info, MPI_Comm comm)
{
    t8_forest_t forest = t8_forest_new_uniform(cmesh, scheme, 0, 0, comm);

    if (refine_info.uniform_level > 0 || refine_info.adaptive)
    {
        RefinementInfo refinement_refine_info = refine_info;
        forest = t8_forest_new_adapt(forest, RefineCallback, 1, 0, &refinement_refine_info);

        /* Partition the refined mesh evenly */
        t8_forest_t partitioned_forest;
        t8_forest_init(&partitioned_forest);
        t8_forest_set_partition(partitioned_forest, forest, 0);
        t8_forest_commit(partitioned_forest);
        forest = partitioned_forest;
    }

    return forest;
}

using CmeshBuilder = std::function<void(t8_cmesh_t* pcmesh, MPI_Comm comm)>;

struct MeshCase
{
    std::string name;
    int dim;
    int base_level;
    CmeshBuilder build;
};

/* The package id required for t8_cmesh_new_row_of_cubes (must be neither the t8 nor the sc package id) */
int
TestPackageId()
{
    static const int package_id = sc_package_register(nullptr, SC_LP_DEFAULT, "cmc_mesh_test", "cmc mesh compression test");
    return package_id;
}

/* Unit square/cube corners in t8code's vertex order */
constexpr double kUnitBoundary[24] = {0.0, 0.0, 0.0,  
                                      1.0, 0.0, 0.0, 
                                      0.0, 1.0, 0.0, 
                                      1.0, 1.0, 0.0,
                                      0.0, 0.0, 1.0, 
                                      1.0, 0.0, 1.0, 
                                      0.0, 1.0, 1.0, 
                                      1.0, 1.0, 1.0};

/* Default uniform level per dimension */
int
GetDefaultBaseLevel(const int dim)
{
    /* Assign an initial refinement level for each dimension */
    switch (dim)
    {
        case 0: return 2;
        case 1: return 4;
        case 2: return 2;
        case 3: return 1;
        default: return 1;
    }
}

int
GetEclassDim(const t8_eclass_t eclass)
{
    return t8_eclass_to_dimension[eclass];
}

std::string
GetEclassName(const t8_eclass_t eclass)
{
    switch (eclass)
    {
        case T8_ECLASS_VERTEX: return "vertex";
        case T8_ECLASS_LINE: return "line";
        case T8_ECLASS_QUAD: return "quad";
        case T8_ECLASS_TRIANGLE: return "triangle";
        case T8_ECLASS_HEX: return "hex";
        case T8_ECLASS_TET: return "tet";
        case T8_ECLASS_PRISM: return "prism";
        case T8_ECLASS_PYRAMID: return "pyramid";
        default: throw std::logic_error("An unknown element class appeared!");
    }
}

std::vector<MeshCase>
GetAllMeshCases()
{
    std::vector<MeshCase> cases;
    const auto add = [&cases](const std::string& name, const int dim, const CmeshBuilder& build)
    {
        cases.push_back(MeshCase{name, dim, GetDefaultBaseLevel(dim), build});
    };

    constexpr t8_eclass_t kAllEClasses[] = {//T8_ECLASS_VERTEX,
                                           T8_ECLASS_LINE,
                                           T8_ECLASS_QUAD,
                                           T8_ECLASS_TRIANGLE,
                                           T8_ECLASS_HEX,
                                           T8_ECLASS_TET,
                                           T8_ECLASS_PRISM,
                                           T8_ECLASS_PYRAMID};

    /* One tree of each element class */
    for (const t8_eclass_t eclass : kAllEClasses)
    {
        add("from_class_" + GetEclassName(eclass), GetEclassDim(eclass),
            [eclass](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_from_class(*c, eclass, comm);});
    }

    /* Create hypercube of each element class */
    for (const t8_eclass_t eclass : kAllEClasses)
    {
        add("hypercube_" + GetEclassName(eclass), GetEclassDim(eclass),
            [eclass](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hypercube(c, eclass, comm, 0, 0, 0);});
    }
    /* Create periodic hypercubes for quad and hex */
    for (const t8_eclass_t eclass : {T8_ECLASS_QUAD, T8_ECLASS_HEX})
    {
        add("hypercube_periodic_" + GetEclassName(eclass), GetEclassDim(eclass),
            [eclass](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hypercube(c, eclass, comm, 0, 0, 1);});
    }

    /* Hypercube divided into several sub-hypercubes */
    for (const t8_eclass_t eclass : {T8_ECLASS_LINE, T8_ECLASS_QUAD, T8_ECLASS_TRIANGLE, T8_ECLASS_HEX, T8_ECLASS_TET, T8_ECLASS_PRISM})
    {
        add("hypercube_pad_" + GetEclassName(eclass), GetEclassDim(eclass), [eclass](t8_cmesh_t* c, MPI_Comm comm) {
            const int dim = t8_eclass_to_dimension[eclass];
            t8_cmesh_new_hypercube_pad(*c, eclass, comm, kUnitBoundary, 3, (dim >= 2 ? 2 : 0), (dim == 3 ? 2 : 0), 0);
        });
    }
    for (const t8_eclass_t eclass : {T8_ECLASS_QUAD, T8_ECLASS_HEX})
    {
        add("hypercube_pad_ext_periodic_" + GetEclassName(eclass), GetEclassDim(eclass), [eclass](t8_cmesh_t* c, MPI_Comm comm) {
            const int dim = t8_eclass_to_dimension[eclass];
            t8_cmesh_new_hypercube_pad_ext(*c, eclass, comm, kUnitBoundary, 3, 2, (dim == 3 ? 2 : 0), 1, 1, (dim == 3 ? 1 : 0), 0, 0, 0);
        });
    }

    /* Hybrid hypercubes */
    add("hypercube_hybrid", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hypercube_hybrid(*c, comm, 0);});
    add("hypercube_hybrid_periodic", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hypercube_hybrid(*c, comm, 1);});
    //add("hypercube_hybrid_ext_bc", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hypercube_hybrid_ext(*c, comm, 0, 1);});
    add("hypercube_hybrid_2D", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_2D_hypercube_hybrid(*c, comm);});

    /* Periodic meshes */
    for (const int dim : {1, 2, 3})
    {
        add("periodic_" + std::to_string(dim) + "d", dim, [dim](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_periodic(*c, comm, dim);});
    }
    add("periodic_tri", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_periodic_tri(*c, comm);});
    add("periodic_hybrid", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_periodic_hybrid(*c, comm);});
    add("periodic_line_more_trees", 1, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_periodic_line_more_trees(*c, comm);});

    /* Many trees of the same class */
    for (const t8_eclass_t eclass : {T8_ECLASS_TRIANGLE, T8_ECLASS_HEX})
    {
        add("bigmesh_" + GetEclassName(eclass), GetEclassDim(eclass), [eclass](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_bigmesh(*c, eclass, 20, comm);});
    }

    /* Special shapes and orientations */
    add("line_zigzag", 1, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_line_zigzag(*c, comm);});
    add("prism_cake", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prism_cake(*c, comm, 6);});
    add("prism_deformed", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prism_deformed(*c, comm);});
    add("pyramid_deformed", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_pyramid_deformed(*c, comm);});
    add("prism_cake_funny_oriented", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prism_cake_funny_oriented(*c, comm);});
    add("prism_geometry", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prism_geometry(*c, comm);});
    add("tet_orientation_test", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_tet_orientation_test(*c, comm);});
    add("hybrid_gate", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hybrid_gate(*c, comm);});
    add("hybrid_gate_deformed", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_hybrid_gate_deformed(*c, comm);});
    add("full_hybrid", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_full_hybrid(*c, comm);});
    add("pyramid_cake", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_pyramid_cake(*c, comm, 4);});
    add("long_brick_pyramid", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_long_brick_pyramid(*c, comm, 3);});
    add("row_of_cubes", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_row_of_cubes(*c, 4, 0, 0, comm, TestPackageId());});

    /* Bricks (the global mesh does not depend on the number of ranks) */
    add("brick_2d", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_brick_2d(*c, 3, 2, 0, 0, comm);});
    add("brick_2d_periodic", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_brick_2d(*c, 3, 2, 1, 1, comm);});
    add("brick_3d", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_brick_3d(*c, 3, 2, 2, 0, 0, 0, comm);});
    add("brick_3d_periodic", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_brick_3d(*c, 3, 2, 2, 1, 1, 1, comm);});

    /* Curved geometries */
    add("quadrangulated_disk", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_quadrangulated_disk(*c, 1.0, comm);});
    add("triangulated_spherical_surface_octahedron", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_triangulated_spherical_surface_octahedron(*c, 1.0, comm);});
    add("triangulated_spherical_surface_icosahedron", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_triangulated_spherical_surface_icosahedron(*c, 1.0, comm);});
    add("triangulated_spherical_surface_cube", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_triangulated_spherical_surface_cube(*c, 1.0, comm);});
    add("quadrangulated_spherical_surface", 2, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_quadrangulated_spherical_surface(*c, 1.0, comm);});
    add("prismed_spherical_shell_octahedron", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prismed_spherical_shell_octahedron(*c, 1.0, 0.2, 1, 1, comm);});
    add("prismed_spherical_shell_icosahedron", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_prismed_spherical_shell_icosahedron(*c, 1.0, 0.2, 1, 1, comm);});
    add("cubed_spherical_shell", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_cubed_spherical_shell(*c, 1.0, 0.2, 2, 1, comm);});
    add("cubed_sphere", 3, [](t8_cmesh_t* c, MPI_Comm comm) {t8_cmesh_new_cubed_sphere(*c, 1.0, comm);});

    /* From p4est/p8est connectivities (the connectivity is copied, so it is destroyed afterwards) */
    //add("from_p4est_star", 2, [](t8_cmesh_t* c, MPI_Comm comm) {
    //    p4est_connectivity_t* conn = p4est_connectivity_new_star();
    //    t8_cmesh_new_from_p4est(*c, conn, comm, 0);
    //    p4est_connectivity_destroy(conn);
    //});
    //add("from_p8est_rotcubes", 3, [](t8_cmesh_t* c, MPI_Comm comm) {
    //    p8est_connectivity_t* conn = p8est_connectivity_new_rotcubes();
    //    t8_cmesh_new_from_p8est(*c, conn, comm, 0);
    //    p8est_connectivity_destroy(conn);
    //});

    return cases;
}

const MeshCase&
GetMeshCase(const std::vector<MeshCase>& cases, const std::string& name)
{
    for (const MeshCase& mesh_case : cases)
    {
        if (mesh_case.name == name)
        {
            return mesh_case;
        }
    }

    throw std::invalid_argument("An unknown mesh case: has been supplied: " + name + " (see 'test_mesh_compression list') for more information!");
}

RefinementInfo
CreateRefinementInfo(const MeshCase& mesh_case, const std::string& variation)
{
    if (variation == "uniform")
    {
        return RefinementInfo{mesh_case.base_level + 1, mesh_case.base_level + 1, false};
    }

    if (variation == "adaptive")
    {
        return RefinementInfo{mesh_case.base_level, mesh_case.base_level + 2, true};
    }

    throw std::invalid_argument("An unknown mesh variation has been supplied: " + variation);
}

/* Compression and decompression must build exactly the same coarse mesh */
t8_cmesh_t
CreateCmesh(const MeshCase& mesh_case, MPI_Comm comm)
{
    /* Initialize the cmesh */
    t8_cmesh_t cmesh;
    t8_cmesh_init(&cmesh);

    /* Build the corresponding cmesh */
    mesh_case.build(&cmesh, comm);
    return cmesh;
}

/* Perform the compression of forest mesh */
void
CompressMesh(t8_forest_t mesh, const std::string& file_name)
{
    /* Define the mesh compressor */
    cmc::mesh::Compressor mesh_compressor(mesh);

    /* Compress */
    mesh_compressor.CompressMeshStructure();

    /* Write the encoded data */
    mesh_compressor.WriteCompressedMeshStructure(file_name);
}

/* Perform the decompression from the compressed file under the supplied communicator */
t8_forest_t
DecompressMesh(const std::string& file_name, t8_cmesh_t cmesh,
               const t8_scheme_c* scheme, MPI_Comm comm)
{
    /* Define the mesh decompressor */
    cmc::mesh::Decompressor mesh_decompressor(file_name, comm, cmesh, scheme);

    /* Decompress the mesh */
    t8_forest_t reconstructed_mesh = mesh_decompressor.ReconstructMesh();

    return reconstructed_mesh;
}

/* Identifies an element uniquely within the global mesh */
struct ElementKey
{
    int64_t global_tree_id;
    int32_t eclass;
    int32_t level;
    uint64_t linear_id;

    bool operator==(const ElementKey&) const = default;
};

std::vector<ElementKey>
LocalElementKeys(t8_forest_t forest)
{
    const t8_scheme_c* scheme = t8_forest_get_scheme(forest);
    std::vector<ElementKey> keys;
    keys.reserve(static_cast<size_t>(t8_forest_get_local_num_leaf_elements(forest)));

    const t8_locidx_t num_local_trees = t8_forest_get_num_local_trees(forest);
    for (t8_locidx_t tree_idx{0}; tree_idx < num_local_trees; ++tree_idx)
    {
        const t8_eclass_t tree_class = t8_forest_get_tree_class(forest, tree_idx);
        const t8_gloidx_t global_tree_id = t8_forest_global_tree_id(forest, tree_idx);
        const t8_locidx_t num_elems_in_tree = t8_forest_get_tree_num_leaf_elements(forest, tree_idx);
        for (t8_locidx_t elem_idx{0}; elem_idx < num_elems_in_tree; ++elem_idx)
        {
            const t8_element_t* element = t8_forest_get_leaf_element_in_tree(forest, tree_idx, elem_idx);
            const int level = scheme->element_get_level(tree_class, element);
            keys.push_back(ElementKey{static_cast<int64_t>(global_tree_id), static_cast<int32_t>(tree_class), static_cast<int32_t>(level),
                                      static_cast<uint64_t>(scheme->element_get_linear_id(tree_class, element, level))});
        }
    }
    return keys;
}

/* Gathers the element keys of all ranks in global order on rank 0 (empty on the other ranks) */
std::vector<ElementKey>
GatherElementKeys(t8_forest_t forest, MPI_Comm comm)
{
    int rank{0}, size{1};
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    const std::vector<ElementKey> local_keys = LocalElementKeys(forest);
    const int local_bytes = static_cast<int>(local_keys.size() * sizeof(ElementKey));
    std::vector<int> counts(size), displacements(size);
    MPI_Gather(&local_bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);

    std::vector<ElementKey> global_keys;
    if (rank == 0)
    {
        for (int idx{1}; idx < size; ++idx) {displacements[idx] = displacements[idx - 1] + counts[idx - 1];}
        global_keys.resize((static_cast<size_t>(displacements.back()) + counts.back()) / sizeof(ElementKey));
    }
    MPI_Gatherv(local_keys.data(), local_bytes, MPI_BYTE, global_keys.data(), counts.data(), displacements.data(), MPI_BYTE, 0, comm);
    return global_keys;
}

std::string
KeyToString(const ElementKey& key)
{
    std::ostringstream out;
    out << "(tree " << key.global_tree_id << ", class " << key.eclass << ", level " << key.level << ", linear id " << key.linear_id << ")";
    return out.str();
}

/* Returns the number of differences (evaluated on rank 0, broadcast to all ranks) */
int64_t
CompareForests(t8_forest_t original, t8_forest_t decompressed, MPI_Comm comm)
{
    int rank{0};
    MPI_Comm_rank(comm, &rank);

    int64_t num_differences{0};
    if (t8_forest_get_num_global_trees(original) != t8_forest_get_num_global_trees(decompressed))
    {
        if (rank == 0) {cmc::cmc_err_msg("Different number of global trees");}
        ++num_differences;
    }

    const std::vector<ElementKey> original_keys = GatherElementKeys(original, comm);
    const std::vector<ElementKey> decompressed_keys = GatherElementKeys(decompressed, comm);

    if (rank == 0)
    {
        if (original_keys.size() != decompressed_keys.size())
        {
            cmc::cmc_err_msg("Number of elements: original ", original_keys.size(), ", decompressed ", decompressed_keys.size());
            ++num_differences;
        }
        const size_t num_common = std::min(original_keys.size(), decompressed_keys.size());
        for (size_t idx{0}; idx < num_common; ++idx)
        {
            if (not (original_keys[idx] == decompressed_keys[idx]))
            {
                ++num_differences;
            }
        }
        cmc::cmc_msg("Elements: ", original_keys.size(), ", differences: ", num_differences);
    }

    MPI_Bcast(&num_differences, 1, MPI_INT64_T, 0, comm);
    return num_differences;
}

int
RunCompression(const MeshCase& mesh_case, const RefinementInfo& refine_info, const std::string& compressed_file, MPI_Comm comm)
{
    /* Perform the mesh compression */
    t8_forest_t forest = BuildForest(CreateCmesh(mesh_case, comm), t8_scheme_new_default(), refine_info, comm);
    CompressMesh(forest, compressed_file);
    t8_forest_unref(&forest);
    return 0;
}

int
RunDecompression(const MeshCase& mesh_case, const RefinementInfo& refine_info, const std::string& compressed_file, MPI_Comm comm)
{
    /* Perform the mesh decompression */
    /* The decompression gets its own cmesh and scheme, built exactly as for the compression */
    t8_forest_t decompressed = DecompressMesh(compressed_file, CreateCmesh(mesh_case, comm), t8_scheme_new_default(), comm);
    if (decompressed == nullptr || not t8_forest_is_committed(decompressed))
    {
        throw std::runtime_error("DecompressMesh() did not return a committed forest");
    }

    /* The reference: the original mesh, rebuilt on this communicator */
    t8_forest_t original = BuildForest(CreateCmesh(mesh_case, comm), t8_scheme_new_default(), refine_info, comm);

    const int64_t num_differences = CompareForests(original, decompressed, comm);

    t8_forest_unref(&original);
    t8_forest_unref(&decompressed);
    return (num_differences == 0 ? 0 : 1);
}

int
Dispatch(const std::vector<std::string>& args, MPI_Comm comm)
{
    const std::vector<MeshCase> cases = GetAllMeshCases();

    if (args.size() == 1 && args[0] == "list")
    {
        int rank{0};
        MPI_Comm_rank(comm, &rank);
        if (rank == 0)
        {
            for (const MeshCase& mesh_case : cases) {cmc::cmc_msg(mesh_case.name);}
        }
        return 0;
    }

    if (args.size() != 4)
    {
        throw std::invalid_argument("Expected: <list> | <compress|decompress> <case> <uniform|adaptive> <compressed_file>");
    }

    const MeshCase& mesh_case = GetMeshCase(cases, args[1]);
    const RefinementInfo refine_info = CreateRefinementInfo(mesh_case, args[2]);

    if (args[0] == "compress") {return RunCompression(mesh_case, refine_info, args[3], comm);}
    if (args[0] == "decompress") {return RunDecompression(mesh_case, refine_info, args[3], comm);}
    throw std::invalid_argument("An unknown mode has been supplied: " + args[0]);
}

}

int
main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int return_value{1};
    {
        MPI_Comm comm = MPI_COMM_WORLD;
        sc_init(comm, 1, 1, nullptr, SC_LP_ESSENTIAL);
        t8_init(SC_LP_PRODUCTION);
        /* Add the initialization of the tested library here, if it has one */

        try
        {
            return_value = Dispatch(std::vector<std::string>(argv + 1, argv + argc), comm);
        } catch (const std::exception& error)
        {
            cmc::cmc_err_msg("Error: ", error.what());
            return_value = 2;
        }

        sc_finalize();
    }
    MPI_Finalize();
    return return_value;
}