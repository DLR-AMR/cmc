if (CMC_WITH_T8CODE)
if (CMC_ENABLE_MPI)

# Add the test for the intra element lossless multi res compression with multiple data
set(CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION cmc_test_multi_res_lossless_multi_data_compression)
add_executable(${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_lossless_compression_multi_data.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_LOSSLESS_MULTI_DATA_COMPRESSION})

# Add the test for the intra element lossless multi res compression
set(CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING cmc_test_multi_res_lossless_intra_elem_coding)
add_executable(${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_lossless_intra_elem_coding.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING} COMMAND ${CMC_TEST_MULTI_RES_LOSSLESS_INTRA_ELEM_CODING})

# Add the test for the Trixi-related intra element lossy multi res compression with multiple data
set(CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION cmc_test_trxi_multi_res_lossy_multi_data_compression)
add_executable(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_trixi_multi_res_lossy_compression_multi_data.cxx)
target_link_libraries(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION} COMMAND ${CMC_TEST_TRIXI_MULTI_RES_LOSSY_MULTI_DATA_COMPRESSION})

# Add the test for the Trixi-related element lossy multi res compression with single data per element
set(CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION cmc_test_trxi_multi_res_lossy_single_data_compression)
add_executable(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_trixi_multi_res_lossy_compression_single_data.cxx)
target_link_libraries(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION} COMMAND ${CMC_TEST_TRIXI_MULTI_RES_LOSSY_SINGLE_DATA_COMPRESSION})

# Add the test for the lossy multi res compression based on RBF interpolation (with single data per element)
set(CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION cmc_test_multi_res_rbf_lossy_compression)
add_executable(${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_rbf_lossy_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_RBF_LOSSY_SINGLE_DATA_COMPRESSION})

# Add the test for the lossy multi res compression based on IDW interpolation (with single data per element) on a hybrid mesh
set(CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID cmc_test_multi_res_idw_lossy_compression_hybrid_mesh)
add_executable(${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_idw_lossy_compression_hybrid_mesh.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID} COMMAND ${CMC_TEST_MULTI_RES_IDW_LOSSY_SINGLE_DATA_COMPRESSION_HYBRID})

# Add a test for the amr mesh compressor 
set(CMC_TEST_AMR_MESH_COMPRESSOR cmc_test_amr_mesh_compressor)
add_executable(${CMC_TEST_AMR_MESH_COMPRESSOR} ${CMAKE_CURRENT_LIST_DIR}/cmc_amr_mesh_compressor.cxx)
target_link_libraries(${CMC_TEST_AMR_MESH_COMPRESSOR} PUBLIC cmc)
target_include_directories(${CMC_TEST_AMR_MESH_COMPRESSOR} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_AMR_MESH_COMPRESSOR} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_AMR_MESH_COMPRESSOR} COMMAND ${CMC_TEST_AMR_MESH_COMPRESSOR})

endif()
endif()

# Add the test for the bits vector
set(CMC_TEST_BITS_VECTOR cmc_test_bits_vector)
add_executable(${CMC_TEST_BITS_VECTOR} ${CMAKE_CURRENT_LIST_DIR}/cmc_bits_vector.cxx)
target_link_libraries(${CMC_TEST_BITS_VECTOR} PUBLIC cmc)
target_include_directories(${CMC_TEST_BITS_VECTOR} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
add_test(NAME ${CMC_TEST_BITS_VECTOR} COMMAND ${CMC_TEST_BITS_VECTOR})

# Add the test for the bits vector view
set(CMC_TEST_BITS_VECTOR_VIEW cmc_test_bits_vector_view)
add_executable(${CMC_TEST_BITS_VECTOR_VIEW} ${CMAKE_CURRENT_LIST_DIR}/cmc_bits_vector_view.cxx)
target_link_libraries(${CMC_TEST_BITS_VECTOR_VIEW} PUBLIC cmc)
target_include_directories(${CMC_TEST_BITS_VECTOR_VIEW} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_BITS_VECTOR_VIEW} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_BITS_VECTOR_VIEW} COMMAND ${CMC_TEST_BITS_VECTOR_VIEW})

# Add the test for the Huffman coder
set(CMC_TEST_HUFFMAN_CODER cmc_test_huffman_coder)
add_executable(${CMC_TEST_HUFFMAN_CODER} ${CMAKE_CURRENT_LIST_DIR}/cmc_huffman_coder.cxx)
target_link_libraries(${CMC_TEST_HUFFMAN_CODER} PUBLIC cmc)
target_include_directories(${CMC_TEST_HUFFMAN_CODER} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_HUFFMAN_CODER} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_HUFFMAN_CODER} COMMAND ${CMC_TEST_HUFFMAN_CODER})

# Add the test for the lossy multi-res patch-wise IDW compression
set(CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION cmc_test_multi_res_idw_lossy_patch_compression)
add_executable(${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_lossy_idw_patch_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_LOSSY_IDW_PATCH_COMPRESSION})

# Add the test for the lossy multi-res patch-wise RBF compression
set(CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION cmc_test_multi_res_rbf_lossy_patch_compression)
add_executable(${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_lossy_rbf_patch_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_LOSSY_RBF_PATCH_COMPRESSION})

# Add the test for the lossless multi-res patch-wise compression
set(CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION cmc_test_multi_res_lossless_patch_compression)
add_executable(${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_lossless_patch_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_LOSSLESS_PATCH_COMPRESSION})

# Add the test for the fast multi-res patch-wise compression
set(CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION cmc_test_multi_res_fast_patch_compression)
add_executable(${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_fast_patch_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_FAST_PATCH_COMPRESSION})

# Add the test for the lossless multi-res PCP4 patch-wise compression
set(CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION cmc_test_multi_res_pcp4_lossless_patch_compression)
add_executable(${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION} ${CMAKE_CURRENT_LIST_DIR}/cmc_multi_res_pcp4_lossless_patch_compression.cxx)
target_link_libraries(${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION} PUBLIC cmc)
target_include_directories(${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
add_test(NAME ${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION} COMMAND ${CMC_TEST_MULTI_RES_PCP4_LOSSLESS_PATCH_COMPRESSION})

##### Lossy AMR Data Compression (One data point per element only)
set(CMC_TEST_AMR_LOSSY cmc_par_amr_lossy_compression)
add_executable(${CMC_TEST_AMR_LOSSY} cmc_par_amr_lossy_compression.cxx)
target_link_libraries(${CMC_TEST_AMR_LOSSY} PUBLIC cmc)
target_compile_features(${CMC_TEST_AMR_LOSSY} PRIVATE cxx_std_23)
target_include_directories(${CMC_TEST_AMR_LOSSY} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_AMR_LOSSY} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
target_compile_options(${CMC_TEST_AMR_LOSSY} PRIVATE -ffp-contract=off -fno-fast-math)

# Setup the possible configurations 
set(CMC_TEST_AMR_LOSSY_CASES hybrid_adaptive    hybrid_root
                             hybrid_adaptive_3d hybrid_root_3d)
set(CMC_TEST_AMR_LOSSY_TYPES float double)
set(CMC_TEST_AMR_LOSSY_COMPRESSION_RANKS 1 3)
set(CMC_TEST_AMR_LOSSY_DECOMPRESSION_RANKS 1 2 3 4)

set(CMC_TEST_AMR_LOSSY_DIR ${CMAKE_CURRENT_BINARY_DIR}/cmc_amr_lossy_test_data)
file(MAKE_DIRECTORY ${CMC_TEST_AMR_LOSSY_DIR})

# Function to register one run of the test executable on <nprocs> MPI ranks
function(cmc_amr_lossy_add_mpi_test test_name nprocs)
    add_test(NAME ${test_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CMC_TEST_AMR_LOSSY}> ${MPIEXEC_POSTFLAGS} ${ARGN})
    set_tests_properties(${test_name} PROPERTIES PROCESSORS ${nprocs} TIMEOUT 300 LABELS "cmc_amr_lossy")
endfunction()

# Add all of the test cases for AMR lossy related compression - decompression pipeline
foreach(mesh_case IN LISTS CMC_TEST_AMR_LOSSY_CASES)
    foreach(data_type IN LISTS CMC_TEST_AMR_LOSSY_TYPES)
            set(tag ${mesh_case}_${data_type})

            foreach(compression_ranks IN LISTS CMC_TEST_AMR_LOSSY_COMPRESSION_RANKS)
                set(ctag ${tag}_c${compression_ranks})
                set(compressed_file ${CMC_TEST_AMR_LOSSY_DIR}/${ctag}.cmc)

                # Perform the compression 
                cmc_amr_lossy_add_mpi_test(cmc_amr_lossy_compress_${ctag} ${compression_ranks}
                                       compress ${mesh_case} ${data_type} ${compressed_file})
                set_tests_properties(cmc_amr_lossy_compress_${ctag} PROPERTIES FIXTURES_SETUP fx_compress_${ctag} LABELS "cmc_amr_lossy")

                # Files and fixtures of this compression run, collected for the cleanup test
                set(amr_lossy_cleanup_files ${compressed_file})
                set(amr_lossy_cleanup_fixtures fx_compress_${ctag})

                foreach(decompression_ranks IN LISTS CMC_TEST_AMR_LOSSY_DECOMPRESSION_RANKS)
                    set(dtag ${ctag}_d${decompression_ranks})
                    list(APPEND amr_lossy_cleanup_files ${CMC_TEST_AMR_LOSSY_DIR}/${dtag}.bin)
                    list(APPEND amr_lossy_cleanup_fixtures fx_decompress_${dtag})

                    # Decompress the data and check whether the error bounds have been complied to 
                    cmc_amr_lossy_add_mpi_test(cmc_amr_lossy_decompress_${dtag} ${decompression_ranks}
                                           decompress ${mesh_case} ${data_type}
                                           ${compressed_file} ${CMC_TEST_AMR_LOSSY_DIR}/${dtag}.bin)
                    set_tests_properties(cmc_amr_lossy_decompress_${dtag} PROPERTIES
                                         FIXTURES_REQUIRED fx_compress_${ctag}
                                         FIXTURES_SETUP fx_decompress_${dtag})

                    # The decompression should be independant (bit-exact) of the number of MPI ranks used for decompression
                    # The MPI parallel decompression should result in same output as the serial decompression
                    if(NOT decompression_ranks EQUAL 1)
                        add_test(NAME cmc_amr_same_result_${dtag}
                                 COMMAND ${CMAKE_COMMAND} -E compare_files
                                         ${CMC_TEST_AMR_LOSSY_DIR}/${ctag}_d1.bin ${CMC_TEST_AMR_LOSSY_DIR}/${dtag}.bin)
                        set_tests_properties(cmc_amr_same_result_${dtag} PROPERTIES
                                             FIXTURES_REQUIRED "fx_decompress_${ctag}_d1;fx_decompress_${dtag}"
                                             LABELS "cmc_amr_lossy")
                    endif()
                endforeach()

                # Delete the compressed file and the other decompressed output files utilized for the comparison
                # The files are only deleted when the comparison across compression runs utilized them
                add_test(NAME cmc_amr_lossy_cleanup_${ctag} COMMAND ${CMAKE_COMMAND} -E rm -f ${amr_lossy_cleanup_files})
                set_tests_properties(cmc_amr_lossy_cleanup_${ctag} PROPERTIES
                                     FIXTURES_CLEANUP "${amr_lossy_cleanup_fixtures}"
                                     LABELS "cmc_amr_lossy;cmc_amr_lossy_cleanup")

            endforeach()

            # The results should be independant of the number of compression ranks (#ranks=1, 3) as well 
            add_test(NAME cmc_amr_same_result_across_compression_${tag}
                     COMMAND ${CMAKE_COMMAND} -E compare_files
                             ${CMC_TEST_AMR_LOSSY_DIR}/${tag}_c1_d1.bin ${CMC_TEST_AMR_LOSSY_DIR}/${tag}_c3_d1.bin)
            set_tests_properties(cmc_amr_same_result_across_compression_${tag} PROPERTIES
                                 FIXTURES_REQUIRED "fx_decompress_${tag}_c1_d1;fx_decompress_${tag}_c3_d1"
                                 LABELS "cmc_amr_lossy;cmc_amr_lossy_cross")
    endforeach()
endforeach()

##### (Lossless) AMR Mesh Compression
# System test for AMR mesh compression and decompression.
# For every cmesh constructor in t8code's t8_cmesh_examples.h, a uniform and an adaptive mesh is compressed with
# 1 and 3 ranks and decompressed with 1-4 ranks. Each decompression run checks that the mesh is identical to the
# original one. A cleanup test deletes each compressed file after all decompression runs that needed it.
# With Open MPI on machines with fewer than 4 cores, configure with -DMPIEXEC_PREFLAGS=--oversubscribe

set(CMC_TEST_PAR_AMR_MESH_COMPRESSION cmc_par_amr_mesh_compression)
add_executable(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} cmc_par_amr_mesh_compression.cxx)
target_link_libraries(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} PUBLIC cmc)
target_compile_features(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} PRIVATE cxx_std_23)
target_include_directories(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
target_compile_options(${CMC_TEST_PAR_AMR_MESH_COMPRESSION} PRIVATE -ffp-contract=off -fno-fast-math)

# Must match the case names in GetAllMeshCases() of the test driver
set(CMC_AMR_MESH_COMPRESSION_TEST_CASES
    # One tree of each element class
    #from_class_vertex 
    from_class_line from_class_quad from_class_triangle
    from_class_hex from_class_tet from_class_prism from_class_pyramid
    # Hypercubes
    #hypercube_vertex
    hypercube_line hypercube_quad hypercube_triangle
    hypercube_hex hypercube_tet hypercube_prism hypercube_pyramid
    hypercube_periodic_quad hypercube_periodic_hex
    hypercube_pad_line hypercube_pad_quad hypercube_pad_triangle hypercube_pad_hex hypercube_pad_tet hypercube_pad_prism
    hypercube_pad_ext_periodic_quad hypercube_pad_ext_periodic_hex
    hypercube_hybrid hypercube_hybrid_periodic hypercube_hybrid_2D
    #hypercube_hybrid_ext_bc
    # Periodic meshes
    periodic_1d periodic_2d periodic_3d periodic_tri periodic_hybrid periodic_line_more_trees
    # Many trees of one class
    bigmesh_triangle bigmesh_hex
    # Special shapes and orientations
    line_zigzag prism_cake prism_deformed pyramid_deformed prism_cake_funny_oriented prism_geometry
    tet_orientation_test hybrid_gate hybrid_gate_deformed full_hybrid pyramid_cake long_brick_pyramid row_of_cubes
    # Bricks
    brick_2d brick_2d_periodic brick_3d brick_3d_periodic
    # Curved geometries
    quadrangulated_disk
    triangulated_spherical_surface_octahedron triangulated_spherical_surface_icosahedron triangulated_spherical_surface_cube
    quadrangulated_spherical_surface
    prismed_spherical_shell_octahedron prismed_spherical_shell_icosahedron cubed_spherical_shell cubed_sphere
    # From p4est/p8est connectivities
    #from_p4est_star
    #from_p8est_rotcubes
    )

set(CMC_AMR_MESH_COMPRESSION_TEST_VARIANTS uniform adaptive)
set(CMC_AMR_MESH_COMPRESSION_TEST_COMPRESSION_RANKS 1 3 CACHE STRING "Numbers of ranks used for the compression")
set(CMC_AMR_MESH_COMPRESSION_TEST_DECOMPRESSION_RANKS 1 2 3 4 CACHE STRING "Numbers of ranks used for the decompression")

set(CMC_AMR_MESH_COMPRESSION_TEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/cmc_amr_mesh_test_data)
file(MAKE_DIRECTORY ${CMC_AMR_MESH_COMPRESSION_TEST_DIR})

# Registers one run of the test executable on <nprocs> MPI ranks
function(cmc_amr_mesh_add_mpi_test test_name nprocs)
    add_test(NAME ${test_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CMC_TEST_PAR_AMR_MESH_COMPRESSION}> ${MPIEXEC_POSTFLAGS} ${ARGN})
    set_tests_properties(${test_name} PROPERTIES PROCESSORS ${nprocs} TIMEOUT 300 LABELS "cmc_amr_mesh")
endfunction()

foreach(mesh_case IN LISTS CMC_AMR_MESH_COMPRESSION_TEST_CASES)
    foreach(variant IN LISTS CMC_AMR_MESH_COMPRESSION_TEST_VARIANTS)
        foreach(compression_ranks IN LISTS CMC_AMR_MESH_COMPRESSION_TEST_COMPRESSION_RANKS)
            set(ctag ${mesh_case}_${variant}_c${compression_ranks})
            set(compressed_file ${CMC_AMR_MESH_COMPRESSION_TEST_DIR}/${ctag}.cmc)

            # Perform Compression
            cmc_amr_mesh_add_mpi_test(cmc_amr_mesh_compress_${ctag} ${compression_ranks}
                                  compress ${mesh_case} ${variant} ${compressed_file})
            set_tests_properties(cmc_amr_mesh_compress_${ctag} PROPERTIES FIXTURES_SETUP fx_mesh_${ctag})

            # Perform the decompression with different numbers of ranks; it is expecetd that the mesh is identical to the original
            foreach(decompression_ranks IN LISTS CMC_AMR_MESH_COMPRESSION_TEST_DECOMPRESSION_RANKS)
                cmc_amr_mesh_add_mpi_test(cmc_amr_mesh_decompress_${ctag}_d${decompression_ranks} ${decompression_ranks}
                                      decompress ${mesh_case} ${variant} ${compressed_file})
                set_tests_properties(cmc_amr_mesh_decompress_${ctag}_d${decompression_ranks} PROPERTIES
                                     FIXTURES_REQUIRED fx_mesh_${ctag})
            endforeach()

            # Delete the compressed file after all decompression runs that read it
            add_test(NAME cmc_amr_mesh_cleanup_${ctag} COMMAND ${CMAKE_COMMAND} -E rm -f ${compressed_file})
            set_tests_properties(cmc_amr_mesh_cleanup_${ctag} PROPERTIES
                                 FIXTURES_CLEANUP fx_mesh_${ctag}
                                 LABELS "cmc_amr_mesh;cmc_amr_mesh_cleanup")
        endforeach()
    endforeach()
endforeach()


##### Lossless AMR Data Compression

# We add test matrix with different meshes, data types and points per element for the AMR lossless compression and decompression fucntions.
# Each case is compressed with 1 and 3 ranks and decompressed with 1-4 ranks. A cleanup test deletes each compressed file once all
# decompression runs that read it have finished, so no files are left behind.
# With Open MPI on machines with fewer than 4 cores, configure with -DMPIEXEC_PREFLAGS=--oversubscribe
set(CMC_TEST_PAR_AMR_LOSSLESS cmc_par_amr_lossless_compression)
add_executable(${CMC_TEST_PAR_AMR_LOSSLESS} cmc_par_amr_lossless_compression.cxx)
target_link_libraries(${CMC_TEST_PAR_AMR_LOSSLESS} PUBLIC cmc)
target_compile_features(${CMC_TEST_PAR_AMR_LOSSLESS} PRIVATE cxx_std_23)
target_include_directories(${CMC_TEST_PAR_AMR_LOSSLESS} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_PAR_AMR_LOSSLESS} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
target_compile_options(${CMC_TEST_PAR_AMR_LOSSLESS} PRIVATE -ffp-contract=off -fno-fast-math)

# Cases run with the analytic data
set(CMC_TEST_PAR_AMR_LOSSLESS_CASES
    single_tree_uniform    hybrid_uniform    hybrid_adaptive    hybrid_root    many_trees_root    few_trees_root
    single_tree_uniform_3d hybrid_uniform_3d hybrid_adaptive_3d hybrid_root_3d many_trees_root_3d few_trees_root_3d)

# Some cases additionally run with the special and extreme values
set(CMC_TEST_PAR_AMR_LOSSLESS_SPECIAL_CASES
    hybrid_adaptive    hybrid_root
    hybrid_adaptive_3d hybrid_root_3d)

# Only run float and int32_t with special values 
set(CMC_LOSSLESS_TEST_SPECIAL_TYPES float int32_t)

set(CMC_TEST_PAR_AMR_LOSSLESS_TYPES float double int32_t int64_t uint32_t uint64_t)
set(CMC_TEST_PAR_AMR_LOSSLESS_COMPRESSION_RANKS 1 3)
set(CMC_TEST_PAR_AMR_LOSSLESS_DECOMPRESSION_RANKS 1 2 3 4)

option(CMC_TEST_PAR_AMR_LOSSLESS_INTRA_ELEM "Also test 4 (in 2D) and 8 (in 3D) values per element" ON)

set(CMC_TEST_PAR_AMR_LOSSLESS_DIR ${CMAKE_CURRENT_BINARY_DIR}/cmc_amr_lossless_test_data)
file(MAKE_DIRECTORY ${CMC_TEST_PAR_AMR_LOSSLESS_DIR})

# Registers one run of the test executable on <nprocs> MPI ranks
function(cmc_amr_lossless_add_mpi_test test_name nprocs)
    add_test(NAME ${test_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CMC_TEST_PAR_AMR_LOSSLESS}> ${MPIEXEC_POSTFLAGS} ${ARGN})
    set_tests_properties(${test_name} PROPERTIES PROCESSORS ${nprocs} TIMEOUT 300 LABELS "cmc_amr_lossless")
endfunction()

# Registers all compression, decompression and cleanup tests of one mesh case with one data variant
function(cmc_amr_lossless_add_case mesh_case data_variant)
    # Number of values per element for the intra-element compression: 2x2 in 2D, 2x2x2 in 3D
    if(mesh_case MATCHES "_3d$")
        set(intra_values 8)
    else()
        set(intra_values 4)
    endif()

    if(data_variant STREQUAL "special")
        set(data_types ${CMC_LOSSLESS_TEST_SPECIAL_TYPES})
    else()
        set(data_types ${CMC_LOSSLESS_TEST_TYPES})
    endif()

    foreach(data_type IN LISTS data_types)
        set(values_list 1)
        if(CMC_TEST_PAR_AMR_LOSSLESS_INTRA_ELEM)
            list(APPEND values_list ${intra_values})
        endif()

        foreach(values_per_elem IN LISTS values_list)
            foreach(compression_ranks IN LISTS CMC_TEST_PAR_AMR_LOSSLESS_COMPRESSION_RANKS)
                set(ctag ${mesh_case}_${data_type}_${data_variant}_V${values_per_elem}_c${compression_ranks})
                set(compressed_file ${CMC_TEST_PAR_AMR_LOSSLESS_DIR}/${ctag}.cmc)

                # Perform the compression 
                cmc_amr_lossless_add_mpi_test(cmc_amr_lossless_compress_${ctag} ${compression_ranks}
                                          compress ${mesh_case} ${data_type} ${data_variant} ${values_per_elem} ${compressed_file})
                set_tests_properties(cmc_amr_lossless_compress_${ctag} PROPERTIES FIXTURES_SETUP fx_amr_lossless_${ctag})

                # Decompress the data and check whether every value is bit-identical to the original
                foreach(decompression_ranks IN LISTS CMC_TEST_PAR_AMR_LOSSLESS_DECOMPRESSION_RANKS)
                    cmc_amr_lossless_add_mpi_test(cmc_amr_lossless_decompress_${ctag}_d${decompression_ranks} ${decompression_ranks}
                                              decompress ${mesh_case} ${data_type} ${data_variant} ${values_per_elem} ${compressed_file})
                    set_tests_properties(cmc_amr_lossless_decompress_${ctag}_d${decompression_ranks} PROPERTIES
                                         FIXTURES_REQUIRED fx_amr_lossless_${ctag})
                endforeach()

                # Delete the compressed file after all decompression runs that read it
                add_test(NAME cmc_amr_lossless_cleanup_${ctag} COMMAND ${CMAKE_COMMAND} -E rm -f ${compressed_file})
                set_tests_properties(cmc_amr_lossless_cleanup_${ctag} PROPERTIES
                                     FIXTURES_CLEANUP fx_amr_lossless_${ctag}
                                     LABELS "cmc_amr_lossless;cmc_amr_lossless_cleanup")
            endforeach()
        endforeach()
    endforeach()
endfunction()

foreach(mesh_case IN LISTS CMC_TEST_PAR_AMR_LOSSLESS_CASES)
    cmc_amr_lossless_add_case(${mesh_case} analytic)
endforeach()

foreach(mesh_case IN LISTS CMC_TEST_PAR_AMR_LOSSLESS_SPECIAL_CASES)
    cmc_amr_lossless_add_case(${mesh_case} special)
endforeach()


##### Lossy Trixi Data Compression
# We add test matrix with different meshes, data types and points per element for the specialized Trixi lossy compression and decompression fucntions.
# Each case is compressed with 1 and 3 ranks and decompressed with 1-4 ranks.
# With Open MPI on machines with fewer than 4 cores, configure with -DMPIEXEC_PREFLAGS=--oversubscribe
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW cmc_par_trixi_lossy_idw_compression)
add_executable(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} cmc_par_trixi_lossy_idw_compression.cxx)
target_link_libraries(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} PUBLIC cmc)
target_compile_features(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} PRIVATE cxx_std_23)
target_include_directories(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} PRIVATE ${CMAKE_CURRENT_LIST_DIR} ${CMAKE_CURRENT_LIST_DIR}/..)
if(CMC_ENABLE_ALL_WARNINGS)
    target_compile_options(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} PRIVATE ${CMC_WARNING_OPTIONS})
endif()
target_compile_options(${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW} PRIVATE -ffp-contract=off -fno-fast-math)

# Setup the possible configurations 
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_CASES single_tree_uniform single_tree_adaptive many_trees_root few_trees_root
                                            single_tree_uniform_3d single_tree_adaptive_3d many_trees_root_3d few_trees_root_3d)
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_TYPES float double)
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_POINTS_PER_DIM 1 2 4 5 6)
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_COMPRESSION_RANKS 1 3)
set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DECOMPRESSION_RANKS 1 2 3 4)

set(CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR ${CMAKE_CURRENT_BINARY_DIR}/cmc_trixi_lossy_test_data)
file(MAKE_DIRECTORY ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR})

# Function to register one run of the test executable on <nprocs> MPI ranks
function(cmc_trixi_add_mpi_test test_name nprocs)
    add_test(NAME ${test_name}
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW}> ${MPIEXEC_POSTFLAGS} ${ARGN})
    set_tests_properties(${test_name} PROPERTIES PROCESSORS ${nprocs} TIMEOUT 300 LABELS "cmc_trixi_lossy")
endfunction()

# Add all of the test cases for the Trixi related compression - decompression pipeline
foreach(mesh_case IN LISTS CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_CASES)
    foreach(data_type IN LISTS CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_TYPES)
        foreach(points_per_dim IN LISTS CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_POINTS_PER_DIM)
            set(tag ${mesh_case}_${data_type}_N${points_per_dim})

            foreach(compression_ranks IN LISTS CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_COMPRESSION_RANKS)
                set(ctag ${tag}_c${compression_ranks})
                set(compressed_file ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${ctag}.cmc)

                # Perform the compression 
                cmc_trixi_add_mpi_test(cmc_trixi_lossy_compress_${ctag} ${compression_ranks}
                                       compress ${mesh_case} ${data_type} ${points_per_dim} ${compressed_file})
                set_tests_properties(cmc_trixi_lossy_compress_${ctag} PROPERTIES FIXTURES_SETUP fx_compress_${ctag} LABELS "cmc_trixi_lossy")

                # Files and fixtures of this compression run, collected for the cleanup test (5)
                set(trixi_lossy_cleanup_files ${compressed_file})
                set(trixi_lossy_cleanup_fixtures fx_compress_${ctag})

                foreach(decompression_ranks IN LISTS CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DECOMPRESSION_RANKS)
                    set(dtag ${ctag}_d${decompression_ranks})
                    list(APPEND trixi_lossy_cleanup_files ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${dtag}.bin)
                    list(APPEND trixi_lossy_cleanup_fixtures fx_decompress_${dtag})

                    # Decompress the data and check whether the error bounds have been complied to 
                    cmc_trixi_add_mpi_test(cmc_trixi_lossy_decompress_${dtag} ${decompression_ranks}
                                           decompress ${mesh_case} ${data_type} ${points_per_dim}
                                           ${compressed_file} ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${dtag}.bin)
                    set_tests_properties(cmc_trixi_lossy_decompress_${dtag} PROPERTIES
                                         FIXTURES_REQUIRED fx_compress_${ctag}
                                         FIXTURES_SETUP fx_decompress_${dtag})

                    # The decompression should be independant (bit-exact) of the number of MPI ranks used for decompression
                    # The MPI parallel decompression should result in same output as the serial decompression
                    if(NOT decompression_ranks EQUAL 1)
                        add_test(NAME cmc_trixi_same_result_${dtag}
                                 COMMAND ${CMAKE_COMMAND} -E compare_files
                                         ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${ctag}_d1.bin ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${dtag}.bin)
                        set_tests_properties(cmc_trixi_same_result_${dtag} PROPERTIES
                                             FIXTURES_REQUIRED "fx_decompress_${ctag}_d1;fx_decompress_${dtag}"
                                             LABELS "cmc_trixi_lossy")
                    endif()
                endforeach()

                # Delete the compressed file and the other decompressed output files utilized for the comparison
                # The files are only deleted when the comparison across compression runs utilized them
                add_test(NAME cmc_trixi_lossy_cleanup_${ctag} COMMAND ${CMAKE_COMMAND} -E rm -f ${trixi_lossy_cleanup_files})
                set_tests_properties(cmc_trixi_lossy_cleanup_${ctag} PROPERTIES
                                     FIXTURES_CLEANUP "${trixi_lossy_cleanup_fixtures}"
                                     LABELS "cmc_trixi_lossy;cmc_trixi_lossy_cleanup")

            endforeach()

            # The results should be independant of the number of compression ranks (#ranks=1, 3) as well 
            add_test(NAME cmc_trixi_same_result_across_compression_${tag}
                     COMMAND ${CMAKE_COMMAND} -E compare_files
                             ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${tag}_c1_d1.bin ${CMC_TEST_PAR_TRIXI_SPEC_LOSSY_IDW_DIR}/${tag}_c3_d1.bin)
            set_tests_properties(cmc_trixi_same_result_across_compression_${tag} PROPERTIES
                                 FIXTURES_REQUIRED "fx_decompress_${tag}_c1_d1;fx_decompress_${tag}_c3_d1"
                                 LABELS "cmc_trixi_lossy;cmc_trixi_lossy_cross")
        endforeach()
    endforeach()
endforeach()
