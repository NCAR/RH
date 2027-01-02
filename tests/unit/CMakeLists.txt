# Unit tests: problems with known answers, run by ctest (label "unit").
#
#   ctest --test-dir build -L unit --output-on-failure

# rh_unit_test(NAME [GEOMETRY DIR TOPOLOGY T] SOURCES...): a test program
# linked against librh, the geometries (rh_geometry, Q-73) and the global
# variables of the programs (globals.c, which selects the geometry of
# TOPOLOGY for rh->ops), with the geometry.h of src/geometry/DIR (default
# plane1d, ONE_D_PLANE).
function(rh_unit_test name)
  cmake_parse_arguments(T "" "GEOMETRY;TOPOLOGY" "" ${ARGN})
  if(NOT T_GEOMETRY)
    set(T_GEOMETRY plane1d)
    set(T_TOPOLOGY ONE_D_PLANE)
  endif()
  add_executable(${name} ${T_UNPARSED_ARGUMENTS} globals.c)
  target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR}/src/geometry/${T_GEOMETRY}
                             ${PROJECT_SOURCE_DIR}/src/program ${CMAKE_CURRENT_SOURCE_DIR})
  target_compile_definitions(${name} PRIVATE RH_TOPOLOGY=${T_TOPOLOGY})
  target_link_libraries(${name} PRIVATE rh_geometry rh_fileloader) # (globals.c: the state reads files, Q-146)
  add_test(NAME ${name} COMMAND ${name})
  set_tests_properties(${name} PROPERTIES LABELS unit)
endfunction()

rh_unit_test(test_voigt test_voigt.c)
rh_unit_test(test_linalg test_linalg.c)
rh_unit_test(test_gth test_gth.c)
rh_unit_test(test_ng test_ng.c)
rh_unit_test(test_anderson test_anderson.c)
rh_unit_test(test_mpe test_mpe.c)
rh_unit_test(test_negtau test_negtau.c)
rh_unit_test(test_blends test_blends.c)
target_link_libraries(test_blends PRIVATE rh_io)
rh_unit_test(test_mirror test_mirror.c)
rh_unit_test(test_negpop test_negpop.c)
rh_unit_test(test_statequil_par test_statequil_par.c)
rh_unit_test(test_collision_tables test_collision_tables.c)
target_link_libraries(test_collision_tables PRIVATE rh_io)
rh_unit_test(test_rlklabel test_rlklabel.c)
rh_unit_test(test_rlk_sums test_rlk_sums.c)
rh_unit_test(test_prdh test_prdh.c)
rh_unit_test(test_refcount test_refcount.c)
target_link_libraries(test_refcount PRIVATE rh_api)
rh_unit_test(test_raymodel test_raymodel.c)
rh_unit_test(test_jgas_split test_jgas_split.c)
rh_unit_test(test_newton test_newton.c)
rh_unit_test(test_coupling test_coupling.c)
rh_unit_test(test_interp test_interp.c)
rh_unit_test(test_quadrature test_quadrature.c)
rh_unit_test(test_stokes_step test_stokes_step.c)
rh_unit_test(test_g2moments test_g2moments.c) # N-91: bezier3_g2_moments against the long-double reference of tools/g2tables
target_include_directories(test_g2moments PRIVATE ${PROJECT_SOURCE_DIR}/tools/g2tables)
rh_unit_test(test_functions test_functions.c wigner_ref.c)
rh_unit_test(test_bessel test_bessel.c ${PROJECT_SOURCE_DIR}/tools/bessel.c)
rh_unit_test(test_prdfold test_prdfold.c)
rh_unit_test(test_prdrho test_prdrho.c)
rh_unit_test(test_prdkeep test_prdkeep.c)
rh_unit_test(test_prdstage test_prdstage.c)
rh_unit_test(test_collision_formulas test_collision_formulas.c)
target_link_libraries(test_collision_formulas PRIVATE rh_io)
rh_unit_test(test_background test_background.c)
target_link_libraries(test_background PRIVATE rh_io)
rh_unit_test(test_sha256 test_sha256.c)
rh_unit_test(test_h5out test_h5out.c)
target_link_libraries(test_h5out PRIVATE rh_io rh_io_geometry rh_hdf5)
rh_unit_test(test_store test_store.c)
target_link_libraries(test_store PRIVATE rh_io)
rh_unit_test(test_blockstore test_blockstore.c)
target_link_libraries(test_blockstore PRIVATE rh_io)
rh_unit_test(test_imustore test_imustore.c)
target_link_libraries(test_imustore PRIVATE rh_io)
rh_unit_test(test_hminus_bf test_hminus_bf.c)
target_link_libraries(test_hminus_bf PRIVATE rh_io)
rh_unit_test(test_chemequil test_chemequil.c)
target_compile_definitions(test_hminus_bf PRIVATE
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_hminus_ff test_hminus_ff.c)
rh_unit_test(test_rayleigh_h2 test_rayleigh_h2.c)
rh_unit_test(test_h2ff test_h2ff.c)
target_link_libraries(test_h2ff PRIVATE rh_io)
target_compile_definitions(test_h2ff PRIVATE
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_gaunt_ff test_gaunt_ff.c)
target_link_libraries(test_gaunt_ff PRIVATE rh_io)
target_compile_definitions(test_gaunt_ff PRIVATE
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_formal_1d test_formal_1d.c)
rh_unit_test(test_bgscatter test_bgscatter.c)
rh_unit_test(test_formal_2d GEOMETRY cart2d TOPOLOGY TWO_D_PLANE
  test_formal_2d.c)
rh_unit_test(test_formal_3d GEOMETRY cart3d TOPOLOGY THREE_D_PLANE
  test_formal_3d.c)
rh_unit_test(test_longchar_3d GEOMETRY cart3d TOPOLOGY THREE_D_PLANE
  test_longchar_3d.c)
rh_unit_test(test_formal_stokes test_formal_stokes.c)
rh_unit_test(test_zeeman test_zeeman.c wigner_ref.c)
rh_unit_test(test_ltepops test_ltepops.c)
rh_unit_test(test_ohchbf_range test_ohchbf_range.c)
rh_unit_test(test_molecule_range test_molecule_range.c)
# The program side (Q-60): Error and ExitOnError; the command line (Q-61)
rh_unit_test(test_error test_error.c ${PROJECT_SOURCE_DIR}/src/program/fatal.c)
rh_unit_test(test_status test_status.c ${PROJECT_SOURCE_DIR}/src/program/fatal.c)
rh_unit_test(test_strerror test_strerror.c)
rh_unit_test(test_config test_config.c)
target_link_libraries(test_config PRIVATE rh_io rh_convert)
rh_unit_test(test_options_dump test_options_dump.c)
# The keyword path and the TOML path to the options, dumped and compared (F-24, Q-161)
rh_unit_test(test_roundtrip test_roundtrip.c)
target_link_libraries(test_roundtrip PRIVATE rh_io rh_convert)
target_compile_definitions(test_roundtrip PRIVATE RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
target_link_libraries(test_options_dump PRIVATE rh_io)
rh_unit_test(test_options test_options.c ${PROJECT_SOURCE_DIR}/src/program/options.c
  ${PROJECT_SOURCE_DIR}/src/program/stop.c ${PROJECT_SOURCE_DIR}/src/program/fatal.c)
rh_unit_test(test_stop test_stop.c ${PROJECT_SOURCE_DIR}/src/program/stop.c
  ${PROJECT_SOURCE_DIR}/src/program/signals.c
  ${PROJECT_SOURCE_DIR}/src/program/fatal.c)
target_include_directories(test_options PRIVATE ${RH_GENERATED_DIR})
add_dependencies(test_options rh_version)
rh_unit_test(test_parallel test_parallel.c)
rh_unit_test(test_alloc test_alloc.c)
rh_unit_test(test_entry test_entry.c)
# A solve of a G solver that stops and goes on from its iteration state (Q-111): the FAL-C
# column with Ca II, one thread, a few iterations of each of the three solvers
rh_unit_test(test_solver_resume test_solver_resume.c)
target_link_libraries(test_solver_resume PRIVATE rh_api)
target_include_directories(test_solver_resume PRIVATE ${PROJECT_SOURCE_DIR}/src/api)
target_compile_definitions(test_solver_resume PRIVATE RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
set_tests_properties(test_solver_resume PROPERTIES TIMEOUT 600)
rh_unit_test(test_loghook test_loghook.c)
rh_unit_test(test_solveinfo test_solveinfo.c)
# ASan by default aborts on an allocation it cannot satisfy; the test needs
# malloc to return NULL, as it does without sanitizers
set_tests_properties(test_alloc PROPERTIES ENVIRONMENT "ASAN_OPTIONS=allocator_may_return_null=1")
rh_unit_test(test_readers test_readers.c)
target_link_libraries(test_readers PRIVATE rh_io rh_convert)
target_compile_definitions(test_readers PRIVATE
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_scanwidths test_scanwidths.c)
target_link_libraries(test_scanwidths PRIVATE rh_io rh_convert)
target_compile_definitions(test_scanwidths PRIVATE
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_longlines test_longlines.c)
target_link_libraries(test_longlines PRIVATE rh_io rh_convert)
rh_unit_test(test_loadbuf test_loadbuf.c)
target_link_libraries(test_loadbuf PRIVATE rh_io)
# the own XDR decoder against libtirpc (Q-147): the test links libtirpc, librh.so does not
rh_unit_test(test_xdrdecode test_xdrdecode.c)
target_link_libraries(test_xdrdecode PRIVATE rh_xdr)
# xdr_counted_string, the reference, is the XDR writers' string (xdrutil.c, rh_io_write)
target_sources(test_xdrdecode PRIVATE ${RH_SRC}/io/xdrutil.c)
target_compile_definitions(test_xdrdecode PRIVATE RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
rh_unit_test(test_xdrio test_xdrio.c)
rh_unit_test(test_atmosio test_atmosio.c)
target_link_libraries(test_atmosio PRIVATE rh_io)
target_link_libraries(test_xdrio PRIVATE rh_io rh_convert)

# The error paths of the geometry code (Q-59), once per geometry
rh_unit_test(test_geometry_errors_1d test_geometry_errors.c)
rh_unit_test(test_geometry_errors_2d GEOMETRY cart2d TOPOLOGY TWO_D_PLANE
  test_geometry_errors.c)
rh_unit_test(test_geometry_errors_3d GEOMETRY cart3d TOPOLOGY THREE_D_PLANE
  test_geometry_errors.c)
foreach(g 1d 2d 3d)
  target_link_libraries(test_geometry_errors_${g} PRIVATE rh_program_atmos rh_io_geometry rh_convert_geom${g})
endforeach()
target_compile_definitions(test_geometry_errors_1d PRIVATE GEOM_1D
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
target_compile_definitions(test_geometry_errors_2d PRIVATE GEOM_2D
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
target_compile_definitions(test_geometry_errors_3d PRIVATE GEOM_3D
  RH_SOURCE_DIR="${PROJECT_SOURCE_DIR}")
# interpitop.c alone, with the mallocOrNull of a stub alloc.h (interpitop_stub/), found first for that one source
rh_unit_test(test_interpitop test_interpitop.c ${PROJECT_SOURCE_DIR}/src/api/interpitop.c)
set_source_files_properties(${PROJECT_SOURCE_DIR}/src/api/interpitop.c PROPERTIES
  INCLUDE_DIRECTORIES ${CMAKE_CURRENT_SOURCE_DIR}/interpitop_stub)
rh_unit_test(test_warmresample test_warmresample.c) # Q-173: the kept solution of a warm start moved onto another depth grid (column mass)
