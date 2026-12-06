# RH: multi-level, multi-dimensional NLTE radiative transfer.
#
#   cmake -B build                 configure (default build type RelWithDebInfo,
#                                  -O3 -g)
#   cmake --build build -j         build librh, the four programs and the tools
#   ctest --test-dir build         unit, end-to-end and start-up tests
#   cmake --install build --prefix ~/rh
#
# Options (-D<option>=<value>):
#   RH_O3=OFF           optimize RelWithDebInfo builds with CMake's -O2
#                       instead of -O3
#   RH_NATIVE=ON        tune for the build machine (-march=native or
#                       -mcpu=native); the binaries may not run elsewhere
#   RH_SANITIZE=<list>  build with sanitizers, e.g. address or
#                       address,undefined
#   RH_WARNINGS=ON      compile with -Wall -Wextra
#   RH_WERROR=ON        treat warnings as errors (CI uses this with
#                       RH_WARNINGS=ON)
#   RH_BUILD_TOOLS=OFF  skip the atomic-data tools in tools/

cmake_minimum_required(VERSION 3.20)
project(RH VERSION 3.0 LANGUAGES C)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING
      "Build type: Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(RH_O3 "Optimize RelWithDebInfo builds with -O3 instead of -O2" ON)
option(RH_NATIVE "Tune for the build machine's CPU" OFF)
option(RH_WARNINGS "Compile with -Wall -Wextra" OFF)
option(RH_WERROR "Treat compiler warnings as errors" OFF)
option(RH_BUILD_TOOLS "Build the atomic-data tools in tools/" ON)
set(RH_SANITIZE "" CACHE STRING
    "Comma-separated sanitizers, e.g. address or address,undefined")

include(CheckCCompilerFlag)
include(CheckIncludeFile)
include(CheckSymbolExists)

# --- Compiler settings shared by every target ----------------------------

add_library(rh_options INTERFACE)

# RH relies on IEEE semantics (exact comparisons in the wavelength grid,
# FP exception traps). Intel compilers default to value-changing
# optimizations, so ask for precise floating point there.
if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
  target_compile_options(rh_options INTERFACE -fp-model=precise)
elseif(CMAKE_C_COMPILER_ID STREQUAL "Intel")
  target_compile_options(rh_options INTERFACE "SHELL:-fp-model precise")
endif()

# -O3 for the default build type: 5-12 % faster whole runs than -O2 on
# top of the vectorized per-transition loops (P-7). No value-changing
# optimizations (no -ffast-math): results were bit-identical to -O2 on
# x86-64 without -march, where there is no FMA. Where the compiler fuses
# multiply-adds (FMA hardware with GCC's default -ffp-contract=fast) a
# different optimization level can fuse differently and change the last
# bits. It comes after CMake's -O2 on the command line, so it counts.
if(RH_O3)
  target_compile_options(rh_options INTERFACE $<$<CONFIG:RelWithDebInfo>:-O3>)
endif()

if(RH_NATIVE)
  check_c_compiler_flag(-march=native RH_HAVE_MARCH_NATIVE)
  check_c_compiler_flag(-mcpu=native RH_HAVE_MCPU_NATIVE)
  if(RH_HAVE_MARCH_NATIVE)
    target_compile_options(rh_options INTERFACE -march=native)
  elseif(RH_HAVE_MCPU_NATIVE)
    target_compile_options(rh_options INTERFACE -mcpu=native)
  else()
    message(WARNING "RH_NATIVE: the compiler accepts neither -march=native "
                    "nor -mcpu=native; building generic code")
  endif()
endif()

# The per-transition loops over depth (Opacity, addtoRates,
# addPreconditionedRates) are marked RH_SIMD (simd.h): #pragma omp simd
# where the compiler takes -fopenmp-simd, which needs no OpenMP runtime
# and has GCC vectorize those loops at -O2 too (P-7). The loops are
# element-wise, so vectorizing them does not reorder any sum. Clang warns
# (-Wpass-failed) about a marked loop it decides not to vectorize; that is
# not an error in the code, so the warning is off (RH_WERROR).
check_c_compiler_flag(-fopenmp-simd RH_HAVE_OPENMP_SIMD)
if(RH_HAVE_OPENMP_SIMD)
  target_compile_options(rh_options INTERFACE -fopenmp-simd)
  target_compile_definitions(rh_options INTERFACE RH_OPENMP_SIMD)
  if(CMAKE_C_COMPILER_ID MATCHES "Clang")
    target_compile_options(rh_options INTERFACE -Wno-pass-failed)
  endif()
endif()

if(RH_WARNINGS)
  target_compile_options(rh_options INTERFACE -Wall -Wextra)
endif()
if(RH_WERROR)
  target_compile_options(rh_options INTERFACE -Werror)
endif()

if(RH_SANITIZE)
  set(san -fsanitize=${RH_SANITIZE} -fno-omit-frame-pointer)
  target_compile_options(rh_options INTERFACE ${san})
  target_link_options(rh_options INTERFACE ${san})
endif()

# --- Dependencies ----------------------------------------------------------

find_package(Threads REQUIRED)
find_library(RH_MATH_LIBRARY m)

# XDR: newer glibc no longer provides Sun RPC, so Linux systems use
# libtirpc; macOS and some other systems still have XDR in the C library.
add_library(rh_xdr INTERFACE)
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(TIRPC QUIET IMPORTED_TARGET libtirpc)
endif()
if(TIRPC_FOUND)
  target_link_libraries(rh_xdr INTERFACE PkgConfig::TIRPC)
  message(STATUS "XDR: libtirpc ${TIRPC_VERSION}")
else()
  find_path(TIRPC_INCLUDE_DIR tirpc/rpc/xdr.h)
  if(TIRPC_INCLUDE_DIR)
    set(TIRPC_INCLUDE_DIR ${TIRPC_INCLUDE_DIR}/tirpc)
  endif()
  find_library(TIRPC_LIBRARY tirpc)
  if(TIRPC_INCLUDE_DIR AND TIRPC_LIBRARY)
    target_include_directories(rh_xdr INTERFACE ${TIRPC_INCLUDE_DIR})
    target_link_libraries(rh_xdr INTERFACE ${TIRPC_LIBRARY})
    message(STATUS "XDR: libtirpc (${TIRPC_LIBRARY})")
  else()
    check_symbol_exists(xdr_double "rpc/types.h;rpc/xdr.h" RH_HAVE_LIBC_XDR)
    if(NOT RH_HAVE_LIBC_XDR)
      message(FATAL_ERROR "No XDR library found. Install libtirpc and its "
              "headers (libtirpc-devel on RHEL/Fedora/SUSE, libtirpc-dev "
              "on Debian/Ubuntu).")
    endif()
    message(STATUS "XDR: C library")
  endif()
endif()

# Floating-point exception traps and backtraces (fpehandler.c)
set(CMAKE_REQUIRED_DEFINITIONS -D_GNU_SOURCE)
if(RH_MATH_LIBRARY)
  set(CMAKE_REQUIRED_LIBRARIES ${RH_MATH_LIBRARY})
endif()
check_symbol_exists(feenableexcept fenv.h RH_HAVE_FEENABLEEXCEPT)
unset(CMAKE_REQUIRED_DEFINITIONS)
unset(CMAKE_REQUIRED_LIBRARIES)
check_include_file(execinfo.h RH_HAVE_EXECINFO_H)

# --- The library -----------------------------------------------------------

add_library(rh STATIC
  abundance.c accelerate.c anderson.c background.c bgscatter.c backgropac_xdr.c barklem.c
  bezier_aux.c broad.c brs_xdr.c chemequil.c cocollisions.c collision.c
  cubeconvol.c duplicate.c error.c expint.c fillgamma.c
  fixedrate.c fpehandler.c gammafunc.c gaussleg.c getcpu.c getlambda.c
  getline.c giigen.c gth.c hunt.c hydrogen.c
  initial_xdr.c initscatter.c iterate.c kurucz.c linear.c ltepops.c
  ludcmp.c matrix.c maxchange.c metal.c molzeeman.c mpe.c negtau.c nemetals.c newton.c ohchbf.c
  opacity.c options.c order.c parallel.c parse.c paschen.c pchip.c planck.c
  pops_xdr.c profile.c radrate_xdr.c rayleigh.c readatom.c readb_xdr.c
  prdfold.c prdh.c prdrho.c readinput.c readj.c readmolecule.c readvalue.c redistribute.c scatter.c
  solvene.c solver.c gchecks.c sortlambda.c statequil.c stokesgrid.c stokesopac.c stopreq.c
  thomson.c vacuumtoair.c voigt.c w3.c wigner.c work.c writeatmos_xdr.c
  writeatom_xdr.c writecoll_xdr.c writedamp_xdr.c writeinput_xdr.c
  writemetal_xdr.c writemolec_xdr.c writeopac_xdr.c writespect_xdr.c
  zeeman.c)
target_include_directories(rh PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(rh PUBLIC rh_options rh_xdr Threads::Threads)
if(RH_MATH_LIBRARY)
  target_link_libraries(rh PUBLIC ${RH_MATH_LIBRARY})
endif()
if(RH_HAVE_FEENABLEEXCEPT)
  set_property(SOURCE fpehandler.c APPEND PROPERTY COMPILE_DEFINITIONS
               HAVE_FEENABLEEXCEPT)
endif()
if(RH_HAVE_EXECINFO_H)
  set_property(SOURCE fpehandler.c APPEND PROPERTY COMPILE_DEFINITIONS
               HAVE_EXECINFO_H)
endif()

# --- Programs --------------------------------------------------------------

# rh_program(TARGET NAME SOURCES...): an executable called NAME in the
# build directory of the current geometry (build/rhf1d/solveray, ...). It
# is installed as INSTALL_NAME (default NAME), since several geometries
# have programs of the same name.
function(rh_program target name)
  cmake_parse_arguments(P "" "INSTALL_NAME" "" ${ARGN})
  add_executable(${target} ${P_UNPARSED_ARGUMENTS})
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${name})
  target_include_directories(${target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(${target} PRIVATE rh)
  if(NOT P_INSTALL_NAME)
    set(P_INSTALL_NAME ${name})
  endif()
  install(PROGRAMS $<TARGET_FILE:${target}> TYPE BIN RENAME ${P_INSTALL_NAME})
endfunction()

add_subdirectory(rhf1d)
add_subdirectory(rhsc2d)
add_subdirectory(rhsc3d)
add_subdirectory(rhsphere)
if(RH_BUILD_TOOLS)
  add_subdirectory(tools)
endif()

# --- Smoke tests -----------------------------------------------------------
# Each program, run where it finds no input, must fail cleanly with RH's
# own error message rather than crash. The physics regression suite is
# tests/run_tests.py.

enable_testing()
foreach(prog rhf1d rhsc2d rhsc3d rhsphere)
  add_test(NAME start_${prog} COMMAND ${prog}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(start_${prog} PROPERTIES
    PASS_REGULAR_EXPRESSION "TERMINATING_ERROR"
    FAIL_REGULAR_EXPRESSION "Sanitizer|runtime error|Segmentation|FATAL ERROR")
endforeach()

# --- Unit tests --------------------------------------------------------------

add_subdirectory(tests/unit)

# --- End-to-end tests ---------------------------------------------------------
# Whole runs of the programs on problems with exact properties (label
# "e2e"); the scripts need only a Python 3 interpreter.

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  # Every e2e test goes through this function: label, timeout, and TMPDIR in
  # the build tree. The scripts keep their runs in a temporary directory,
  # removed when the test passes, and /tmp can be a small filesystem.
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp)
  function(rh_add_e2e name script)
    add_test(NAME e2e_${name}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/e2e/${script}.py
                     ${ARGN} --src ${PROJECT_SOURCE_DIR})
    set_tests_properties(e2e_${name} PROPERTIES
      LABELS e2e TIMEOUT 900
      ENVIRONMENT TMPDIR=${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp)
  endfunction()
  rh_add_e2e(stokes_1d stokes_1d
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(prd_hybrid prd_hybrid
      --rhf1d $<TARGET_FILE:rhf1d> --rhsc2d $<TARGET_FILE:rhsc2d>
      --rhsc3d $<TARGET_FILE:rhsc3d>)
  rh_add_e2e(solver_g solver_g
      --rhf1d $<TARGET_FILE:rhf1d> --gcheck1d $<TARGET_FILE:rhf1d_gcheck>
      --gcheck2d $<TARGET_FILE:rhsc2d_gcheck>)
  rh_add_e2e(solver_anderson solver_anderson
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(convergence_report convergence_report
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(solver_default solver_default
      --rhf1d $<TARGET_FILE:rhf1d> --rhsphere $<TARGET_FILE:rhsphere>
      --rhsc2d $<TARGET_FILE:rhsc2d> --rhsc3d $<TARGET_FILE:rhsc3d>)
  rh_add_e2e(solveray_cosines solveray_cosines
      --rhsc2d $<TARGET_FILE:rhsc2d>
      --solveray2d $<TARGET_FILE:rhsc2d_solveray>
      --solveray3d $<TARGET_FILE:rhsc3d_solveray>)
  rh_add_e2e(solver_newton solver_newton
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(solver_ng_restart solver_ng_restart
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(hydrostatic_final hydrostatic_final
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(pops_file pops_file
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(passive_atoms passive_atoms
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(kurucz_zeeman kurucz_zeeman
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(molecules_input molecules_input
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(active_molecules active_molecules
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(opacity_fudge opacity_fudge
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(kurucz_vdw kurucz_vdw
      --rhf1d $<TARGET_FILE:rhf1d>)
  rh_add_e2e(eddington_2d eddington_2d
      --rhf1d $<TARGET_FILE:rhf1d> --rhsc2d $<TARGET_FILE:rhsc2d>
      --solveray2d $<TARGET_FILE:rhsc2d_solveray>
      --chartflow2d $<TARGET_FILE:rhsc2d_chartflow>
      --rhsc3d $<TARGET_FILE:rhsc3d>)

  # The readers and comparisons of tests/rhtest, on synthetic files
  add_test(NAME unit_rhtest
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/unit/test_rhtest.py)
  set_tests_properties(unit_rhtest PROPERTIES LABELS unit TIMEOUT 120)
endif()

message(STATUS "RH ${PROJECT_VERSION}: build type ${CMAKE_BUILD_TYPE}, "
               "O3=${RH_O3}, native=${RH_NATIVE}, sanitize='${RH_SANITIZE}', "
               "warnings=${RH_WARNINGS}, werror=${RH_WERROR}")
