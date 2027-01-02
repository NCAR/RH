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
#   RH_BUILD_G2GEN=ON   build the generator of the G2 moment tables (tools/g2tables)

cmake_minimum_required(VERSION 3.20)
# The static libraries of the file side and the geometries depend on each
# other (rh_io and the geometry writers), so CMake repeats them on the link
# line, as a traditional linker (GNU ld) needs. With CMP0156 (CMake 3.29) it
# repeats them only for such linkers; Apple's ld resolves across archives and
# otherwise warns "ignoring duplicate libraries".
if(POLICY CMP0156)
  cmake_policy(SET CMP0156 NEW)
endif()
# The version, MAJOR.MINOR.PATCH, has one source: the RH_VERSION_* macros of
# include/rh/rh.h (Q-128). It is the version of the project, of `rh --version`
# and of librh (VERSION MAJOR.MINOR.PATCH, SOVERSION MAJOR: a new MAJOR breaks
# the ABI).
file(STRINGS ${CMAKE_CURRENT_LIST_DIR}/include/rh/rh.h RH_VERSION_LINES REGEX "^#define RH_VERSION_(MAJOR|MINOR|PATCH) [0-9]+$")
foreach(part MAJOR MINOR PATCH)
  set(RH_VERSION_${part} "")
  foreach(line ${RH_VERSION_LINES})
    if(line MATCHES "^#define RH_VERSION_${part} ([0-9]+)$")
      set(RH_VERSION_${part} ${CMAKE_MATCH_1})
    endif()
  endforeach()
  if(RH_VERSION_${part} STREQUAL "")
    message(FATAL_ERROR "include/rh/rh.h: no #define RH_VERSION_${part} <number>")
  endif()
endforeach()
project(RH VERSION ${RH_VERSION_MAJOR}.${RH_VERSION_MINOR}.${RH_VERSION_PATCH} LANGUAGES C)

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
option(RH_BUILD_G2GEN "Build the generator of the G2 moment tables (tools/g2tables; the tables are checked in, src/transfer/bezier_g2_tables.c)" OFF)
option(RH_ALLOC_FAULTS "Fault injection in the allocation helpers (RH_ALLOC_FAIL_AT, RH_ALLOC_COUNT; tests only; off by default, the tests that need it are registered only with it, CI and rh-verify turn it on)" OFF)
set(RH_SANITIZE "" CACHE STRING
    "Comma-separated sanitizers, e.g. address or address,undefined")

include(CheckCCompilerFlag)
include(CheckIncludeFile)
include(CheckSymbolExists)
include(GNUInstallDirs)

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

if(RH_ALLOC_FAULTS)
  target_compile_definitions(rh_options INTERFACE RH_ALLOC_FAULTS)
endif()

if(RH_SANITIZE)
  set(san -fsanitize=${RH_SANITIZE} -fno-omit-frame-pointer)
  target_compile_options(rh_options INTERFACE ${san})
  target_link_options(rh_options INTERFACE ${san})
endif()

# --- Dependencies ----------------------------------------------------------

find_package(Threads REQUIRED)
find_library(RH_MATH_LIBRARY m)

# HDF5 (Q-99): the output files of a TOML run. The C library and the
# high-level one (dimension scales, H5DS) of rh_io and the geometry writers;
# the core links none of it. 1.14 is the minimum (Ubuntu 26.04 has 1.14.6,
# Homebrew 2.x); a prefix that has it goes on CMAKE_PREFIX_PATH. FindHDF5
# makes only the target HDF5::HDF5, not one for HL: rh_hdf5 collects both.
find_package(HDF5 1.14 REQUIRED COMPONENTS C HL)
add_library(rh_hdf5 INTERFACE)
target_include_directories(rh_hdf5 SYSTEM INTERFACE ${HDF5_INCLUDE_DIRS} ${HDF5_C_INCLUDE_DIRS} ${HDF5_HL_INCLUDE_DIRS})
target_link_libraries(rh_hdf5 INTERFACE ${HDF5_HL_LIBRARIES} ${HDF5_LIBRARIES})
message(STATUS "HDF5: ${HDF5_VERSION}")

# XDR: newer glibc no longer provides Sun RPC, so Linux systems use
# libtirpc; macOS and some other systems still have XDR in the C library.
add_library(rh_xdr INTERFACE)
# The headers only: librh.so decodes the XDR of its inputs with its own decoder
# (src/io/xdrdecode.c, Q-147) and links no XDR library. It still needs the headers for the
# member `XDR xdrs` of AtmosReader (src/io/atmosio.h), which setatmos.c, atmosdata.c and
# api/atmos.c see; nothing else of the core does (bool_t is rhtypes.h, Q-9).
add_library(rh_xdr_headers INTERFACE)
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(TIRPC QUIET IMPORTED_TARGET libtirpc)
endif()
if(TIRPC_FOUND)
  target_link_libraries(rh_xdr INTERFACE PkgConfig::TIRPC)
  target_include_directories(rh_xdr_headers SYSTEM INTERFACE $<TARGET_PROPERTY:PkgConfig::TIRPC,INTERFACE_INCLUDE_DIRECTORIES>)
  message(STATUS "XDR: libtirpc ${TIRPC_VERSION}")
else()
  find_path(TIRPC_INCLUDE_DIR tirpc/rpc/xdr.h)
  if(TIRPC_INCLUDE_DIR)
    set(TIRPC_INCLUDE_DIR ${TIRPC_INCLUDE_DIR}/tirpc)
  endif()
  find_library(TIRPC_LIBRARY tirpc)
  if(TIRPC_INCLUDE_DIR AND TIRPC_LIBRARY)
    target_include_directories(rh_xdr INTERFACE ${TIRPC_INCLUDE_DIR})
    target_include_directories(rh_xdr_headers INTERFACE ${TIRPC_INCLUDE_DIR})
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
# Sources by directory, src/<dir>/<name>.c (layout: docs/LIBRARY.md §6.2,
# Q-40). The shared headers are in src/include, the others next to their
# sources. Every directory is on the public include path, as the repository
# root was before the move; separating the public headers (rh.h of the
# API) from the internal ones is a later phase of the library track.

set(RH_SRC ${PROJECT_SOURCE_DIR}/src)
set(rh_runtime alloc error stagetimer matrix memstore blockstore imustore parallel stop store work)
set(rh_numerics accelerate anderson cubeconvol expint gaussleg gth
  hunt linear ludcmp maxchange mpe newton order pchip w3)
set(rh_physics background barklem broad chemequil cocollisions collision
  fixedrate giigen hydrogen jgas kurucz ltepops metal molzeeman nemetals ohchbf
  planck prdfold prdh prdrho profile rayleigh scatter solvene thomson
  vacuumtoair voigt zeeman)
set(rh_transfer bezier_aux bezier_g2 bezier_g2_tables bgscatter formal negtau opacity stokesgrid stokesopac)
set(rh_nlte checkpoint fillgamma gchecks initial_xdr initscatter iterate prdstage redistribute
  solver statequil warmresample)
set(rh_model atmosdata atmosmodel freerun getlambda modelbuild options raystaterestart readonlysum rhstate setatmos sortlambda tables modelfiles)
set(rh_io_srcs abundance getline loadbuf pops_xdr
  radrate_xdr readatom readj readmolecule xdrdecode)

set(rh_sources)
foreach(dir runtime numerics physics transfer nlte model)
  foreach(name ${rh_${dir}})
    list(APPEND rh_sources ${RH_SRC}/${dir}/${name}.c)
  endforeach()
endforeach()
foreach(name ${rh_io_srcs})
  list(APPEND rh_sources ${RH_SRC}/io/${name}.c)
endforeach()
add_library(rh STATIC ${rh_sources})
foreach(dir include runtime numerics physics transfer nlte model io)
  target_include_directories(rh PUBLIC ${RH_SRC}/${dir})
endforeach()
# the public header <rh/rh.h> (Q-87 b): rh_status and the stop types of the core are its
target_include_directories(rh PUBLIC ${PROJECT_SOURCE_DIR}/include)
# geometryprogram.h: the core calls the geometry through its table (Q-87 a); no file symbols come with it
target_include_directories(rh PUBLIC ${RH_SRC}/geometry)
target_link_libraries(rh PUBLIC rh_options rh_xdr Threads::Threads)

# sha256 (third_party/sha256, public domain): the keys of the scratch files
# (Q-98); the core hashes the atmosphere it reads, rh_io the model files.
# Built without the warning flags of RH.
add_library(sha256 STATIC third_party/sha256/sha256.c)
target_include_directories(sha256 PUBLIC third_party/sha256)
target_link_libraries(rh PUBLIC sha256)
if(RH_MATH_LIBRARY)
  target_link_libraries(rh PUBLIC ${RH_MATH_LIBRARY})
endif()

# rh_io (Q-71, phase 5; split in Q-87 c): the file side of the library, which
# librh.a is to have none of. It calls the core; the core never calls it. Two
# libraries (and rh_io, an interface that links both, which every program takes):
#  - rh_io_read: what reads the input of a run: the TOML configuration
#    (readInput, readtoml.c, the table of keys tomlkeys.c, over the options
#    object of model/options.c), --show-config and the writer of TOML documents
#    (tomlwrite.c), the input tables, the model files, the species, the atmosphere
#    and its field and boundary files, the direction of a ray. No HDF5, no output
#    file: librh.so is built from it (below). The keyword file (readInputKeywords, the list
#    files it names, ray.input) and the conversion are in rh_convert (Q-120, below).
#  - rh_io_write: the output files (HDF5), the stores on files (scratch,
#    PRD, Imu, Jgas) and the readers of an earlier run's files that attach to
#    them (restart, populations, state). Calls the core and rh_io_read.
# (The I/O sources of the core, rh_io_srcs, move here in the next steps. The XDR
# writers of the output files of a keyword run moved here in Q-78 a and to rh_convert
# in Q-123: rh writes no XDR file.)
set(rh_io_read_srcs readinput readtoml showconfig optionsdump listkeys tomlkeys tomlwrite
  readray readtables readmodelfiles datapaths readspecies atmosio readlines)
set(rh_io_write_srcs filestore scratchfile filehash xdrutil prdfilestore imufilestore jgasfile
  popsrestart restartfiles brs_xdr outputpath opacitystream writestats
  writeanalysis h5out h5provenance h5result h5snapshot h5state h5diag h5rays h5in
  staterestart h5cube h5columns)
foreach(part read write)
  set(sources)
  foreach(name ${rh_io_${part}_srcs})
    list(APPEND sources ${RH_SRC}/io/${name}.c)
  endforeach()
  add_library(rh_io_${part} STATIC ${sources})
endforeach()
target_link_libraries(rh_io_read PUBLIC rh rh_fileloader)
target_link_libraries(rh_io_write PUBLIC rh rh_io_read rh_io_geometry)
# (h5result.c and the other HDF5 writers call rhCoordinatesH5 and the like of
# rh_io_geometry (geomwriters.c), which calls back into rh_io_write: a cycle of static
# libraries, as before when rh_io was one library.)
# rh_io_read calls nothing of rh_io_write: readSpecies reads the NON_ICE state of an
# earlier run (state.h5, staterestart.c) through rh->readHooks, which the programs set
# with rhIoWriteInstallHooks (species.h) and the shared library leaves empty.
target_link_libraries(rh_io_write PRIVATE rh_hdf5)
add_library(rh_io INTERFACE)
target_link_libraries(rh_io INTERFACE rh_io_write rh_io_read)

# The loader that reads files (Q-146): the core opens no file, it asks the loader of the
# state (src/include/loader.h). The programs and the C tests install this one
# (rhUseFileLoader, src/io/fileloader.h); a C client of librh.so links it (and
# rh/fileloader.h) or writes its own. Outside librh.so, standard C, nothing else.
add_library(rh_fileloader STATIC ${RH_SRC}/io/fileloader.c)
target_include_directories(rh_fileloader PUBLIC ${PROJECT_SOURCE_DIR}/include ${RH_SRC}/io)
install(TARGETS rh_fileloader ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})

# The physics tables (Q-74 a): the files of Atoms/ that the core needs are
# installed in share/rh, the default of [data] dir (a TOML run without
# data.dir reads them there). The path is compiled in, from the prefix at
# configure time; only rh_io_read of the data paths (datapaths.c) uses it.
target_compile_definitions(rh_io_read PRIVATE
  "RH_DATA_DIR=\"${CMAKE_INSTALL_FULL_DATADIR}/rh\"")
install(FILES Atoms/pf_Kurucz.input Atoms/Hminus_bf.ecsv Atoms/gauntff.dat
              Atoms/Barklem_spdata.dat Atoms/Barklem_pddata.dat
              Atoms/Barklem_dfdata.dat
        DESTINATION ${CMAKE_INSTALL_DATADIR}/rh)

# rh_geometry (Q-73, phase 5): the three geometries (src/geometry/plane1d,
# cart2d, cart3d), with what the programs call of them (program.c of each
# geometry, select.c: geometryprogram.h). One static library per geometry
# (rh_geom1d, rh_geom2d, rh_geom3d), so that no archive has two members of
# the same name (formal.c.o of each geometry), which `ar x` and Apple's
# libtool do not handle; rh_geometry_select (select.c) uses all three; and
# rh_geometry, an INTERFACE target, links them: what programs and tests
# link. Their names
# are per geometry (initRays_1D, initRays_2D, ...), so that they link into
# one binary; the core reaches them only through rh->ops (geometryops.h),
# which rhSelectGeometry sets from the topology, and so librh.a has no
# reference to this library. The programs, tools and tests that use a
# geometry link it; each program keeps its own main file.
set(rh_geometry_plane1d anglequad bezier_1D feautrier formal hydrostat multiatmos
  piecewise_1D program project riiplane)
set(rh_geometry_cart2d anglequad bezier_2D formal geometry piecestokes_2D
  piecewise_2D program project readatmos_xdr rii solvelong)
set(rh_geometry_cart3d anglequad bezier_3D formal geometry piecestokes_3D
  piecewise_3D program project readatmos_xdr rii solvelong)
foreach(pair plane1d:rh_geom1d cart2d:rh_geom2d cart3d:rh_geom3d)
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 dir)
  list(GET pair 1 lib)
  set(sources)
  foreach(name ${rh_geometry_${dir}})
    list(APPEND sources ${RH_SRC}/geometry/${dir}/${name}.c)
  endforeach()
  add_library(${lib} STATIC ${sources})
  target_include_directories(${lib} PUBLIC ${RH_SRC}/geometry PRIVATE ${RH_SRC}/program)
  target_link_libraries(${lib} PUBLIC rh)
endforeach()
add_library(rh_geometry_select STATIC ${RH_SRC}/geometry/select.c)
target_link_libraries(rh_geometry_select PUBLIC rh_geom1d rh_geom2d rh_geom3d)
add_library(rh_geometry INTERFACE)
target_link_libraries(rh_geometry INTERFACE rh_geometry_select)

# rh_io_geometry (Q-78 b): the output files of the geometries (the HDF5 parts of
# result.h5, the reader of the geometry.out of a keyword run, the ASCII table of
# the 1-D ray mode), which the geometry libraries above no longer write. The XDR
# writers of geometry.out and flux.out are in rh_convert_geom1d, 2d, 3d (Q-123).
# One library per geometry (rh_io_geom1d, ...: the
# writers use the geometry.h of their geometry, whose types clash, and their
# names are per geometry), and rh_io_geometry (src/io/geomwriters.c), which
# chooses by topology as select.c does and is what programs link, with
# rh_io. They call the core; neither the core nor the geometries call them.
set(rh_io_geom_plane1d readgeom_xdr writeraytable h5result)
set(rh_io_geom_cart2d h5result)
set(rh_io_geom_cart3d h5result)
foreach(pair plane1d:rh_io_geom1d cart2d:rh_io_geom2d cart3d:rh_io_geom3d)
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 dir)
  list(GET pair 1 lib)
  set(sources)
  foreach(name ${rh_io_geom_${dir}})
    list(APPEND sources ${RH_SRC}/geometry/${dir}/${name}.c)
  endforeach()
  add_library(${lib} STATIC ${sources})
  target_link_libraries(${lib} PUBLIC rh_io)
endforeach()
add_library(rh_io_geometry STATIC ${RH_SRC}/io/geomwriters.c)
target_link_libraries(rh_io_geometry PUBLIC rh_io_geom1d rh_io_geom2d rh_io_geom3d)

# The XDR writers of geometry.out and flux.out of each geometry (Q-123: rh-convert only; the
# selection by topology is src/convert/writegeometry.c, in rh_convert)
foreach(pair plane1d:rh_convert_geom1d cart2d:rh_convert_geom2d cart3d:rh_convert_geom3d)
  string(REPLACE ":" ";" pair ${pair})
  list(GET pair 0 dir)
  list(GET pair 1 lib)
  add_library(${lib} STATIC ${RH_SRC}/geometry/${dir}/writegeom_xdr.c ${RH_SRC}/geometry/${dir}/writeflux_xdr.c)
  target_link_libraries(${lib} PUBLIC rh_io)
endforeach()

# rh_program_main (Q-73 b): the main of rh (src/program/run.c: rhProgramMain,
# rhRunProgram, ray.c). Program layer, so outside librh.a; it calls the geometries and
# the file side, which it links, and the program side of src/program
# (fatal.c, options.c, stop.c, signals.c), which every program that links it has
# (rh_program with CLI).
# rh_program_atmos (Q-74 c): the program's reading of the atmosphere and the
# boundary radiation (src/program/atmosread.c: rh_io parses, the geometry's
# build_atmos and assign_boundary build). Linked by rh_program_main and by the
# test drivers that read an atmosphere (twosolves, stoptest).
add_library(rh_program_atmos STATIC ${RH_SRC}/program/atmosread.c ${RH_SRC}/program/atmosinput.c ${RH_SRC}/program/readonlyreport.c)
target_include_directories(rh_program_atmos PUBLIC ${RH_SRC}/program ${RH_SRC}/geometry)
target_link_libraries(rh_program_atmos PUBLIC rh_io)

# rh_program_build (Q-120): the per-geometry setup that rh and rh-convert --to-state share
# (src/program/build.c): the state of a program for a geometry, and the build of the model
# and the atmosphere of a run (rhProgramBuild), with hooks for what a mode adds.
add_library(rh_program_build STATIC ${RH_SRC}/program/build.c ${RH_SRC}/program/depthgrid.c)
target_include_directories(rh_program_build PUBLIC ${RH_SRC}/program ${RH_SRC}/geometry)
target_link_libraries(rh_program_build PUBLIC rh_geometry rh_io rh_program_atmos)

# rh_convert (Q-116, Q-120, Q-123): the keyword front end that rh-convert is, in src/convert: the
# keyword file reader (readInputKeywords over the options of the core, the list files, ray.input),
# with the keyword table, its setters and its checks (legacykeywords.c, readvalue.c, legacycheck.c:
# out of librh since F-24 Q-163, ctest librh_no_legacy_symbols),
# its conversion to a TOML document with the read-back check (convert.c), the names the keyword
# front end sets, the readers of the restart files of a keyword run (called by hook from
# rh_io_write), --to-state (the files of an old run to state.h5, result.h5 and the ray files) and,
# since Q-123, the XDR writers of the output files of a keyword run (write*_xdr.c, writej.c,
# writejgas.c, writegeometry.c, with the writers of each geometry in rh_convert_geom1d, 2d, 3d).
# rh does not link it: it reads TOML only and writes HDF5 only. The unit tests of the readers and
# writers link it.
set(rh_convert_srcs readkeywords legacykeywords legacycheck readvalue readlists readrayinput convert legacydata legacynames legacyrestart
  tostate tostateresult tostateray tostaterun
  writeatmos_xdr writeatom_xdr writecoll_xdr writedamp_xdr writeinput_xdr writemetal_xdr writemolec_xdr
  writeopac_xdr writespect_xdr writepops_xdr writeradrate_xdr writej writejgas writegeometry)
set(sources)
foreach(name ${rh_convert_srcs})
  list(APPEND sources ${RH_SRC}/convert/${name}.c)
endforeach()
add_library(rh_convert STATIC ${sources})
target_include_directories(rh_convert PUBLIC ${RH_SRC}/convert)
target_link_libraries(rh_convert PUBLIC rh_program_build rh_io rh_io_geometry rh_geometry
  rh_convert_geom1d rh_convert_geom2d rh_convert_geom3d)
target_link_libraries(rh_convert PRIVATE rh_hdf5)

add_library(rh_program_main STATIC ${RH_SRC}/program/run.c ${RH_SRC}/program/checkpoint.c ${RH_SRC}/program/columns.c ${RH_SRC}/program/ray.c ${RH_SRC}/program/raystate.c ${RH_SRC}/program/outputrays.c)
target_include_directories(rh_program_main PRIVATE ${RH_SRC}/program)
target_link_libraries(rh_program_main PUBLIC rh_geometry rh_io rh_io_geometry rh_program_atmos rh_program_build rh_fpetraps)

# rh_api (Q-87 b): the public C API, include/rh/rh.h, over the core, the readers
# and writers of rh_io and the 1-D geometry (the shared library, rh_shared, has the readers only). The geometries
# of select.c come with it; the API is 1-D only. Tests of src/api: tests/api.
add_library(rh_api STATIC ${RH_SRC}/api/version.c ${RH_SRC}/api/error.c ${RH_SRC}/api/options.c ${RH_SRC}/api/objects.c
            ${RH_SRC}/api/atmos.c ${RH_SRC}/api/solver.c ${RH_SRC}/api/synthmu.c ${RH_SRC}/api/interpitop.c)
target_include_directories(rh_api PRIVATE ${RH_SRC}/api)
target_link_libraries(rh_api PUBLIC rh_io rh_geometry)
target_link_libraries(rh_api PRIVATE tomlc17)

# tomlc17 (third_party/tomlc17, unmodified, MIT): the TOML parser of
# readtoml.c, built without the warning flags of RH and linked by rh_io only.
add_library(tomlc17 STATIC third_party/tomlc17/tomlc17.c)
target_include_directories(tomlc17 PUBLIC third_party/tomlc17)
target_link_libraries(rh_io_read PRIVATE tomlc17)

# librh.so (Q-87 c): the shared library of the public API (include/rh/rh.h):
# the core, the plane-parallel geometry (and select1d.c, its rhSelectGeometry),
# the readers (rh_io_read: no HDF5, no writer) and src/api, with tomlc17 and
# sha256 inside. It is built from the sources again, with -fPIC and
# -fvisibility=hidden, so that the static libraries of the programs are not
# touched. Only the calls of include/rh/rh.h (RH_API) are exported, and a
# version script (src/api/librh.map) says rh_* and nothing else on Linux.
# The readers of rh_io_read that read from the loader's bytes (Q-146); what opens files is
# not in the library: readinput (the file named by -i), atmosio and readlines (FILE readers
# of the programs). filehash (the hash of a file, for the scratch files) and xdrutil (the XDR
# writers' string) are in rh_io_write (Q-148).
set(librh_io_read_srcs readtoml showconfig listkeys tomlkeys tomlwrite readray readtables
  readmodelfiles datapaths readspecies)
set(librh_sources ${rh_sources})
foreach(name ${librh_io_read_srcs})
  list(APPEND librh_sources ${RH_SRC}/io/${name}.c)
endforeach()
foreach(name ${rh_geometry_plane1d})
  list(APPEND librh_sources ${RH_SRC}/geometry/plane1d/${name}.c)
endforeach()
list(APPEND librh_sources ${RH_SRC}/api/select1d.c
     ${RH_SRC}/api/version.c ${RH_SRC}/api/error.c ${RH_SRC}/api/options.c ${RH_SRC}/api/objects.c
     ${RH_SRC}/api/atmos.c ${RH_SRC}/api/solver.c ${RH_SRC}/api/synthmu.c ${RH_SRC}/api/interpitop.c
     third_party/tomlc17/tomlc17.c third_party/sha256/sha256.c)
# the sources of the shared library, relative to the source tree, for the scan of the abort sites
# (ctest librh_no_abort_growth)
set(RH_LIBRH_SOURCE_LIST "")
foreach(src ${librh_sources})
  cmake_path(ABSOLUTE_PATH src BASE_DIRECTORY ${PROJECT_SOURCE_DIR} NORMALIZE OUTPUT_VARIABLE abs)
  file(RELATIVE_PATH rel ${PROJECT_SOURCE_DIR} ${abs})
  string(APPEND RH_LIBRH_SOURCE_LIST "${rel}\n")
endforeach()
file(WRITE ${CMAKE_BINARY_DIR}/librh_sources.txt "${RH_LIBRH_SOURCE_LIST}")
add_library(rh_shared SHARED ${librh_sources})
set_target_properties(rh_shared PROPERTIES OUTPUT_NAME rh C_VISIBILITY_PRESET hidden
  POSITION_INDEPENDENT_CODE ON VERSION ${PROJECT_VERSION} SOVERSION ${RH_VERSION_MAJOR})
foreach(dir include runtime numerics physics transfer nlte model io geometry program api)
  target_include_directories(rh_shared PRIVATE ${RH_SRC}/${dir})
endforeach()
target_include_directories(rh_shared PRIVATE third_party/tomlc17 third_party/sha256)
# no file functions of readtoml.c and tomlc17.c in the library (Q-146)
target_compile_definitions(rh_shared PRIVATE RH_NO_FILES TOML_NO_FILE)
target_include_directories(rh_shared PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
                           $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_link_libraries(rh_shared PRIVATE rh_options rh_xdr_headers Threads::Threads)
if(RH_MATH_LIBRARY)
  target_link_libraries(rh_shared PRIVATE ${RH_MATH_LIBRARY})
endif()
# the third-party files are built without the warnings of RH, as tomlc17 and sha256 are
set_source_files_properties(third_party/tomlc17/tomlc17.c third_party/sha256/sha256.c
                            PROPERTIES COMPILE_OPTIONS "-w")
set_source_files_properties(${RH_SRC}/io/datapaths.c PROPERTIES COMPILE_DEFINITIONS
                            "RH_DATA_DIR=\"${CMAKE_INSTALL_FULL_DATADIR}/rh\"")
# Intel's compilers link their runtime (libimf, libsvml, ...) statically into
# executables but dynamically into a shared library: a client would need the
# oneAPI environment to load librh.so. Link it in (libsvml); libimf (-static-intel
# does not take it into a shared library) is left out: the math library of the C library
# serves, as for the gcc build.
if(CMAKE_C_COMPILER_ID MATCHES "Intel")
  target_link_options(rh_shared PRIVATE -static-intel -no-intel-lib=libimf)
endif()
if(NOT APPLE)
  set_target_properties(rh_shared PROPERTIES LINK_DEPENDS ${RH_SRC}/api/librh.map)
  target_link_options(rh_shared PRIVATE -Wl,--version-script=${RH_SRC}/api/librh.map -Wl,--no-undefined)
endif()
install(TARGETS rh_shared LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(DIRECTORY include/rh DESTINATION ${CMAKE_INSTALL_INCLUDEDIR} FILES_MATCHING PATTERN "*.h")

# rh_fpetraps (Q-79 b): the floating-point traps and their SIGFPE handler
# (src/program/fpehandler.c), which the core does not have: the programs
# (rh and the test drivers) call SetFPEtraps, so every program with a command
# line links this library (rh_program CLI)
add_library(rh_fpetraps STATIC ${RH_SRC}/program/fpehandler.c)
target_include_directories(rh_fpetraps PRIVATE ${RH_SRC}/program)
target_link_libraries(rh_fpetraps PUBLIC rh)
if(RH_HAVE_FEENABLEEXCEPT)
  set_property(SOURCE ${RH_SRC}/program/fpehandler.c APPEND PROPERTY
               COMPILE_DEFINITIONS HAVE_FEENABLEEXCEPT)
endif()
if(RH_HAVE_EXECINFO_H)
  set_property(SOURCE ${RH_SRC}/program/fpehandler.c APPEND PROPERTY
               COMPILE_DEFINITIONS HAVE_EXECINFO_H)
endif()

# --- Programs --------------------------------------------------------------

# rh_program(TARGET NAME [CLI] [NOINSTALL] [GEOMETRY] [MAIN] [ATMOS] SOURCES...): an executable
# called NAME in the build directory of the current directory (rh: build/rh).
# It is installed as INSTALL_NAME (default NAME); a test driver (NOINSTALL)
# is not. GEOMETRY links rh_geometry (Q-73): the programs of the
# geometries and the drivers that use one, not the tools. MAIN (Q-73 b) links
# rh_program_main, the one main (it needs CLI and GEOMETRY). ATMOS links
# rh_program_atmos (and so rh_io), for a driver that reads an atmosphere. Every program and
# tool gets the program side of src/program (Q-60): fatal.c, the end of a run on an error, which librh.a does not contain;
# with CLI also RH's command line (options.c, GNU options, Q-61) and the stop
# request (stop.c, Q-52: the file STOP_RH, Q-79 b: signals, signals.c) and the floating-point traps
# (rh_fpetraps).
#
# --version prints the version of RH and the `git describe` of the source
# tree, written to rh_version.h in the build tree at every build (the target
# rh_version, src/program/rh_version.cmake); the header changes only when
# the version does, so an unchanged one rebuilds nothing.
set(RH_GENERATED_DIR ${PROJECT_BINARY_DIR}/generated)
find_package(Git QUIET)
# What the provenance of the output files (Q-99) says about the build: the
# compiler, the flags and the build type, as configured
string(TOUPPER "${CMAKE_BUILD_TYPE}" RH_BUILD_TYPE_UPPER)
string(STRIP "${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${RH_BUILD_TYPE_UPPER}}" RH_BUILD_FLAGS)
add_custom_target(rh_version ALL
  COMMAND ${CMAKE_COMMAND} -DSRC=${PROJECT_SOURCE_DIR}
          -DTEMPLATE=${RH_SRC}/program/rh_version.h.in
          -DOUT=${RH_GENERATED_DIR}/rh_version.h -DVERSION=${PROJECT_VERSION}
          -DGIT=${GIT_EXECUTABLE}
          "-DCOMPILER=${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}"
          "-DBUILD_TYPE=${CMAKE_BUILD_TYPE}" "-DFLAGS=${RH_BUILD_FLAGS}"
          -P ${RH_SRC}/program/rh_version.cmake
  BYPRODUCTS ${RH_GENERATED_DIR}/rh_version.h
  VERBATIM)
# rh_io writes the provenance of the output files (h5provenance.c): the
# generated header must exist before it is compiled
add_dependencies(rh_io_write rh_version)
target_include_directories(rh_io_write PRIVATE ${RH_GENERATED_DIR})
# rh_version_string() of the API (src/api/version.c) returns RH_VERSION_FULL of the same header
add_dependencies(rh_api rh_version)
add_dependencies(rh_shared rh_version)
target_include_directories(rh_api PRIVATE ${RH_GENERATED_DIR})
target_include_directories(rh_shared PRIVATE ${RH_GENERATED_DIR})

function(rh_program target name)
  cmake_parse_arguments(P "CLI;NOINSTALL;GEOMETRY;MAIN;ATMOS" "INSTALL_NAME" "" ${ARGN})
  set(program_sources ${RH_SRC}/program/fatal.c)
  if(P_CLI)
    list(APPEND program_sources ${RH_SRC}/program/options.c
         ${RH_SRC}/program/stop.c ${RH_SRC}/program/signals.c)
  endif()
  add_executable(${target} ${P_UNPARSED_ARGUMENTS} ${program_sources})
  if(P_CLI)
    add_dependencies(${target} rh_version)
  endif()
  # MAIN brings rh_fpetraps, rh_geometry and rh_io_geometry with it (rh_io, too,
  # below): a second mention of a static library makes Apple's ld warn
  if(P_CLI AND NOT P_MAIN)
    target_link_libraries(${target} PRIVATE rh_fpetraps)
  endif()
  set_target_properties(${target} PROPERTIES OUTPUT_NAME ${name})
  target_include_directories(${target} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}
                             ${RH_SRC}/program ${RH_GENERATED_DIR})
  if(NOT P_MAIN AND NOT P_ATMOS)
    target_link_libraries(${target} PRIVATE rh_io)
  endif()
  if(P_ATMOS)
    target_link_libraries(${target} PRIVATE rh_program_atmos)
  endif()
  if(P_GEOMETRY AND NOT P_MAIN)
    target_link_libraries(${target} PRIVATE rh_geometry rh_io_geometry)
  endif()
  if(P_MAIN)
    target_link_libraries(${target} PRIVATE rh_program_main)
  endif()
  if(NOT P_INSTALL_NAME)
    set(P_INSTALL_NAME ${name})
  endif()
  if(NOT P_NOINSTALL)
    install(PROGRAMS $<TARGET_FILE:${target}> TYPE BIN RENAME ${P_INSTALL_NAME})
  endif()
endfunction()

# The one program, build/rh (the target is rh_main: rh is the library)
rh_program(rh_main rh CLI GEOMETRY MAIN ${RH_SRC}/program/rh.c)
# rh-convert (Q-120): the keyword file to TOML, and --to-state (src/convert)
rh_program(rh_convert_main rh-convert CLI GEOMETRY ${RH_SRC}/convert/main.c)
target_link_libraries(rh_convert_main PRIVATE rh_convert)
# The test driver of the ray state (Q-80 a, tests/e2e/ray_state.py): rh with rays
# from the state of the run after it
rh_program(rh_raystatetest raystatetest CLI NOINSTALL GEOMETRY MAIN ${RH_SRC}/program/raystatetest.c)
# The two test drivers (twosolves, stoptest), in build/rhf1d
add_subdirectory(src/geometry/plane1d rhf1d)
if(RH_BUILD_TOOLS)
  add_subdirectory(tools)
endif()
if(RH_BUILD_G2GEN)
  add_subdirectory(tools/g2tables)
endif()

# --- Smoke tests -----------------------------------------------------------
# The program, run where it finds no input, must fail cleanly with RH's
# own error message rather than crash. The physics regression suite is
# tests/run_tests.py.

enable_testing()
foreach(prog rh_main)
  add_test(NAME start_${prog} COMMAND ${prog}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(start_${prog} PROPERTIES
    PASS_REGULAR_EXPRESSION "TERMINATING_ERROR"
    FAIL_REGULAR_EXPRESSION "Sanitizer|runtime error|Segmentation|FATAL ERROR")
endforeach()

# --- Unit tests --------------------------------------------------------------

add_subdirectory(tests/unit)
include(tests/header_check.cmake)

# librh.a ends no process (Q-60, Q-7): no undefined reference to exit and its
# relatives, nor to the program side (src/program). abort is allowed
# (RH_ASSERT, the checked allocators), and must be visible to nm, which is the
# check's positive control.
add_test(NAME librh_no_exit
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIB=$<TARGET_FILE:rh>
                 -P ${PROJECT_SOURCE_DIR}/tests/check_no_exit.cmake)
set_tests_properties(librh_no_exit PROPERTIES LABELS unit)

# rh writes no XDR file (Q-123): none of the XDR writers is in the executable (they are in rh_convert, which rh does not
# link); rh-convert, which compares the geometry.out and flux.out of an old run with what the writers write, has two.
add_test(NAME rh_no_xdr_writers
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DPROG=$<TARGET_FILE:rh_main> -DPRESENT=rhWriteResultH5
                 -DCONTROL_PROG=$<TARGET_FILE:rh_convert_main> -DCONTROL_SYMBOL=rhWriteGeometry
                 -P ${PROJECT_SOURCE_DIR}/tests/check_no_xdr_writers.cmake)
set_tests_properties(rh_no_xdr_writers PROPERTIES LABELS unit)

# librh.a touches no file (Q-70, phase 5): no undefined reference to the
# file-I/O functions (fopen, open, mmap, pread/pwrite, xdrstdio_create, ...,
# with their glibc variants) except the (object, symbol) pairs of the
# allow-list, which may only shrink. Same nm requirements as librh_no_exit.
# A stale allow-list pair fails on Linux with GCC (where the list was made), and
# is only reported elsewhere.
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_C_COMPILER_ID STREQUAL "GNU")
  set(RH_STRICT_STALE ON)
else()
  set(RH_STRICT_STALE OFF)
endif()
add_test(NAME librh_no_files
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIB=$<TARGET_FILE:rh>
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/librh_file_allowlist.txt
                 -DSTRICT_STALE=${RH_STRICT_STALE}
                 -P ${PROJECT_SOURCE_DIR}/tests/check_no_files.cmake)
set_tests_properties(librh_no_files PROPERTIES LABELS unit)

# librh.so as a whole (Q-149): the undefined symbols, the larger set (fopen, fmemopen, open, stat, every
# xdr*), no allow-list (see the header of the script). nm -D on Linux, nm -u on macOS, skipped there if nm
# fails. The control is a shared library that uses fopen, fmemopen, stat, open and xdr*: the script must
# fail on it and name them.
if(APPLE)
  set(RH_NM_UNDEF "-u")
  set(RH_NM_SKIP ON)
else()
  set(RH_NM_UNDEF "-D --undefined-only")
  set(RH_NM_SKIP OFF)
endif()
add_test(NAME librh_so_no_files
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} "-DNMFLAGS=${RH_NM_UNDEF}" -DLIB=$<TARGET_FILE:rh_shared>
                 -DSKIP_IF_NM_FAILS=${RH_NM_SKIP} -P ${PROJECT_SOURCE_DIR}/tests/check_so_no_files.cmake)
add_library(so_files_control SHARED tests/so_files_control.c)
target_compile_options(so_files_control PRIVATE -w)
add_test(NAME librh_so_no_files_control
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} "-DNMFLAGS=${RH_NM_UNDEF}" -DLIB=$<TARGET_FILE:so_files_control>
                 -DPOSITIVE=fopen -DMIN_SYMBOLS=3 -DSKIP_IF_NM_FAILS=${RH_NM_SKIP}
                 -P ${PROJECT_SOURCE_DIR}/tests/check_so_no_files.cmake)
set_tests_properties(librh_so_no_files librh_so_no_files_control PROPERTIES LABELS unit
  SKIP_REGULAR_EXPRESSION "SKIP:")
set_tests_properties(librh_so_no_files_control PROPERTIES
  PASS_REGULAR_EXPRESSION "functions:[ \n]+fmemopen fopen open stat xdr_int xdrmem_create")

# No symbol of the legacy keyword layer (the keyword table, its setters and checks, --show-keywords) is in librh.a
# or librh.so (F-24, Q-163): they are rh-convert's (src/convert). The list of symbols is in the script. nm reads the
# whole symbol table (the hidden symbols of librh.so included); the positive control is optionsDerive, which the
# core defines. On macOS a failure of nm is a skip, as for librh_so_no_files.
foreach(pair librh:rh librh_so:rh_shared)
  string(REPLACE ":" ";" pair "${pair}")
  list(GET pair 0 tname)
  list(GET pair 1 target)
  add_test(NAME ${tname}_no_legacy_symbols
           COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIB=$<TARGET_FILE:${target}> -DSKIP_IF_NM_FAILS=${RH_NM_SKIP}
                   -P ${PROJECT_SOURCE_DIR}/tests/check_no_legacy_symbols.cmake)
  set_tests_properties(${tname}_no_legacy_symbols PROPERTIES LABELS unit SKIP_REGULAR_EXPRESSION "SKIP:")
endforeach()

# The geometry archives are core too for phase 5 (Q-74 c): the same check on each,
# with its allow-list. POSITIVE is a symbol every geometry archive uses (nm cannot
# see builtins; abort is not called by the geometries themselves). rh_geometry_select
# (select.c) holds no file call and is not checked. MIN_SYMBOLS is only a floor
# that shows nm read the archive: since Q-78 b (writers moved out) macOS nm lists
# 46 to 48 symbols for the 1-D and 2-D archives (Linux about 200).
foreach(g 1d 2d 3d)
  add_test(NAME geom${g}_no_files
           COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIB=$<TARGET_FILE:rh_geom${g}>
                   -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/geom${g}_file_allowlist.txt
                   -DSTRICT_STALE=${RH_STRICT_STALE} -DPOSITIVE=Fail -DMIN_SYMBOLS=20
                   -P ${PROJECT_SOURCE_DIR}/tests/check_no_files.cmake)
  set_tests_properties(geom${g}_no_files PROPERTIES LABELS unit)
endforeach()

# librh holds no unreviewed writable global state (Q-129, LIBRARY.md C3): nm over the archives that
# make up librh and over librh.so; every writable data or bss symbol is in the allow-list with the
# reason it is safe. A stale entry fails on Linux with GCC (see librh_no_files). The control runs
# the same script on an archive with a writable global and expects the failure to name it.
# Not registered in a sanitizer build, which turns const data into writable data.
if(NOT RH_SANITIZE)
set(RH_GLOBALS_DEFINES)
if(RH_ALLOC_FAULTS)
  list(APPEND RH_GLOBALS_DEFINES RH_ALLOC_FAULTS)
endif()
set(RH_GLOBALS_LIBS $<TARGET_FILE:rh>$<SEMICOLON>$<TARGET_FILE:rh_api>$<SEMICOLON>$<TARGET_FILE:rh_io_read>$<SEMICOLON>$<TARGET_FILE:rh_io_write>$<SEMICOLON>$<TARGET_FILE:rh_geom1d>$<SEMICOLON>$<TARGET_FILE:rh_geom2d>$<SEMICOLON>$<TARGET_FILE:rh_geom3d>$<SEMICOLON>$<TARGET_FILE:rh_geometry_select>$<SEMICOLON>$<TARGET_FILE:tomlc17>$<SEMICOLON>$<TARGET_FILE:sha256>$<SEMICOLON>$<TARGET_FILE:rh_shared>)
add_test(NAME librh_no_globals
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} "-DLIBS=${RH_GLOBALS_LIBS}"
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/librh_globals_allowlist.txt
                 "-DDEFINES=${RH_GLOBALS_DEFINES}" -DSTRICT_STALE=${RH_STRICT_STALE}
                 -P ${PROJECT_SOURCE_DIR}/tests/check_no_globals.cmake)
set_tests_properties(librh_no_globals PROPERTIES LABELS unit)
add_library(globals_control STATIC tests/globals_control.c)
set_target_properties(globals_control PROPERTIES EXCLUDE_FROM_ALL OFF)
add_test(NAME librh_no_globals_control
         COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIBS=$<TARGET_FILE:globals_control>
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/librh_globals_allowlist.txt
                 -DMIN_SYMBOLS=1 -P ${PROJECT_SOURCE_DIR}/tests/check_no_globals.cmake)
set_tests_properties(librh_no_globals_control PROPERTIES LABELS unit
  PASS_REGULAR_EXPRESSION "globals_control.c.o controlCounter")
endif()

# The process-ending sites of librh do not grow unnoticed (Q-140, Q-134): the calls of the checked
# allocators (*OrAbort) and the RH_ASSERTs of each source file of librh.so, counted and compared with
# tests/librh_abort_allowlist.txt (see the header of the script). The control checks the script
# against an allow-list that is wrong on purpose.
add_test(NAME librh_no_abort_growth
         COMMAND ${CMAKE_COMMAND} -DROOT=${PROJECT_SOURCE_DIR} -DSOURCES=${CMAKE_BINARY_DIR}/librh_sources.txt
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/librh_abort_allowlist.txt
                 -P ${PROJECT_SOURCE_DIR}/tests/check_abort_sites.cmake)
set_tests_properties(librh_no_abort_growth PROPERTIES LABELS unit)
add_test(NAME librh_no_abort_growth_control
         COMMAND ${CMAKE_COMMAND} -DROOT=${PROJECT_SOURCE_DIR} -DSOURCES=${CMAKE_BINARY_DIR}/librh_sources.txt
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/data/abort_allowlist_control.txt
                 -P ${PROJECT_SOURCE_DIR}/tests/check_abort_sites.cmake)
set_tests_properties(librh_no_abort_growth_control PROPERTIES LABELS unit
  PASS_REGULAR_EXPRESSION "src/runtime/parallel.c: [0-9]+ \\*OrAbort calls, allow-list has 0")
# the same control for the matrices (Q-153): the scan counts the calls of matrix_double, matrix_float, matrix_int, matrix_char
add_test(NAME librh_no_abort_growth_control_matrix
         COMMAND ${CMAKE_COMMAND} -DROOT=${PROJECT_SOURCE_DIR} -DSOURCES=${CMAKE_BINARY_DIR}/librh_sources.txt
                 -DALLOWLIST=${PROJECT_SOURCE_DIR}/tests/data/abort_allowlist_control.txt
                 -P ${PROJECT_SOURCE_DIR}/tests/check_abort_sites.cmake)
set_tests_properties(librh_no_abort_growth_control_matrix PROPERTIES LABELS unit
  PASS_REGULAR_EXPRESSION "src/io/readspecies.c: [0-9]+ matrix_\\* calls, allow-list has 0")

# No function of src/ grows past the limits unnoticed (Q-6): NLOC > 150 or CCN > 50, per function, compared with
# tests/function_length_allowlist.txt (see the header of the script; needs lizard, pip install lizard==1.26.2).
# Skipped (77) without lizard unless RH_REQUIRE_LIZARD=1 (CI, rh-verify). The control scans two synthetic functions
# (tests/data/function_length_control, one over each limit) against an empty list and must report both.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME function_length_no_growth
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/check_function_length.py
                   --root ${PROJECT_SOURCE_DIR})
  set_tests_properties(function_length_no_growth PROPERTIES LABELS unit SKIP_RETURN_CODE 77)
  add_test(NAME function_length_control
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/check_function_length.py
                   --root ${PROJECT_SOURCE_DIR} --src tests/data/function_length_control
                   --allowlist ${PROJECT_SOURCE_DIR}/tests/data/function_length_allowlist_control.txt --min-functions 1)
  set_tests_properties(function_length_control PROPERTIES LABELS unit SKIP_RETURN_CODE 77
    PASS_REGULAR_EXPRESSION "controlComplexFunction: NLOC [0-9]+, CCN [0-9]+ .*controlLongFunction: NLOC [0-9]+, CCN")
endif()

# --- Tests of the public API (Q-87 b) -----------------------------------------
# tests/api/api_test.c is a client of <rh/rh.h> only: it is compiled with -I include
# and nothing else of the tree (an object library: a target that links the library
# would inherit the include directories of src/), and linked with the static library; a src/ header would not
# be found. One program, one ctest test per argument.
add_library(api_test_client OBJECT tests/api/api_test.c)
target_include_directories(api_test_client PRIVATE ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(api_test_client PRIVATE rh_options)
add_executable(api_test $<TARGET_OBJECTS:api_test_client>)
target_link_libraries(api_test PRIVATE rh_api rh_fileloader)
# The same client against librh.so only (Q-87 c): linked with the shared library and
# nothing else of the tree (no static library), so that a symbol the client needs
# that the library hides fails the link; a few cases that run the model and a solve.
add_executable(api_test_so $<TARGET_OBJECTS:api_test_client>)
target_link_libraries(api_test_so PRIVATE rh_shared rh_fileloader rh_options Threads::Threads ${RH_MATH_LIBRARY})
set(api_so_tests version good_descriptor compare loader_memory loader_none opt_unknown_key opt_refused_stores state_views threads interleaved log_stop shared_solvers stop_shared inversion)
set(api_tests
  status_names version good_descriptor compare
  bad_size bad_ndep_one bad_ndep_two bad_ndep_zero bad_ndep_negative bad_ndep_absurd bad_id_unterminated
  bad_scale_unknown bad_scale_zero bad_depth_null bad_depth_repeated bad_depth_decreasing
  bad_depth_negative bad_depth_nan bad_height_increasing bad_gravity_zero bad_gravity_nan
  bad_T_null bad_T_zero bad_T_negative bad_T_nan bad_T_inf bad_ne_negative bad_ne_inf bad_vel_nan
  bad_vturb_negative bad_nH_negative bad_nH_nan bad_nH_missing_tau bad_field_partial
  bad_field_two_of_three bad_field_B_negative bad_field_nan bad_itop_zero_size
  bad_itop_sizes_without_data bad_itop_negative
  bad_ne_nan bad_ne_zero bad_vel_inf bad_field_B_inf bad_tau500_not_monotonic bad_itop_nan bad_itop_overflow
  opt_unknown_key opt_bad_literal opt_null_args opt_load_invalid opt_set_replaces opt_refused_stores
  opt_refused_output opt_refused_other opt_ignored_keys opt_load_atomic opt_locale opt_caps opt_polarized_mode opt_literal_string opt_bad_enum opt_missing_files tables_missing_file
  args_env args_model args_solver
  loader_memory loader_missing loader_none
  state_init_without_atmos state_solve_without_atmos state_solve_without_init
  state_synthesize_without_init state_second_solve state_warm_without_kept state_views
  state_itop_size state_stale_intensity state_failed_solve state_refusals_keep state_moving_atmosphere state_polarized_atmosphere
  interleaved threads warm repeat mol_atmos_repeat log_stop shared_solvers stop_shared inversion jgas_thread_exit
  ckpt_anderson ckpt_newton ckpt_fixed ckpt_errlimit ckpt_crd ckpt_t2 ckpt_t4 ckpt_ring ckpt_reject ckpt_dropped ckpt_relative ckpt_per_block ckpt_bg ckpt_bg_newton ckpt_now ckpt_refuse ckpt_corrupt ckpt_identity
  ckpt_compact_anderson ckpt_compact_newton ckpt_compact_fixed ckpt_compact_ne ckpt_compact_refuse
  stats synthmu_nodes synthmu_nodes_hybrid synthmu_nodes_full synthmu_nodes_moving synthmu_many synthmu_lte synth_repeat synthmu_refuse synthmu_itop synthmu_stokes synthmu_threads synthmu_restore)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/api-tmp)
foreach(t ${api_tests})
  add_test(NAME api_${t} COMMAND api_test ${t} ${PROJECT_SOURCE_DIR}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/api-tmp)
  set_tests_properties(api_${t} PROPERTIES LABELS api TIMEOUT 300)
  # under ASan the leak check is on and a finding is fatal (Q-130; the default is
  # on for Linux x86 but not for every platform)
  if(RH_SANITIZE MATCHES "address")
    set_property(TEST api_${t} APPEND PROPERTY ENVIRONMENT "ASAN_OPTIONS=detect_leaks=1:halt_on_error=1:exitcode=99")
  endif()
endforeach()
# mol_atmos_repeat writes its CO molecule file into the working directory: its own, so that
# api_compare, which lists api-tmp, does not see it when the tests run in parallel
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/api-tmp-mol)
set_tests_properties(api_mol_atmos_repeat PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/api-tmp-mol)
foreach(t ${api_so_tests})
  add_test(NAME api_so_${t} COMMAND api_test_so ${t} ${PROJECT_SOURCE_DIR}
           WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/api-tmp)
  set_tests_properties(api_so_${t} PROPERTIES LABELS api TIMEOUT 300)
endforeach()
if(NOT APPLE)
  add_test(NAME api_so_symbols
           COMMAND ${CMAKE_COMMAND} -DNM=${CMAKE_NM} -DLIB=$<TARGET_FILE:rh_shared> -DMIN_SYMBOLS=20
                   -P ${PROJECT_SOURCE_DIR}/tests/check_so_symbols.cmake)
  set_tests_properties(api_so_symbols PROPERTIES LABELS api)
endif()

# --- End-to-end tests ---------------------------------------------------------
# Whole runs of the programs on problems with exact properties (label
# "e2e"); the scripts need only a Python 3 interpreter.

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  # Every e2e test goes through this function: label, timeout, and TMPDIR in
  # the build tree. The scripts keep their runs in a temporary directory,
  # removed when the test passes, and /tmp can be a small filesystem.
  # SKIP_RETURN_CODE 77: the tests read the HDF5 outputs (rhtest.h5out), which needs numpy and h5py.
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp)
  function(rh_add_e2e name script)
    add_test(NAME e2e_${name}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/e2e/${script}.py
                     ${ARGN} --src ${PROJECT_SOURCE_DIR})
    set_tests_properties(e2e_${name} PROPERTIES
      LABELS e2e TIMEOUT 900 SKIP_RETURN_CODE 77
      ENVIRONMENT "TMPDIR=${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp;RH_H5_CHECK=1")
  endfunction()
  rh_add_e2e(stokes_1d stokes_1d --rh $<TARGET_FILE:rh_main>)
  # Writes to result.h5 made to fail (B-160): an LD_PRELOAD shim, so Linux and no sanitizer (which wants to be the first
  # library loaded); needs h5py
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT RH_SANITIZE)
    add_library(rh_failwrite SHARED tests/e2e/failwrite.c)
    target_link_libraries(rh_failwrite PRIVATE ${CMAKE_DL_LIBS})
    # icx links its own runtime (libsvml, libimf, ...) dynamically, and a preloaded library does not find it through
    # the program's run path: the shim takes it statically (B-160)
    if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
        target_link_options(rh_failwrite PRIVATE -static-intel)
    endif()
    set_target_properties(rh_failwrite PROPERTIES C_STANDARD 11 LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp)
    rh_add_e2e(hdf5_retry hdf5_retry --rh $<TARGET_FILE:rh_main> --shim $<TARGET_FILE:rh_failwrite>)
  endif()
  rh_add_e2e(columns columns --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(examples_read examples_read --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(columns_threads columns_threads --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(columns_rerun columns_rerun --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(columns_depthcut columns_depthcut --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(depth_refine depth_refine --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(depth_refine_accuracy depth_refine_accuracy --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(depth_warm depth_warm --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(prd_hybrid prd_hybrid --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(quiet_log quiet_log --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solver_g solver_g --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solver_anderson solver_anderson --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(convergence_report convergence_report --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solver_default solver_default --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solveray_cosines solveray_cosines --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(ray3d_boundary ray3d_boundary --rh $<TARGET_FILE:rh_main>)
  set_tests_properties(e2e_ray3d_boundary PROPERTIES SKIP_RETURN_CODE 77)
  rh_add_e2e(solver_newton solver_newton --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solver_ng_restart solver_ng_restart --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(hydrostatic_final hydrostatic_final --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(pops_file pops_file --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(background_reuse background_reuse --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(background_layout background_layout --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(background_store background_store --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(scratch_headed scratch_headed --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(passive_atoms passive_atoms --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(kurucz_zeeman kurucz_zeeman --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(molecules_input molecules_input --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(active_molecules active_molecules --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(formal_failure formal_failure --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(cli_options cli_options --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(list_keys list_keys --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(solver_failure_2d solver_failure_2d --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(bezier2_path bezier2_path --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(stop_path stop_path
      --stoptest $<TARGET_FILE:rhf1d_stoptest> --rhconvert $<TARGET_FILE:rh_convert_main>)
  # two_solves runs in groups of its modes (Q-137), each its own ctest, so that none runs long enough to
  # time out on a loaded host; e2e_two_solves_groups fails unless the groups together are exactly the
  # default modes of the script (a new mode must be put in a group)
  set(RH_TWO_SOLVES_GROUP_shared shared sharedmol sharedrev lines)
  set(RH_TWO_SOLVES_GROUP_reuse fresh freshmem solve atmos threads itop)
  set(RH_TWO_SOLVES_GROUP_other other grow refuse refusethenother iterate approx)
  set(RH_TWO_SOLVES_GROUP_warm warmsame warmt warmcold warmrules)
  set(RH_TWO_SOLVES_GROUP_solveinfo solveinfo)
  set(RH_TWO_SOLVES_GROUPS shared reuse other warm solveinfo)
  set(_two_solves_spec "")
  foreach(_g IN LISTS RH_TWO_SOLVES_GROUPS)
    list(JOIN RH_TWO_SOLVES_GROUP_${_g} "," _modes)
    string(APPEND _two_solves_spec "${_modes}|")
    rh_add_e2e(two_solves_${_g} two_solves --modes ${_modes}
        --twosolves $<TARGET_FILE:rhf1d_twosolves> --rh $<TARGET_FILE:rh_main>)
  endforeach()
  string(REGEX REPLACE "[|]$" "" _two_solves_spec "${_two_solves_spec}")
  rh_add_e2e(two_solves_groups two_solves --check-groups "${_two_solves_spec}")
  rh_add_e2e(jgas_buffer jgas_buffer --twosolves $<TARGET_FILE:rhf1d_twosolves>
      --rhconvert $<TARGET_FILE:rh_convert_main>)
  rh_add_e2e(shared_model shared_model --sharedmodel $<TARGET_FILE:rhf1d_sharedmodel>
      --rhconvert $<TARGET_FILE:rh_convert_main>)
  rh_add_e2e(api_vs_rh api_vs_rh --rh $<TARGET_FILE:rh_main> --apitest $<TARGET_FILE:api_test>)
  if(RH_ALLOC_FAULTS)
    # One test per variant (e2e_alloc_nomem_<variant>), so ctest runs them side by side and
    # each stays under its timeout: the whole set took 323 s on hazel and more than 1800 s
    # under ASan after Q-143, and it grows with each conversion (Q-144). The variants with
    # a p run the rh program (2-D, 3-D, 2-D Stokes, gcheck, non-ICE, [[output.rays]], the Stokes run with
    # the files of the stores, a configuration with a problem); the slow ones (the angle-dependent PRD, a minute a run;
    # the tables, 8 s a run) take only the first failure of the routines they exist for,
    # p3d, stokes and actmol (6 s a run, many allocations) the first of each allocation site. Only default also runs the program with one
    # failure (the part after the variants)
    set(RH_NOMEM_VARIANTS default newton fixed approx warm moving kurucz mol errlim ng synthmu stokes actmol bgscat
        tables hydro full fullng p2d p3d p2dstokes pgcheck pnonice prays pstokes1d pbad)
    set(RH_NOMEM_ARGS_full --routines PRDAngleScatter,prdAngleIntegrateRange,prdAngleBlockSizes)
    set(RH_NOMEM_ARGS_fullng --routines Redistribute,PRDAngleScatter)
    set(RH_NOMEM_ARGS_tables --routines readFudgeTable,readWaveTable)
    set(RH_NOMEM_ARGS_p3d --first-only)
    set(RH_NOMEM_ARGS_stokes --first-only)
    set(RH_NOMEM_ARGS_actmol --first-only)
    foreach(v IN LISTS RH_NOMEM_VARIANTS)
      set(_nomem_args ${RH_NOMEM_ARGS_${v}})
      if(NOT v STREQUAL "default")
        list(APPEND _nomem_args --no-program)
      endif()
      rh_add_e2e(alloc_nomem_${v} alloc_nomem --rh $<TARGET_FILE:rh_main> --apitest $<TARGET_FILE:api_test>
          --variants ${v} --jobs 4 ${_nomem_args})
      set_tests_properties(e2e_alloc_nomem_${v} PROPERTIES TIMEOUT 1800 PROCESSORS 4)
    endforeach()
  endif()
  rh_add_e2e(restart_files restart_files
      --twosolves $<TARGET_FILE:rhf1d_twosolves> --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(prd_rebuild prd_rebuild --rh $<TARGET_FILE:rh_main>)
  set_tests_properties(e2e_prd_rebuild PROPERTIES TIMEOUT 1800) # angle-dependent PRD, about 190 s (F-31, F-33)
  rh_add_e2e(state_restart state_restart --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(opacity_fudge opacity_fudge --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(kurucz_vdw kurucz_vdw --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(ray_imu ray_imu --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(ray_prd_angles ray_prd_angles --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(ray_ne_state ray_ne_state --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(ray_state ray_state
      --rh $<TARGET_FILE:rh_main> --raystate $<TARGET_FILE:rh_raystatetest>)
  rh_add_e2e(readonly readonly
      --rh $<TARGET_FILE:rh_main> --raystate $<TARGET_FILE:rh_raystatetest>
      --twosolves $<TARGET_FILE:rhf1d_twosolves>)
  rh_add_e2e(output_rays output_rays --rh $<TARGET_FILE:rh_main>)
  # the order of the HDF5 outputs (state, result, diagnostics) and what a failed write takes down (B-159); needs h5py
  rh_add_e2e(output_order output_order --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(synth_mu_rays synth_mu_rays --rh $<TARGET_FILE:rh_main> --apitest $<TARGET_FILE:api_test>)
  rh_add_e2e(run_stats run_stats --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(signals signals --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(checkpoint checkpoint --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(output_writers output_writers
      --rh $<TARGET_FILE:rh_main> --twosolves $<TARGET_FILE:rhf1d_twosolves>)
  # The 3-D runs take about 50 s each; under a sanitizer the test keeps the
  # 3-D case at the level of the configuration (--config-only-3d)
  set(rh_program_args)
  if(RH_SANITIZE)
    set(rh_program_args --config-only-3d)
  endif()
  rh_add_e2e(rh_program rh_program
      --rh $<TARGET_FILE:rh_main> ${rh_program_args})
  rh_add_e2e(help_text help_text --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(toml_equivalence toml_equivalence --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(show_config show_config --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(convert convert --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(convert_program convert_program --rh $<TARGET_FILE:rh_main> --rhconvert $<TARGET_FILE:rh_convert_main>)
  # rh --convert --to-state: the restart files of a keyword run to state.h5 (Q-107)
  rh_add_e2e(convert_to_state convert_to_state --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(convert_to_result convert_to_result --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(convert_to_rays convert_to_rays --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(toml_errors toml_errors --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(data_tables data_tables --rh $<TARGET_FILE:rh_main>
             --build-dir ${PROJECT_BINARY_DIR})
  rh_add_e2e(eddington eddington --rh $<TARGET_FILE:rh_main>)
  # The quantity reader and the comparison by value against the files of real runs (Q-97); needs numpy
  rh_add_e2e(quantities quantities --rh $<TARGET_FILE:rh_main>)
  # result.h5 of a TOML run (Q-99): opened by netCDF4, h5netcdf and xarray, equal bytes from equal runs (skipped without them)
  rh_add_e2e(hdf5_files hdf5_files --rh $<TARGET_FILE:rh_main>)
  rh_add_e2e(hdf5_writers hdf5_writers --rh $<TARGET_FILE:rh_main>)
  # rhanalyze reads the HDF5 files of a TOML run into the objects it builds from the XDR files of the keyword run (Q-101); needs h5py
  rh_add_e2e(rhanalyze_hdf5 rhanalyze_hdf5 --rh $<TARGET_FILE:rh_main>)
  # the input-atmosphere generators of rhanalyze, replacing the IDL ones (Q-102); needs numpy
  rh_add_e2e(atmos_generators atmos_generators --rh $<TARGET_FILE:rh_main>)
  set_tests_properties(e2e_atmos_generators PROPERTIES SKIP_RETURN_CODE 77)
  set_tests_properties(e2e_rhanalyze_hdf5 PROPERTIES SKIP_RETURN_CODE 77)
  set_tests_properties(e2e_hdf5_writers PROPERTIES SKIP_RETURN_CODE 77)
  set_tests_properties(e2e_hdf5_files PROPERTIES SKIP_RETURN_CODE 77)
  set_tests_properties(e2e_quantities PROPERTIES SKIP_RETURN_CODE 77)

  if(RH_BUILD_TOOLS)
    rh_add_e2e(waveinfo waveinfo
        --waveinfo $<TARGET_FILE:waveinfo>)
  endif()

  # The Python bindings (Q-90): the ctypes mirror of the structs of <rh/rh.h> against the layout this compiler gives
  # them. tests/api/layout.c is compiled with -I include and nothing else and is not linked with the library; the
  # test needs Python only (not numpy, not the library).
  add_executable(api_layout tests/api/layout.c)
  target_include_directories(api_layout PRIVATE ${PROJECT_SOURCE_DIR}/include)
  add_test(NAME py_layout
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/python/test_layout.py
                   --layout $<TARGET_FILE:api_layout> --src ${PROJECT_SOURCE_DIR})
  set_tests_properties(py_layout PROPERTIES LABELS "python;api" TIMEOUT 120)

  # The classes of the bindings against librh.so (Q-90). They need numpy and the library (RH_LIBRARY) and are skipped
  # (exit status 77) without. py_reference solves the FAL-C column with api_test_so (the same librh.so) and writes the
  # intensity and populations that py_api compares with, bit for bit.
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/py-tmp)
  set(RH_PY_ENV "RH_LIBRARY=$<TARGET_FILE:rh_shared>;PYTHONPATH=${PROJECT_SOURCE_DIR}/python;TMPDIR=${CMAKE_CURRENT_BINARY_DIR}/py-tmp")
  function(rh_add_py name script)
    add_test(NAME py_${name}
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/python/${script}.py ${ARGN}
                     --src ${PROJECT_SOURCE_DIR}
             WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/py-tmp)
    set_tests_properties(py_${name} PROPERTIES LABELS python TIMEOUT 600 SKIP_RETURN_CODE 77
                         ENVIRONMENT "${RH_PY_ENV}")
  endfunction()
  rh_add_py(options test_options)
  rh_add_py(version test_version)
  rh_add_py(reference make_reference --apitest $<TARGET_FILE:api_test_so> --out ${CMAKE_CURRENT_BINARY_DIR}/py-tmp)
  set_tests_properties(py_reference PROPERTIES FIXTURES_SETUP pyref)
  # bit for bit with gcc; with icx the C reference client differs at the 1e-13 level: icx links Intel's libimf statically
  # into the executable, which exports pow, sin and cos, and those interpose on librh.so's references to libm (the
  # executable comes first in the symbol lookup); Python and a gcc client use glibc's and agree exactly
  if(CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    set(RH_PY_API_RTOL --rtol 1e-10)
  endif()
  rh_add_py(api test_api --dump ${CMAKE_CURRENT_BINARY_DIR}/py-tmp ${RH_PY_API_RTOL})
  set_tests_properties(py_api PROPERTIES FIXTURES_REQUIRED pyref)
  rh_add_py(synthmu test_synthmu)
  rh_add_py(threads test_threads)
  rh_add_py(interrupt test_interrupt)
  rh_add_py(logging test_logging)
  rh_add_py(loader test_loader)

  # The readers and comparisons of tests/rhtest, on synthetic files
  add_test(NAME unit_rhtest
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/unit/test_rhtest.py)
  set_tests_properties(unit_rhtest PROPERTIES LABELS unit TIMEOUT 120)

  # The once-per-layout cache of the netCDF check of the HDF5 files (Q-138); needs h5py, skipped
  # (exit status 77) without it
  add_test(NAME unit_h5check_cache
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/unit/test_h5check_cache.py)
  set_tests_properties(unit_h5check_cache PROPERTIES LABELS unit TIMEOUT 120 SKIP_RETURN_CODE 77)

  # The quantity reader, the schema of docs/OUTPUT.md and the comparison by value (Q-97); needs
  # numpy and is skipped (exit status 77) without it
  add_test(NAME unit_quantities
           COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/unit/test_quantities.py)
  set_tests_properties(unit_quantities PROPERTIES LABELS unit TIMEOUT 120 SKIP_RETURN_CODE 77
    ENVIRONMENT TMPDIR=${CMAKE_CURRENT_BINARY_DIR}/e2e-tmp)
endif()

# --- Test labels and cost (Q-156) ---------------------------------------------
# Labels: every test has a family label (unit, api, e2e, python; smoke for the
# program start-up test), and the tests that check the source or the built
# artifacts (no exit, no files, no globals, header and function-length checks,
# the symbol count of the shared library) carry `check` besides their family.
# `slow` marks the tests that take 60 s or more (measured; column "cost"
# below), so `ctest -LE slow` is a quick broad run.
set_tests_properties(start_rh_main PROPERTIES LABELS smoke)
get_property(RH_ALL_TESTS DIRECTORY PROPERTY TESTS)
foreach(t ${RH_ALL_TESTS})
  if(t MATCHES "_no_(exit|files|globals|abort_growth|xdr_writers)|^function_length_|^headers_self_contained$|^api_so_symbols$")
    set_property(TEST ${t} APPEND PROPERTY LABELS check)
  endif()
endforeach()

# Cost: ctest starts the tests with the highest COST first. Without it, ctest
# orders by the times of an earlier run (Testing/Temporary/CTestCostData.txt),
# which a fresh build directory (CI, rh-verify) does not have; the long tests
# then start in registration order, late, and set the end of the run. One table
# for all tests, not a number at each add_test: "regex cost", the cost in
# seconds as measured on a loaded 48-thread host (rounded; they need to order
# the tests, not predict them); the first row that matches a test name decides;
# a test no row matches keeps cost 0 and goes after these. A cost of 60 or more
# also gives the label `slow`. When a test gets slower than 60 s, add a row.
set(RH_TEST_COST_TABLE
  "^e2e_alloc_nomem_(pbad|tables|p3d|pgcheck)$|20"
  "^e2e_alloc_nomem_(errlim|hydro|actmol)$|290"
  "^e2e_alloc_nomem_(warm|prays)$|235"
  "^e2e_alloc_nomem_(fixed|newton)$|190"
  "^e2e_alloc_nomem_(approx|moving|synthmu|stokes|ng|mol|default|kurucz|full)$|150"
  "^e2e_alloc_nomem_|90"
  "^e2e_ray_imu$|280"
  "^e2e_restart_files$|200"
  "^e2e_output_rays$|190"
  "^e2e_rh_program$|185"
  "^e2e_hdf5_files$|170"
  "^e2e_checkpoint$|155"
  "^e2e_columns$|150"
  "^e2e_ray_state$|130"
  "^e2e_prd_rebuild$|190"
  "^api_synthmu_nodes_full$|130"
  "^e2e_(columns_rerun|hdf5_writers)$|115"
  "^e2e_state_restart$|110"
  "^e2e_columns_threads$|100"
  "^e2e_(solver_default|rhanalyze_hdf5|stokes_1d)$|90"
  "^e2e_two_solves_(other|shared)$|70"
  "^e2e_(prd_hybrid|convert_to_rays|api_vs_rh|atmos_generators)$|65"
  "^e2e_(toml_equivalence|ray_ne_state|readonly)$|60")
foreach(t ${RH_ALL_TESTS})
  foreach(row ${RH_TEST_COST_TABLE})
    string(FIND "${row}" "|" bar REVERSE)
    string(SUBSTRING "${row}" 0 ${bar} re)
    math(EXPR bar1 "${bar} + 1")
    string(SUBSTRING "${row}" ${bar1} -1 cost)
    if(t MATCHES "${re}")
      set_tests_properties(${t} PROPERTIES COST ${cost})
      if(cost GREATER_EQUAL 60)
        set_property(TEST ${t} APPEND PROPERTY LABELS slow)
      endif()
      break()
    endif()
  endforeach()
endforeach()

message(STATUS "RH ${PROJECT_VERSION}: build type ${CMAKE_BUILD_TYPE}, "
               "O3=${RH_O3}, native=${RH_NATIVE}, sanitize='${RH_SANITIZE}', "
               "warnings=${RH_WARNINGS}, werror=${RH_WERROR}")
