# Every project header is self-contained (Q-9): a translation unit that
# includes only that header (twice, which also checks the include guard)
# compiles with the warnings of the project. The headers are the ones of
# include/ and src/ (the data headers of tests/unit are not). ctest
# headers_self_contained builds the object library rh_header_check; a
# header that uses a name it does not declare or include fails it.
#
# The libtirpc headers are on the include path (the headers of the XDR I/O,
# atmosio.h and what includes it, need <rpc/xdr.h>); no header includes
# <rpc/types.h> for bool_t any more, so a missing include is not hidden by them.
# include/rh/*.h also compile as C++ when a C++ compiler is configured
# (rh_header_check_cxx; the CXX language is enabled here only for that).

file(GLOB_RECURSE rh_check_headers CONFIGURE_DEPENDS RELATIVE ${PROJECT_SOURCE_DIR}
     ${PROJECT_SOURCE_DIR}/include/*.h ${PROJECT_SOURCE_DIR}/src/*.h)
list(SORT rh_check_headers)

set(rh_check_dir ${CMAKE_BINARY_DIR}/header_check)
set(rh_check_srcs)
foreach(h ${rh_check_headers})
  string(REGEX REPLACE "[/.]" "_" tu ${h})
  set(tu_file ${rh_check_dir}/${tu}.c)
  file(WRITE ${tu_file}.tmp "#include \"${PROJECT_SOURCE_DIR}/${h}\"\n#include \"${PROJECT_SOURCE_DIR}/${h}\"\n")
  file(COPY_FILE ${tu_file}.tmp ${tu_file} ONLY_IF_DIFFERENT)
  file(REMOVE ${tu_file}.tmp)
  list(APPEND rh_check_srcs ${tu_file})
endforeach()

set(rh_check_includes ${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/third_party/tomlc17
                      ${PROJECT_SOURCE_DIR}/third_party/sha256)
foreach(dir include runtime numerics physics transfer nlte model io geometry program api convert)
  list(APPEND rh_check_includes ${PROJECT_SOURCE_DIR}/src/${dir})
endforeach()

add_library(rh_header_check OBJECT EXCLUDE_FROM_ALL ${rh_check_srcs})
target_include_directories(rh_header_check PRIVATE ${rh_check_includes})
target_link_libraries(rh_header_check PRIVATE rh_options rh_hdf5 rh_xdr_headers Threads::Threads)
set(rh_check_targets rh_header_check)

include(CheckLanguage)
check_language(CXX)
if(CMAKE_CXX_COMPILER)
  enable_language(CXX)
  set(rh_check_cxx_srcs)
  file(GLOB rh_public_headers RELATIVE ${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/include/rh/*.h)
  foreach(h ${rh_public_headers})
    string(REGEX REPLACE "[/.]" "_" tu ${h})
    file(WRITE ${rh_check_dir}/${tu}.cpp.tmp "#include <${h}>\n#include <${h}>\n")
    file(COPY_FILE ${rh_check_dir}/${tu}.cpp.tmp ${rh_check_dir}/${tu}.cpp ONLY_IF_DIFFERENT)
    file(REMOVE ${rh_check_dir}/${tu}.cpp.tmp)
    list(APPEND rh_check_cxx_srcs ${rh_check_dir}/${tu}.cpp)
  endforeach()
  add_library(rh_header_check_cxx OBJECT EXCLUDE_FROM_ALL ${rh_check_cxx_srcs})
  target_include_directories(rh_header_check_cxx PRIVATE ${PROJECT_SOURCE_DIR}/include)
  list(APPEND rh_check_targets rh_header_check_cxx)
  message(STATUS "Header check: C and C++ (${CMAKE_CXX_COMPILER_ID})")
else()
  message(STATUS "Header check: C only (no C++ compiler)")
endif()

add_custom_target(rh_header_check_all DEPENDS ${rh_check_targets})
add_test(NAME headers_self_contained
         COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target rh_header_check_all)
set_tests_properties(headers_self_contained PROPERTIES LABELS unit RUN_SERIAL ON)
