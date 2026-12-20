# Q-140 (Q-134): the process-ending sites of librh do not grow unnoticed. Every call of the checked
# allocators mallocOrAbort, callocOrAbort, reallocOrAbort and strdupOrAbort, every RH_ASSERT, and (Q-153)
# every call of the matrices matrix_double, matrix_float, matrix_int and matrix_char (which end the
# process when an allocation fails; the ones sized by the model are allocMatrix* and return
# RH_E_NOMEM), in the source files that librh.so is built from, is counted per file and compared with the
# allow-list tests/librh_abort_allowlist.txt, one line per file:
#     <path> <OrAbort count> <RH_ASSERT count> [<matrix_* count>] # <reason>
# (the matrix count may be left out when it is 0). The definitions of the four in src/runtime/matrix.c
# are counted, and listed there.
# path is relative to the source tree. A file that is not in the list has no such site. The test
# fails on any difference and names the file and both counts: more is a new site (list it with its
# reason, or, for an allocation whose size grows with the model, return RH_E_NOMEM instead: see
# the contract in include/rh/rh.h); fewer means the list is to be tightened. A listed file that is
# not among the sources is stale.
#
# The list of sources is written by CMake at configure time from the sources of the shared library
# (SOURCES, one path per line, relative to the source tree). The counts are of the text of the .c
# files (comments included; the macro definitions in include/alloc.h and include/error.h and the
# inline asserts of the headers are not .c files and not counted).
#
# Positive control: at least MIN_FILES sources are read and the total count is at least MIN_SITES.
#
#   cmake -DROOT=<source tree> -DSOURCES=<file> -DALLOWLIST=<file> [-DMIN_FILES=<n>] [-DMIN_SITES=<n>]
#         -P check_abort_sites.cmake

if(NOT ROOT OR NOT SOURCES OR NOT ALLOWLIST)
  message(FATAL_ERROR "usage: cmake -DROOT=<tree> -DSOURCES=<file> -DALLOWLIST=<file> -P check_abort_sites.cmake")
endif()
if(NOT MIN_FILES)
  set(MIN_FILES 100)
endif()
if(NOT MIN_SITES)
  set(MIN_SITES 100)
endif()

# the allow-list: expected counts per file (lines may not hold semicolons: file(STRINGS) splits there)
file(STRINGS ${ALLOWLIST} allow_lines)
set(expect_files "")
foreach(line IN LISTS allow_lines)
  if(line MATCHES "^[ \t]*(#|$)")
    continue()
  endif()
  if(NOT line MATCHES "^([^ \t]+)[ \t]+([0-9]+)[ \t]+([0-9]+)[ \t]+(([0-9]+)[ \t]+)?#[ \t]*(.+)$")
    message(FATAL_ERROR "${ALLOWLIST}: cannot read the line \"${line}\" (expected: path n_orabort n_assert [n_matrix] # reason)")
  endif()
  set(f "${CMAKE_MATCH_1}")
  if(DEFINED want_abort_${f})
    message(FATAL_ERROR "${ALLOWLIST}: ${f} is listed twice")
  endif()
  set(want_abort_${f} ${CMAKE_MATCH_2})
  set(want_assert_${f} ${CMAKE_MATCH_3})
  if("${CMAKE_MATCH_5}" STREQUAL "")
    set(want_matrix_${f} 0)
  else()
    set(want_matrix_${f} ${CMAKE_MATCH_5})
  endif()
  list(APPEND expect_files ${f})
endforeach()

file(STRINGS ${SOURCES} sources)
set(nfiles 0)
set(total 0)
set(problems "")
foreach(f IN LISTS sources)
  if(NOT f MATCHES "\\.c$")
    continue()
  endif()
  if(NOT EXISTS ${ROOT}/${f})
    message(FATAL_ERROR "${SOURCES}: ${f} does not exist under ${ROOT}")
  endif()
  math(EXPR nfiles "${nfiles} + 1")
  file(READ ${ROOT}/${f} text)
  string(REGEX MATCHALL "(^|[^A-Za-z0-9_])(malloc|calloc|realloc|strdup)OrAbort[ \t]*\\(" m "${text}")
  list(LENGTH m n_abort)
  string(REGEX MATCHALL "(^|[^A-Za-z0-9_])RH_ASSERT[ \t]*\\(" m "${text}")
  list(LENGTH m n_assert)
  string(REGEX MATCHALL "(^|[^A-Za-z0-9_])matrix_(double|float|int|char)[ \t]*\\(" m "${text}")
  list(LENGTH m n_matrix)
  math(EXPR total "${total} + ${n_abort} + ${n_assert} + ${n_matrix}")
  set(w_abort 0)
  set(w_assert 0)
  set(w_matrix 0)
  if(DEFINED want_abort_${f})
    set(w_abort ${want_abort_${f}})
    set(w_assert ${want_assert_${f}})
    set(w_matrix ${want_matrix_${f}})
    list(REMOVE_ITEM expect_files ${f})
  endif()
  if(NOT n_abort EQUAL w_abort)
    list(APPEND problems "${f}: ${n_abort} *OrAbort calls, allow-list has ${w_abort}")
  endif()
  if(NOT n_assert EQUAL w_assert)
    list(APPEND problems "${f}: ${n_assert} RH_ASSERT, allow-list has ${w_assert}")
  endif()
  if(NOT n_matrix EQUAL w_matrix)
    list(APPEND problems "${f}: ${n_matrix} matrix_* calls, allow-list has ${w_matrix}")
  endif()
endforeach()
foreach(f IN LISTS expect_files)
  list(APPEND problems "${f}: listed in the allow-list, but not a source of librh.so")
endforeach()

if(nfiles LESS ${MIN_FILES} OR total LESS ${MIN_SITES})
  message(FATAL_ERROR "read ${nfiles} sources with ${total} sites (expected at least ${MIN_FILES} and ${MIN_SITES}): "
                      "the source list ${SOURCES} or the scan is broken")
endif()
if(problems)
  string(REPLACE ";" "\n  " text "${problems}")
  message(FATAL_ERROR "the process-ending sites of librh differ from ${ALLOWLIST}:\n  ${text}\n"
                      "A higher count is a new site: list it with its reason in the allow-list (an allocation sized by the "
                      "model returns RH_E_NOMEM instead, see Q-134); a lower count: lower the list.")
endif()
message(STATUS "librh_no_abort_growth: ${nfiles} sources, ${total} sites, as listed")
