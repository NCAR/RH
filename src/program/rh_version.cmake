# rh_version.cmake (Q-61): writes rh_version.h, the version that --version
# prints, at every build (the target rh_version in CMakeLists.txt). The git
# part comes from `git describe --always --dirty` only when the source tree
# is the top of its own git checkout, so a tree unpacked inside another
# repository does not take that repository's commit. The header is replaced
# only when its content changes (copy_if_different): an unchanged version
# recompiles and relinks nothing.
#
# cmake -DSRC=<source dir> -DTEMPLATE=<rh_version.h.in> -DOUT=<header>
#       -DVERSION=<project version> [-DGIT=<git executable>] [-DCOMPILER=<id version>]
#       [-DBUILD_TYPE=<type>] [-DFLAGS=<flags>] -P rh_version.cmake

set(DESCRIBE "")
if(GIT)
  execute_process(COMMAND ${GIT} -C ${SRC} rev-parse --show-toplevel
                  OUTPUT_VARIABLE top OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE result ERROR_QUIET)
  if(result EQUAL 0 AND top)
    file(REAL_PATH "${top}" top_real)
    file(REAL_PATH "${SRC}" src_real)
    if(top_real STREQUAL src_real)
      execute_process(COMMAND ${GIT} -C ${SRC} describe --always --dirty
                      OUTPUT_VARIABLE describe OUTPUT_STRIP_TRAILING_WHITESPACE
                      RESULT_VARIABLE result ERROR_QUIET)
      if(result EQUAL 0)
        set(DESCRIBE "${describe}")
      endif()
    endif()
  endif()
endif()

set(FULL "${VERSION}")
if(DESCRIBE)
  set(FULL "${VERSION} (${DESCRIBE})")
endif()

# the build, for the provenance of the output files (Q-99): as C string
# contents, so backslashes and quotes are escaped
foreach(var COMPILER BUILD_TYPE FLAGS)
  string(REPLACE "\\" "\\\\" ${var} "${${var}}")
  string(REPLACE "\"" "\\\"" ${var} "${${var}}")
endforeach()

configure_file(${TEMPLATE} ${OUT}.tmp @ONLY)
execute_process(COMMAND ${CMAKE_COMMAND} -E copy_if_different ${OUT}.tmp ${OUT})
file(REMOVE ${OUT}.tmp)
