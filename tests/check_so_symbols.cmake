# Q-87 c: librh.so exports the public API and nothing else. nm -D --defined-only
# lists the dynamic symbols that the library defines; each must start with rh_
# (the linker's own _init, _fini, _edata, _end, __bss_start, and __gmon_start__
# aside). The undefined ones must not come from HDF5 (the writers are not in the
# library). Positive controls: the symbol count is at least MIN_SYMBOLS (the calls of
# include/rh/rh.h) and rh_solver_solve is among them.
#
#   cmake -DNM=<nm> -DLIB=<librh.so> -DMIN_SYMBOLS=<n> -P check_so_symbols.cmake

execute_process(COMMAND ${NM} -D --defined-only ${LIB} OUTPUT_VARIABLE out RESULT_VARIABLE rc
                ERROR_VARIABLE err)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "nm failed on ${LIB}: ${err}")
endif()
string(REPLACE "\n" ";" lines "${out}")
set(count 0)
set(bad)
set(seen_solve FALSE)
foreach(l ${lines})
  if(l STREQUAL "")
    continue()
  endif()
  string(REGEX REPLACE "^[0-9a-fA-F ]* [A-Za-z] " "" name "${l}")
  string(REGEX REPLACE "@.*$" "" name "${name}")
  if(name MATCHES "^(_init|_fini|_edata|_end|__bss_start|__gmon_start__)$")
    continue()
  endif()
  math(EXPR count "${count}+1")
  if(NOT name MATCHES "^rh_")
    list(APPEND bad ${name})
  endif()
  if(name STREQUAL "rh_solver_solve")
    set(seen_solve TRUE)
  endif()
endforeach()
if(bad)
  message(FATAL_ERROR "${LIB} defines symbols that do not start with rh_: ${bad}")
endif()
if(count LESS MIN_SYMBOLS OR NOT seen_solve)
  message(FATAL_ERROR "${LIB}: ${count} symbols (expected at least ${MIN_SYMBOLS}, with rh_solver_solve); nm output not read?")
endif()

execute_process(COMMAND ${NM} -D --undefined-only ${LIB} OUTPUT_VARIABLE undef)
if(undef MATCHES "(^|[ \n])_?H5")
  message(FATAL_ERROR "${LIB} references HDF5: the writers must not be in the shared library")
endif()
# no file and no XDR function among the undefined symbols: ctest librh_so_no_files (Q-149, check_so_no_files.cmake)
message(STATUS "${LIB}: ${count} exported symbols, all rh_*; no HDF5")
