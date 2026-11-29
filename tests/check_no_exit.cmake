# Q-60, Q-7: librh.a ends no process. Fails when the archive has an undefined
# reference to exit, _exit, _Exit or quick_exit, or to the program side's Error
# and ExitOnError (src/program/fatal.c); abort is allowed. Symbols may carry
# a leading underscore (macOS).
#
#   cmake -DNM=<nm> -DLIB=<librh.a> -P check_no_exit.cmake

if(NOT NM OR NOT LIB)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DLIB=<librh.a> -P check_no_exit.cmake")
endif()
execute_process(COMMAND ${NM} ${LIB} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc EQUAL 0 OR out STREQUAL "")
  message(FATAL_ERROR "${NM} ${LIB} failed (${rc}): ${err}")
endif()
string(REPLACE "\n" ";" lines "${out}")
set(member "")
set(found "")
set(nsymbols 0)
foreach(line IN LISTS lines)
  if(line MATCHES "^.*\\((.*\\.o)\\):$" OR line MATCHES "^(.*\\.o):$")
    set(member "${CMAKE_MATCH_1}")
  elseif(line MATCHES "^[ \t]*U[ \t]+_?(exit|_exit|_Exit|quick_exit|Error|ExitOnError)$")
    list(APPEND found "${member}: ${CMAKE_MATCH_1}")
  elseif(line MATCHES " [TtDdBbRrU] ")
    math(EXPR nsymbols "${nsymbols} + 1")
  endif()
endforeach()
if(nsymbols LESS 100)
  message(FATAL_ERROR "${NM} ${LIB}: only ${nsymbols} symbols read; not the library?")
endif()
if(found)
  list(JOIN found "\n  " text)
  message(FATAL_ERROR "librh.a references what ends the process:\n  ${text}")
endif()
message(STATUS "librh.a: no reference to exit, _exit, _Exit, quick_exit, Error or ExitOnError (${nsymbols} symbols)")
