# Q-60, Q-7: librh.a ends no process. Fails when the archive has an undefined
# reference to exit, _exit, _Exit or quick_exit, or to the program side
# (src/program: Error, ExitOnError, terminate, setOptions, setOptionsGCheck,
# parseCommandLine); abort is allowed. Symbols may carry a leading underscore
# (macOS).
#
# Positive control: the library always references abort (RH_ASSERT through
# AssertFailed, the checked allocators). If nm shows no undefined abort, it
# cannot see the references to builtins (GCC LTO objects read by an nm with
# the LTO plugin list ordinary functions but not exit or abort), and a pass
# would mean nothing: the check fails. It also fails on GCC LTO objects
# (__gnu_lto_ symbols): build the library without LTO for this check.
#
#   cmake -DNM=<nm> -DLIB=<librh.a> -P check_no_exit.cmake

if(NOT NM OR NOT LIB)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DLIB=<librh.a> -P check_no_exit.cmake")
endif()
execute_process(COMMAND ${NM} ${LIB} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc EQUAL 0 OR out STREQUAL "")
  message(FATAL_ERROR "${NM} ${LIB} failed (${rc}): ${err}")
endif()
set(forbidden "exit|_exit|_Exit|quick_exit|Error|ExitOnError|terminate|setOptions|setOptionsGCheck|parseCommandLine")
string(REPLACE "\n" ";" lines "${out}")
set(member "")
set(found "")
set(nsymbols 0)
set(nabort 0)
set(lto FALSE)
foreach(line IN LISTS lines)
  if(line MATCHES "^.*\\((.*\\.o)\\):$")
    set(member "${CMAKE_MATCH_1}")
  elseif(line MATCHES "^(.*\\.o):$")
    set(member "${CMAKE_MATCH_1}")
  elseif(line MATCHES "^[ \t]*U[ \t]+_?(${forbidden})$")
    list(APPEND found "${member}: ${CMAKE_MATCH_1}")
  elseif(line MATCHES "^[ \t]*U[ \t]+_?abort$")
    math(EXPR nabort "${nabort} + 1")
  elseif(line MATCHES " _?__gnu_lto_")
    set(lto TRUE)
  elseif(line MATCHES " [TtDdBbRrU] ")
    math(EXPR nsymbols "${nsymbols} + 1")
  endif()
endforeach()
if(lto)
  message(FATAL_ERROR "${LIB} holds GCC LTO objects (__gnu_lto_ symbols): nm does not "
                      "list references to builtins such as exit there; build without LTO "
                      "for this check")
endif()
if(nsymbols LESS 100)
  message(FATAL_ERROR "${NM} ${LIB}: only ${nsymbols} symbols read; not the library?")
endif()
if(nabort EQUAL 0)
  message(FATAL_ERROR "${NM} ${LIB}: no undefined reference to abort, which the library "
                      "always has (RH_ASSERT, the checked allocators): nm cannot see "
                      "builtin references (LTO IR?), so the check would mean nothing")
endif()
if(found)
  list(JOIN found "\n  " text)
  message(FATAL_ERROR "librh.a references what ends the process:\n  ${text}")
endif()
message(STATUS "librh.a: no reference to exit, _exit, _Exit, quick_exit or the program side "
               "(${nsymbols} symbols; abort referenced in ${nabort} objects)")
