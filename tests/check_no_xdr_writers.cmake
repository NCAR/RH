# Q-123: rh writes no XDR file: the writers of the output files of a keyword run (writeAtmos, writeSpectrum, writeJ,
# writeOpacity, ...) are in rh_convert, which only rh-convert and the unit tests link. Fails when the program has one of
# them defined (T or t), as a symbol of the executable.
#
# Positive controls: the program defines PRESENT (a symbol of rh_io that rh has, which shows nm read the executable), and
# with -DCONTROL_PROG=<rh-convert> and -DCONTROL_SYMBOL=<symbol> that other program defines the symbol, so that the
# list of forbidden names is not one that nothing has.
#
#   cmake -DNM=<nm> -DPROG=<rh> -DPRESENT=<symbol> [-DCONTROL_PROG=<rh-convert> -DCONTROL_SYMBOL=<symbol>]
#         -P check_no_xdr_writers.cmake

cmake_policy(SET CMP0057 NEW)   # IN_LIST in script mode (no cmake_minimum_required here)

if(NOT NM OR NOT PROG OR NOT PRESENT)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DPROG=<program> -DPRESENT=<symbol> -P check_no_xdr_writers.cmake")
endif()

function(defined_symbols prog result)
  execute_process(COMMAND ${NM} ${prog} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT rc EQUAL 0 OR out STREQUAL "")
    message(FATAL_ERROR "${NM} ${prog} failed (${rc}): ${err}")
  endif()
  string(REPLACE "\n" ";" lines "${out}")
  set(names "")
  foreach(line IN LISTS lines)
    if(line MATCHES "^[0-9a-fA-F]+[ \t]+[Tt][ \t]+_?([A-Za-z0-9_]+)$")
      list(APPEND names "${CMAKE_MATCH_1}")
    endif()
  endforeach()
  set(${result} "${names}" PARENT_SCOPE)
endfunction()

set(forbidden writeInput writeAtmos rhWriteGeometry writeSpectrum writeJ writeJgas jgasWrite rhWriteFlux writeAtom
    writePopulations writeRadRate writeCollisionRate writeDamping writeMolPops writeOpacity writeMetals writeMolecules
    writeGeometry_1D writeGeometry_2D writeGeometry_3D writeFlux_1D writeFlux_2D writeFlux_3D)

defined_symbols(${PROG} names)
if(NOT PRESENT IN_LIST names)
  message(FATAL_ERROR "${PROG} does not define ${PRESENT}: nm does not read this executable, the check means nothing")
endif()
set(found "")
foreach(f IN LISTS forbidden)
  if(f IN_LIST names)
    list(APPEND found "${f}")
  endif()
endforeach()
if(found)
  string(REPLACE ";" ", " found "${found}")
  message(FATAL_ERROR "${PROG} defines XDR writers: ${found} (they are in rh_convert, Q-123)")
endif()

if(CONTROL_PROG)
  defined_symbols(${CONTROL_PROG} cnames)
  if(NOT CONTROL_SYMBOL IN_LIST cnames)
    message(FATAL_ERROR "${CONTROL_PROG} does not define ${CONTROL_SYMBOL}: the list of writers is not checked against anything")
  endif()
endif()
message(STATUS "${PROG}: none of the XDR writers")
