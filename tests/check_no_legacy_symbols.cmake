# ctest librh_no_legacy_symbols, librh_so_no_legacy_symbols (F-24, Q-163): the keyword table of the legacy front
# end, its 20 setters, its checks and --show-keywords are rh-convert's (src/convert), and none of their symbols is in
# librh.a or librh.so. The library has no keyword table: rh reads TOML only, and the TOML reader writes the fields
# itself. A symbol counts wherever nm lists it, defined (T, t, D, d, R, r, ...) or referenced (U): a reference would
# need rh-convert's code at link time.
#
# The list is below (B14 of the design): the functions and the table that moved in Q-163, under their old names and
# under rh-convert's names, so that neither comes back into the library unnoticed. Static functions are in it too: a
# compiler that keeps a local symbol for one (nm "t") shows it, one that inlines it does not, and either way the
# check of the public ones holds. Not in it: initAngleSet, which stays in the core (B13).
# Q-170 added what else only rh-convert uses and left the library: the data paths of the legacy defaults and of
# --convert (src/convert/legacydata.c), solverName (legacycheck.c), the names of the files of a keyword run
# (legacynames.c), and the radrate-file readers of layer 2 of Q-165.
#
# nm without flags: the symbol table of an archive (member by member) or of the shared library (the local, hidden
# symbols included, which nm -D does not show; librh.so is built with -fvisibility=hidden). Names are normalised
# before the look-up: a version (@...), a macOS leading underscore, and the suffix of a GCC clone
# (markKeyword.constprop.0, .isra.0, .part.0, .cold) are dropped.
#
# Positive control: a symbol that the library always defines (-DPOSITIVE, default optionsDerive, a hidden function of
# the core) must be listed, and at least MIN_SYMBOLS lines read; else nm did not read the symbol table (a stripped
# library) and the check would mean nothing. If nm fails and -DSKIP_IF_NM_FAILS=ON the test prints "SKIP:".
#
#   cmake -DNM=<nm> -DLIB=<librh.a|librh.so> [-DPOSITIVE=<sym>] [-DMIN_SYMBOLS=<n>] [-DSKIP_IF_NM_FAILS=ON]
#         -P check_no_legacy_symbols.cmake

cmake_policy(SET CMP0057 NEW)

if(NOT NM OR NOT LIB)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DLIB=<library> -P check_no_legacy_symbols.cmake")
endif()
if(NOT POSITIVE)
  set(POSITIVE optionsDerive)
endif()
if(NOT MIN_SYMBOLS)
  set(MIN_SYMBOLS 100)
endif()

set(legacy
    # the 20 setters (src/convert/readvalue.c)
    setcharValue setintValue setdoubleValue setboolValue setAngleSet setStokesMode setThreadValue
    setInterpolate_2D setInterpolate_3D set_S_Interpolation set_S_interpolation_longchar set_S_interpolation_stokes
    setPRDangle setstartValue setnesolution setsolver setSolverVariables setAndersonCoefficients setBgOperator
    setAndersonExtrapolate
    # the keyword table and what reads it, the old names of the core (src/model/options.c, src/io/datapaths.c)
    optionsSet optionsSetSynthesised optionsFind optionsShow optionsCheckLegacy dataLegacyDefaults
    keywordKeys keywordSet markKeyword setKeywordValue setOption
    # rh-convert's names (src/convert/legacykeywords.c, legacycheck.c, readkeywords.c, convert.c)
    legacyKeywordsInit legacySet legacySetSynthesised legacyFind legacyFinish legacyKeywordGiven legacyShow
    legacyDataDefaults readInputKeywords convertConfig
    # Q-170: moved to src/convert or gone from the library
    dataPlanConvert dataLegacyDir legacyRadrateFile legacyRadrateFiles solverName popsRestartForce legacyOutputNames
    legacyRestartNames)

execute_process(COMMAND ${NM} ${LIB} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc EQUAL 0 OR out STREQUAL "")
  if(SKIP_IF_NM_FAILS)
    message(STATUS "SKIP: ${NM} ${LIB} failed (${rc}): ${err}")
    return()
  endif()
  message(FATAL_ERROR "${NM} ${LIB} failed (${rc}): ${err}")
endif()
string(REPLACE "\n" ";" lines "${out}")
set(found "")
set(count 0)
set(positive_seen FALSE)
foreach(line IN LISTS lines)
  # "address type name" (defined) or "type name" (undefined); header lines ("member.o:") have no type
  if(NOT line MATCHES "^([0-9a-fA-F]+[ \t]+)?[A-Za-z?-][ \t]+([^ \t]+)[ \t]*$")
    continue()
  endif()
  set(n "${CMAKE_MATCH_2}")
  math(EXPR count "${count} + 1")
  string(REGEX REPLACE "@.*$" "" n "${n}")
  string(REGEX REPLACE "^_" "" n "${n}")         # macOS: _optionsDerive (no symbol of RH starts with _)
  string(REGEX REPLACE "\\..*$" "" n "${n}")
  if(n STREQUAL POSITIVE)
    set(positive_seen TRUE)
  endif()
  if(n IN_LIST legacy)
    list(APPEND found "${n}")
  endif()
endforeach()
if(count LESS ${MIN_SYMBOLS})
  message(FATAL_ERROR "${NM} ${LIB}: only ${count} symbols read; not the library, or nm output not understood?")
endif()
if(NOT positive_seen)
  message(FATAL_ERROR "${NM} ${LIB}: ${POSITIVE}, which the library defines, is not listed: a stripped library, or nm "
                      "output not understood; the check would mean nothing")
endif()
list(REMOVE_DUPLICATES found)
list(SORT found)
if(found)
  list(JOIN found " " text)
  message(FATAL_ERROR "${LIB} has symbols of the legacy keyword layer:\n  ${text}\n"
                      "the keyword table, its setters and checks are rh-convert's (src/convert, F-24 Q-163)")
endif()
message(STATUS "${LIB}: ${count} symbols, none of the legacy keyword layer")
