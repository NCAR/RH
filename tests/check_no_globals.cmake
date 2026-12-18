# Q-129: librh holds no writable global state that was not looked at (LIBRARY.md C3, re-entrancy).
# nm lists the symbols of the libraries given in LIBS (archives and the shared library); every
# writable data or bss symbol (nm letters D d B b C G S s: initialised data, zero-initialised
# data, common) must be in the allow-list tests/librh_globals_allowlist.txt, one line each
#     <member> <symbol> [if=<OPTION>] # <reason>
# member is the object file of the archive (alloc.c.o) or the file name of the shared library
# (librh.so). The reason (no semicolons: file(STRINGS) splits at them) is mandatory: why the symbol is safe with several models at once (written
# once under pthread_once, atomic, never written, a test switch...). if=<OPTION> makes the entry
# valid only when the option is in -DDEFINES (the fault injection is compiled out by default;
# when the option is off a symbol of it fails the test, as it should). A line that is found and
# not listed fails the test; a listed line that is not found is stale (fails with -DSTRICT_STALE=ON,
# which CMake sets on Linux with GCC, where the list was made; else it is only printed).
#
# The shared library is checked only for the names that the archives define: it is built from the
# same sources, and the rest is the toolchain's (icx links libirc and svml statically: __libirc_*,
# __svml_*, message_catalog...). A sanitizer build instruments the const data into writable data, so
# CMake does not register the test then.
#
# Read-only data (R, r, and in a shared library the const tables with pointers that nm shows as
# d in .data.rel.ro) is not state. A shared library is therefore checked for the letters B b D C G S
# only (not d); its writable d symbols are the same objects as in the archives, which are built
# without -fPIC and show them as R or d, so those are the ones the archive check sees. Toolchain
# symbols (__bss_start, _edata, _end, completed.N) are ignored. A numeric suffix of a static local
# (key.9188) is dropped.
#
# macOS: nm letters do not tell constants from state there (s is every section but text, data and bss: strings,
# literals, __const; the const tables with pointers show as d), so nm -m is read and the section decides: only
# __DATA,__data (D d) and __bss and __common (B b) are writable. The assembler's labels (ltmp*, l_.str, lCPI*) are
# skipped. clang may merge the writable statics of a file into one symbol, _MergedGlobals, whose members are then
# not named: it is accepted if the allow-list has an entry for that member (the check is weaker there than on Linux).
#
# Positive control: the check needs at least MIN_SYMBOLS symbols read (nm sees the libraries), and
# the ctest librh_no_globals_control runs this script on an archive with a writable global and
# expects it to fail naming the symbol.
#
#   cmake -DNM=<nm> "-DLIBS=<a.a>;<b.so>" -DALLOWLIST=<file> [-DDEFINES="A;B"] [-DSTRICT_STALE=ON]
#         [-DMIN_SYMBOLS=<n>] -P check_no_globals.cmake

cmake_policy(SET CMP0057 NEW)

if(NOT NM OR NOT LIBS OR NOT ALLOWLIST)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DLIBS=<libs> -DALLOWLIST=<file> -P check_no_globals.cmake")
endif()
if(NOT MIN_SYMBOLS)
  set(MIN_SYMBOLS 100)
endif()

# archives first, the shared library after them (it needs the names the archives define)
set(ordered "")
foreach(lib IN LISTS LIBS)
  get_filename_component(base "${lib}" NAME)
  if(base MATCHES "\\.a$")
    list(PREPEND ordered "${lib}")
  else()
    list(APPEND ordered "${lib}")
  endif()
endforeach()
set(found "")
set(defined "")
set(nsymbols 0)
foreach(lib IN LISTS ordered)
  set(nmflags "")
  if(APPLE)
    set(nmflags -m)
  endif()
  execute_process(COMMAND ${NM} ${nmflags} ${lib} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
  if(NOT rc EQUAL 0)
    message(FATAL_ERROR "${NM} ${lib} failed (${rc}): ${err}")
  endif()
  if(APPLE)
    # nm -m lines: "<addr> (<segment>,<section>) [non-]external [(was a private external)] <name>",
    # "<addr> (undefined) external <name>", "<addr> (common) (alignment 2^2) external <name>"; made into the "<addr> <letter> <name>" of nm
    string(REPLACE "\n" ";" mlines "${out}")
    set(out "")
    foreach(mline IN LISTS mlines)
      if(mline MATCHES "^[0-9a-fA-F]* *\\((__[A-Za-z]+,__[A-Za-z_0-9]+|undefined|common)\\) +(\\(alignment [^)]*\\) +)?(non-external|external|weak external|weak private external|private external)( \\(was a private external\\))? +(.+)$")
        set(msec "${CMAKE_MATCH_1}")
        set(mext "${CMAKE_MATCH_3}")
        set(mname "${CMAKE_MATCH_5}")
        if(mname MATCHES "^(ltmp[0-9]+|l_.*|l[A-Z]+[0-9]+_[0-9]+)$")
          continue()   # assembler labels of the sections
        endif()
        set(mletter "r")
        if(msec STREQUAL "undefined")
          set(mletter "U")
        elseif(msec STREQUAL "__DATA,__data")
          set(mletter "d")
        elseif(msec STREQUAL "__DATA,__bss" OR msec STREQUAL "__DATA,__common" OR msec STREQUAL "common")
          set(mletter "b")
        endif()
        if(mext MATCHES "^(external|weak external)$")
          string(TOUPPER "${mletter}" mletter)
        endif()
        string(APPEND out "0000 ${mletter} ${mname}\n")
      else()
        string(APPEND out "${mline}\n")   # the member lines (lib.a(x.o):)
      endif()
    endforeach()
  endif()
  get_filename_component(base "${lib}" NAME)
  set(shared FALSE)
  if(NOT base MATCHES "\\.a$")
    set(shared TRUE)
  endif()
  set(member "${base}")
  if(shared)
    set(member "librh.so")   # librh.so.3.0.0, librh.3.dylib: one name
  endif()
  string(REPLACE "\n" ";" lines "${out}")
  foreach(line IN LISTS lines)
    if(line MATCHES "^.*\\((.*\\.o)\\):$")
      set(member "${CMAKE_MATCH_1}")
    elseif(line MATCHES "^(.*\\.o):$")
      set(member "${CMAKE_MATCH_1}")
    elseif(line MATCHES " _?__gnu_lto_")
      message(FATAL_ERROR "${lib} holds GCC LTO objects: nm cannot be relied on; build without LTO")
    elseif(line MATCHES "^[0-9a-fA-F]*[ \t]+([A-Za-z])[ \t]+([^ \t]+)$")
      set(letter "${CMAKE_MATCH_1}")
      set(sym "${CMAKE_MATCH_2}")
      math(EXPR nsymbols "${nsymbols} + 1")
      if(NOT shared AND NOT letter STREQUAL "U")
        set(dsym "${sym}")
        if(dsym MATCHES "^_(.+)$" AND APPLE)
          set(dsym "${CMAKE_MATCH_1}")
        endif()
        string(REGEX REPLACE "\\.[0-9]+$" "" dsym "${dsym}")
        list(APPEND defined "${dsym}")
      endif()
      if(shared)
        set(pattern "[BbDCGS]")
      else()
        set(pattern "[DdBbCGSs]")
      endif()
      if(letter MATCHES "^${pattern}$")
        if(sym MATCHES "^_(.+)$" AND APPLE)
          set(sym "${CMAKE_MATCH_1}")
        endif()
        string(REGEX REPLACE "\\.[0-9]+$" "" sym "${sym}")
        if(NOT sym MATCHES "^(__bss_start|_edata|_end|_bss_end__|completed)$")
          if(NOT shared OR sym IN_LIST defined)
            list(APPEND found "${member} ${sym}")
          endif()
        endif()
      endif()
    endif()
  endforeach()
endforeach()
if(nsymbols LESS ${MIN_SYMBOLS})
  message(FATAL_ERROR "${NM}: only ${nsymbols} symbols read from ${LIBS}; not the libraries?")
endif()
list(REMOVE_DUPLICATES found)
list(SORT found)

# the allow-list
file(STRINGS "${ALLOWLIST}" entries REGEX "^[^#]")
list(FILTER entries EXCLUDE REGEX "^[ \t]*$")
set(active "")
set(inactive "")
foreach(e IN LISTS entries)
  if(NOT e MATCHES "^([^ \t]+)[ \t]+([^ \t]+)[ \t]*(if=[A-Za-z_0-9]+)?[ \t]*#[ \t]*([^ \t].*)$")
    message(FATAL_ERROR "${ALLOWLIST}: bad line (need '<member> <symbol> [if=OPTION] # <reason>'):\n  ${e}")
  endif()
  set(pair "${CMAKE_MATCH_1} ${CMAKE_MATCH_2}")
  if(CMAKE_MATCH_3 STREQUAL "")
    list(APPEND active "${pair}")
  else()
    string(SUBSTRING "${CMAKE_MATCH_3}" 3 -1 opt)
    if(opt IN_LIST DEFINES)
      list(APPEND active "${pair}")
    else()
      list(APPEND inactive "${pair}")
    endif()
  endif()
endforeach()

set(new "")
foreach(p IN LISTS found)
  if(NOT p IN_LIST active)
    set(merged FALSE)
    if(APPLE AND p MATCHES "^(.+) _MergedGlobals$")
      set(mmember "${CMAKE_MATCH_1}")
      foreach(a IN LISTS active)
        if(a MATCHES "^${mmember} ")
          set(merged TRUE)   # the allow-listed statics of that member, merged by clang
        endif()
      endforeach()
    endif()
    if(NOT merged)
      list(APPEND new "${p}")
    endif()
  endif()
endforeach()
set(stale "")
foreach(p IN LISTS active)
  if(NOT p IN_LIST found)
    list(APPEND stale "${p}")
  endif()
endforeach()
if(stale)
  list(JOIN stale "\n  " text)
  if(STRICT_STALE)
    message(FATAL_ERROR "stale, remove from the allow-list ${ALLOWLIST} (no longer found):\n  ${text}")
  endif()
  message(STATUS "stale, remove from the allow-list ${ALLOWLIST}:\n  ${text}")
endif()
if(new)
  list(JOIN new "\n  " text)
  message(FATAL_ERROR "writable global state outside the allow-list (member symbol):\n  ${text}\n"
                      "Shared mutable state breaks re-entrancy (LIBRARY.md C3). Put it in the model or "
                      "solver, or, if it is safe (written once under pthread_once, atomic, never "
                      "written), add it to ${ALLOWLIST} with the reason.")
endif()
list(LENGTH found nfound)
list(LENGTH stale nstale)
message(STATUS "${nfound} writable symbols, all in the allow-list (${nstale} stale; ${nsymbols} symbols read)")
