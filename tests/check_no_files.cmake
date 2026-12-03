# Q-70 (phase 5, P5-1): librh.a touches no file. nm lists the undefined
# references of every archive member; names are normalised (below) and those in
# the file-I/O set are looked up in the allow-list tests/librh_file_allowlist.txt,
# one line "member symbol" per pair found when the guard was introduced. The
# test FAILS for a (member, symbol) pair that is found and not listed. A listed
# pair that is no longer found is only reported ("stale, remove it from the
# allow-list"): fortify variants and other platforms must not break CI, and
# phase 5 shrinks the list to empty one member at a time. The PR check is that
# no pair is stale on the gcc build.
#
# The set is about opening, mapping, reading and removing files, not about the
# log: calls on a FILE* the library was given or on stdout/stderr cannot be told
# apart from file writes by nm and are left out, namely fprintf, vfprintf,
# fputs, fputc, putc, fwrite (GCC turns fprintf(stderr, "text") into fwrite),
# fflush (alloc.c and error.c flush stdout and stderr; the log sink is a FILE*
# made by the program), printf, and write (fpehandler.c writes to STDERR_FILENO
# from a signal handler). Every object that writes a file of its own also
# references fopen or open, which are in the set. Also left out because only
# next to a listed fopen: fileno, feof, setvbuf.
#
# Normalisation: a leading underscore is dropped (macOS: _fopen; glibc's
# __names are handled first); glibc variants map to the plain name:
# fopen64 -> fopen, pread64, mmap64, ..., __xstat/__xstat64/__fxstat*/__lxstat*/
# stat64 -> stat/fstat/lstat, __open_2/__open64_2/__openat_2 -> open/openat,
# __X_chk -> X (__fread_chk, __fgets_chk, __read_chk, __pread64_chk, ...),
# __isoc99_fscanf and __isoc23_fscanf -> fscanf. A trailing 64 is dropped when
# that gives a name in the set.
#
# Positive control as in check_no_exit.cmake: the library always references
# abort; if nm shows none (GCC LTO objects), the check would mean nothing.
#
#   cmake -DNM=<nm> -DLIB=<librh.a> -DALLOWLIST=<file> -P check_no_files.cmake
#   add -DREGENERATE=<file> to write the pairs found as a new allow-list

if(NOT NM OR NOT LIB OR NOT ALLOWLIST)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> -DLIB=<librh.a> -DALLOWLIST=<file> "
                      "-P check_no_files.cmake")
endif()

set(fileio fopen freopen fdopen fclose fread fgets fgetc getc fscanf fseek fseeko ftell ftello
    rewind open openat creat close read pread pwrite lseek mmap munmap msync ftruncate
    stat fstat lstat access unlink remove rename mkdir opendir readdir xdrstdio_create
    popen tmpfile mkstemp)

function(normalise name out)
  set(n "${name}")
  if(n MATCHES "^__")
    # glibc internal names
    if(n MATCHES "^__x?stat(64)?$")
      set(n stat)
    elseif(n MATCHES "^__fxstat(64)?$")
      set(n fstat)
    elseif(n MATCHES "^__lxstat(64)?$")
      set(n lstat)
    elseif(n MATCHES "^__(open|openat)(64)?_2$")
      set(n "${CMAKE_MATCH_1}")
    elseif(n MATCHES "^__(.+)_chk$")
      set(n "${CMAKE_MATCH_1}")
    elseif(n MATCHES "^__isoc(99|23)_(.+)$")
      set(n "${CMAKE_MATCH_2}")
    endif()
  elseif(n MATCHES "^_(.+)$")
    set(n "${CMAKE_MATCH_1}")            # macOS
  endif()
  if(NOT n IN_LIST fileio AND n MATCHES "^(.+)64$" AND CMAKE_MATCH_1 IN_LIST fileio)
    set(n "${CMAKE_MATCH_1}")
  endif()
  set(${out} "${n}" PARENT_SCOPE)
endfunction()

execute_process(COMMAND ${NM} ${LIB} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT rc EQUAL 0 OR out STREQUAL "")
  message(FATAL_ERROR "${NM} ${LIB} failed (${rc}): ${err}")
endif()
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
  elseif(line MATCHES "^[ \t]*U[ \t]+([A-Za-z_0-9]+)(@.*)?$")
    set(sym "${CMAKE_MATCH_1}")
    if(sym MATCHES "^_?abort$")
      math(EXPR nabort "${nabort} + 1")
    endif()
    normalise("${sym}" nsym)
    if(nsym IN_LIST fileio)
      list(APPEND found "${member} ${nsym}")
    endif()
  elseif(line MATCHES " _?__gnu_lto_")
    set(lto TRUE)
  elseif(line MATCHES " [TtDdBbRrU] ")
    math(EXPR nsymbols "${nsymbols} + 1")
  endif()
endforeach()
if(lto)
  message(FATAL_ERROR "${LIB} holds GCC LTO objects (__gnu_lto_ symbols): nm does not "
                      "list references to builtins there; build without LTO for this check")
endif()
if(nsymbols LESS 100)
  message(FATAL_ERROR "${NM} ${LIB}: only ${nsymbols} symbols read; not the library?")
endif()
if(nabort EQUAL 0)
  message(FATAL_ERROR "${NM} ${LIB}: no undefined reference to abort, which the library "
                      "always has: nm cannot see builtin references (LTO IR?), so the "
                      "check would mean nothing")
endif()
list(REMOVE_DUPLICATES found)
list(SORT found)

if(REGENERATE)
  list(JOIN found "\n" text)
  file(WRITE "${REGENERATE}" "${text}\n")
  message(STATUS "wrote ${REGENERATE}: ${found}")
  return()
endif()

file(STRINGS "${ALLOWLIST}" allowed REGEX "^[^#]")
list(FILTER allowed EXCLUDE REGEX "^[ \t]*$")
set(new "")
foreach(p IN LISTS found)
  if(NOT p IN_LIST allowed)
    list(APPEND new "${p}")
  endif()
endforeach()
set(stale "")
foreach(p IN LISTS allowed)
  if(NOT p IN_LIST found)
    list(APPEND stale "${p}")
  endif()
endforeach()
if(stale)
  list(JOIN stale "\n  " text)
  message(STATUS "stale, remove from the allow-list ${ALLOWLIST}:\n  ${text}")
endif()
if(new)
  list(JOIN new "\n  " text)
  message(FATAL_ERROR "librh.a touches files outside the allow-list (member symbol):\n  ${text}\n"
                      "Move the file operation out of the core (phase 5); the allow-list may "
                      "only shrink")
endif()
list(LENGTH found nfound)
list(LENGTH stale nstale)
message(STATUS "librh.a: ${nfound} file-I/O pairs, all in the allow-list "
               "(${nstale} stale; ${nsymbols} symbols read)")
