# ctest librh_so_no_files (Q-149): librh.so touches no file and links no XDR library. The undefined
# symbols of the shared library as a whole (the core, the readers, the geometry, the API, with
# tomlc17 and sha256 inside) are read with nm and none may be in the set below; there is no
# allow-list (it was never needed: Q-146 to Q-148 took every file operation out). The older guard
# librh_no_files (check_no_files.cmake) reads the archive librh.a, member by member, and misses
# what that script's smaller set leaves out (fmemopen, most xdr_*) and the readers and the API,
# which are not in librh.a.
#
# The set: opening (fopen, freopen, fdopen, fmemopen, fopencookie, open, openat, creat), reading and
# positioning (fclose, fread, fgets, fgetc, getc, getline, getdelim, fscanf, fseek*, ftell*, rewind,
# read, pread, pwrite, lseek, ungetc, fgetpos, fsetpos), mapping, status and the file system (mmap,
# munmap, msync, stat, fstat, lstat, fstatat, statx, access, unlink, remove, rename, mkdir, rmdir,
# readlink, realpath, chdir, opendir, readdir, closedir, dup, dup2, fsync, fdatasync, ftruncate,
# popen, tmpfile, mkstemp, mkostemp), the HDF5 entry points of files, and every symbol that starts
# with xdr (xdr_int, xdrmem_create, xdrstdio_create, ...). Not in it, as in check_no_files.cmake:
# the log (fprintf, fputs, fputc, fwrite, fflush, write on stderr and stdout).
#
# Names are normalised before the look-up: the version (@GLIBC_2.2.5) and a macOS suffix ($DARWIN_EXTSN,
# $INODE64, $NOCANCEL) are dropped; macOS's leading underscore is dropped; glibc's variants map to the
# plain name (fopen64, open64, pread64, __xstat, __xstat64, __fxstat*, __lxstat*, stat64, __open_2,
# __open64_2, __openat_2, __X_chk, __isoc99_fscanf, __isoc23_fscanf, newfstatat, X_unlocked).
#
# nm: on Linux `nm -D --undefined-only` (the dynamic symbols; a stripped library still has them), on
# macOS `nm -u` (NMFLAGS says which: the CMake side chooses). The lines are read as "U name"
# (GNU, llvm-nm -D), as "name" (Apple nm -u) or as "w name" (a weak reference, which counts too).
# If nm does not run (rc != 0) and -DSKIP_IF_NM_FAILS=ON (set on macOS only) the test prints "SKIP:"
# and ctest records it as skipped; elsewhere it fails.
#
# Positive controls: at least MIN_SYMBOLS undefined symbols, and one named by -DPOSITIVE (default
# malloc) is among them; with these nm demonstrably read the library. The control test
# librh_so_no_files_control runs this script on tests/so_files_control.c, built as a shared library,
# and expects the failure to name each forbidden symbol it uses.
#
#   cmake -DNM=<nm> "-DNMFLAGS=-D --undefined-only" -DLIB=<librh.so> [-DPOSITIVE=<sym>]
#         [-DMIN_SYMBOLS=<n>] [-DSKIP_IF_NM_FAILS=ON] -P check_so_no_files.cmake

cmake_policy(SET CMP0057 NEW)

if(NOT NM OR NOT LIB)
  message(FATAL_ERROR "usage: cmake -DNM=<nm> \"-DNMFLAGS=...\" -DLIB=<librh.so> -P check_so_no_files.cmake")
endif()
if(NOT POSITIVE)
  set(POSITIVE malloc)
endif()
if(NOT MIN_SYMBOLS)
  set(MIN_SYMBOLS 30)
endif()
if(NOT NMFLAGS)
  set(NMFLAGS "-D --undefined-only")
endif()
separate_arguments(nmflags UNIX_COMMAND "${NMFLAGS}")

set(fileio fopen freopen fdopen fmemopen fopencookie fclose fread fgets fgetc getc getline getdelim
    fscanf fseek fseeko ftell ftello rewind open openat creat read pread pwrite lseek mmap munmap
    msync ftruncate stat fstat lstat fstatat statx access unlink remove rename mkdir rmdir readlink
    realpath chdir opendir readdir closedir dup dup2 fgetpos fsetpos ungetc fsync fdatasync popen
    tmpfile mkstemp mkostemp H5Fcreate H5Fopen H5Fclose)

function(normalise name out)
  set(n "${name}")
  string(REGEX REPLACE "@.*$" "" n "${n}")
  string(REGEX REPLACE "\\$.*$" "" n "${n}")       # macOS: fopen$DARWIN_EXTSN, stat$INODE64, open$NOCANCEL
  if(n MATCHES "^__")
    if(n MATCHES "^__x?stat(64)?$")
      set(n stat)
    elseif(n MATCHES "^__fxstat(64)?$")
      set(n fstat)
    elseif(n MATCHES "^__lxstat(64)?$")
      set(n lstat)
    elseif(n MATCHES "^__fxstatat(64)?$")
      set(n fstatat)
    elseif(n MATCHES "^__(open|openat)(64)?_2$")
      set(n "${CMAKE_MATCH_1}")
    elseif(n MATCHES "^__(.+)_chk$")
      set(n "${CMAKE_MATCH_1}")
    elseif(n MATCHES "^__isoc(99|23)_(.+)$")
      set(n "${CMAKE_MATCH_2}")
    endif()
    if(n MATCHES "^__(.+)_unlocked(_chk)?$")
      set(n "${CMAKE_MATCH_1}")
    endif()
  elseif(n MATCHES "^_(.+)$")
    set(n "${CMAKE_MATCH_1}")                      # macOS: _fopen
  endif()
  if(n STREQUAL "newfstatat")
    set(n fstatat)
  endif()
  if(n MATCHES "^(.+)_unlocked(_chk)?$")
    set(n "${CMAKE_MATCH_1}")
  endif()
  if(NOT n IN_LIST fileio AND n MATCHES "^(.+)64$" AND CMAKE_MATCH_1 IN_LIST fileio)
    set(n "${CMAKE_MATCH_1}")
  endif()
  set(${out} "${n}" PARENT_SCOPE)
endfunction()

execute_process(COMMAND ${NM} ${nmflags} ${LIB} RESULT_VARIABLE rc OUTPUT_VARIABLE out
                ERROR_VARIABLE err)
if(NOT rc EQUAL 0 OR out STREQUAL "")
  if(SKIP_IF_NM_FAILS)
    message(STATUS "SKIP: ${NM} ${NMFLAGS} ${LIB} failed (${rc}): ${err}")
    return()
  endif()
  message(FATAL_ERROR "${NM} ${NMFLAGS} ${LIB} failed (${rc}): ${err}")
endif()
string(REPLACE "\n" ";" lines "${out}")
set(found "")
set(count 0)
set(positive_seen FALSE)
foreach(line IN LISTS lines)
  if(line MATCHES ":$")
    continue()                                   # a header line ("file:"), not a symbol
  endif()
  if(line MATCHES "^[ \t]*([UwWv][ \t]+)?([^ \t]+)[ \t]*$")
    set(raw "${CMAKE_MATCH_2}")
    math(EXPR count "${count} + 1")
    normalise("${raw}" n)
    if(n STREQUAL POSITIVE)
      set(positive_seen TRUE)
    endif()
    if(n IN_LIST fileio OR n MATCHES "^xdr")
      list(APPEND found "${n}")
    endif()
  endif()
endforeach()
if(count LESS ${MIN_SYMBOLS})
  message(FATAL_ERROR "${NM} ${NMFLAGS} ${LIB}: only ${count} undefined symbols read; not the "
                      "library, or nm output not understood?")
endif()
if(NOT positive_seen)
  message(FATAL_ERROR "${NM} ${NMFLAGS} ${LIB}: no undefined reference to ${POSITIVE}, which the "
                      "library always has: nm output not understood, the check would mean nothing")
endif()
list(REMOVE_DUPLICATES found)
list(SORT found)
if(found)
  list(JOIN found " " text)
  message(FATAL_ERROR "${LIB} references the file or XDR functions:\n  ${text}\n"
                      "librh.so opens no file and links no XDR library (Q-133); the client's "
                      "loader gives the bytes")
endif()
message(STATUS "${LIB}: ${count} undefined symbols, none opens or reads a file or is an XDR function")
