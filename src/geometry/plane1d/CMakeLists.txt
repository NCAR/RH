# The test drivers that run the 1-D geometry in a process of their own (not
# installed). The geometry itself is in the library rh_geometry (CMakeLists.txt
# at the top); the programs are the one rh (Q-73 c).

# Test driver of two solves in one process (Q-62, tests/e2e/two_solves.py)
rh_program(rhf1d_twosolves twosolves CLI NOINSTALL GEOMETRY ATMOS twosolves.c)
# Test driver of the stop path (Q-52, tests/e2e/stop_path.py)
rh_program(rhf1d_stoptest stoptest CLI NOINSTALL GEOMETRY ATMOS stoptest.c)
# Test driver of two solvers on one model, interleaved (Q-87 a, tests/e2e/shared_model.py)
rh_program(rhf1d_sharedmodel sharedmodel CLI NOINSTALL GEOMETRY ATMOS sharedmodel.c)

# these read a keyword file (readInput) and restart from the files of a keyword run: rh_convert
foreach(driver rhf1d_twosolves rhf1d_stoptest rhf1d_sharedmodel)
  target_link_libraries(${driver} PRIVATE rh_convert)
endforeach()
