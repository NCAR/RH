# The test drivers that run the 1-D geometry in a process of their own (not
# installed). The geometry itself is in the library rh_geometry (CMakeLists.txt
# at the top); the programs are the one rh (Q-73 c).

# Test driver of two solves in one process (Q-62, tests/e2e/two_solves.py)
rh_program(rhf1d_twosolves twosolves CLI NOINSTALL GEOMETRY twosolves.c)
target_link_libraries(rhf1d_twosolves PRIVATE rh_program_atmos)
# Test driver of the stop path (Q-52, tests/e2e/stop_path.py)
rh_program(rhf1d_stoptest stoptest CLI NOINSTALL GEOMETRY stoptest.c)
target_link_libraries(rhf1d_stoptest PRIVATE rh_program_atmos)
