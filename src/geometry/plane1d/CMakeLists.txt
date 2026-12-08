# 1-D plane-parallel geometry: the programs of it. The geometry itself is in
# the library rh_geometry (CMakeLists.txt at the top).

rh_program(rhf1d rhf1d CLI GEOMETRY MAIN rhf1d.c)
rh_program(rhf1d_gcheck gcheck CLI GEOMETRY MAIN INSTALL_NAME gcheck_1d gcheck.c)
rh_program(rhf1d_solveray solveray CLI GEOMETRY MAIN INSTALL_NAME solveray_1d solveray.c)
rh_program(rhf1d_backgrcontr backgrcontr CLI GEOMETRY INSTALL_NAME backgrcontr_1d
  backgrcontr.c)
# Test driver of two solves in one process (Q-62, tests/e2e/two_solves.py)
rh_program(rhf1d_twosolves twosolves CLI NOINSTALL GEOMETRY twosolves.c)
# Test driver of the stop path (Q-52, tests/e2e/stop_path.py)
rh_program(rhf1d_stoptest stoptest CLI NOINSTALL GEOMETRY stoptest.c)
