# 3-D Cartesian geometry, short characteristics: the programs of it. The
# geometry itself is in the library rh_geometry (CMakeLists.txt at the top).

rh_program(rhsc3d rhsc3d CLI GEOMETRY MAIN rhsc3d.c)
rh_program(rhsc3d_gcheck gcheck CLI GEOMETRY MAIN INSTALL_NAME gcheck_3d gcheck.c)
rh_program(rhsc3d_solveray solveray CLI GEOMETRY MAIN INSTALL_NAME solveray_3d solveray.c)
