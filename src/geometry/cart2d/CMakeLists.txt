# 2-D Cartesian geometry, short characteristics: the programs of it. The
# geometry itself is in the library rh_geometry (CMakeLists.txt at the top).

rh_program(rhsc2d rhsc2d CLI GEOMETRY MAIN rhsc2d.c)
rh_program(rhsc2d_gcheck gcheck CLI GEOMETRY MAIN INSTALL_NAME gcheck_2d gcheck.c)
rh_program(rhsc2d_solveray solveray CLI GEOMETRY MAIN INSTALL_NAME solveray_2d solveray.c)
rh_program(rhsc2d_chartflow chartflow CLI GEOMETRY INSTALL_NAME chartflow chartflow.c)
rh_program(rhsc2d_backgrcontr backgrcontr CLI GEOMETRY INSTALL_NAME backgrcontr_2d
  backgrcontr.c)
