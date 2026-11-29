# 2-D Cartesian geometry, short characteristics

rh_program(rhsc2d rhsc2d CLI
  anglequad.c bezier_2D.c formal.c geometry.c readatmos_xdr.c rhsc2d.c
  piecewise_2D.c piecestokes_2D.c solvelong.c project.c rii.c
  writegeom_xdr.c writeflux_xdr.c)
rh_program(rhsc2d_gcheck gcheck CLI INSTALL_NAME gcheck_2d
  anglequad.c bezier_2D.c formal.c gcheck.c ${RH_SRC}/program/gcheckparse.c geometry.c readatmos_xdr.c
  piecewise_2D.c piecestokes_2D.c solvelong.c project.c rii.c
  writegeom_xdr.c writeflux_xdr.c)
rh_program(rhsc2d_solveray solveray CLI INSTALL_NAME solveray_2d
  anglequad.c bezier_2D.c formal.c geometry.c rii.c readatmos_xdr.c
  solveray.c piecewise_2D.c piecestokes_2D.c solvelong.c project.c)
rh_program(rhsc2d_chartflow chartflow CLI INSTALL_NAME chartflow
  anglequad.c bezier_2D.c chartflow.c formal.c geometry.c readatmos_xdr.c
  rii.c piecewise_2D.c piecestokes_2D.c solvelong.c project.c)
rh_program(rhsc2d_backgrcontr backgrcontr CLI INSTALL_NAME backgrcontr_2d
  anglequad.c backgrcontr.c readatmos_xdr.c project.c)
