# 3-D Cartesian geometry, short characteristics

rh_program(rhsc3d rhsc3d CLI
  anglequad.c bezier_3D.c formal.c geometry.c readatmos_xdr.c rhsc3d.c
  piecewise_3D.c piecestokes_3D.c solvelong.c project.c rii.c
  writeflux_xdr.c writegeom_xdr.c)
rh_program(rhsc3d_gcheck gcheck CLI INSTALL_NAME gcheck_3d
  anglequad.c bezier_3D.c formal.c gcheck.c ${RH_SRC}/program/gcheckparse.c geometry.c readatmos_xdr.c
  piecewise_3D.c piecestokes_3D.c solvelong.c project.c rii.c
  writeflux_xdr.c writegeom_xdr.c)
rh_program(rhsc3d_solveray solveray CLI INSTALL_NAME solveray_3d
  anglequad.c bezier_3D.c formal.c geometry.c readatmos_xdr.c rii.c
  piecewise_3D.c piecestokes_3D.c solvelong.c solveray.c project.c)
