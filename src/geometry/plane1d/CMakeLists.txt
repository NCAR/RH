# 1-D plane-parallel geometry

rh_program(rhf1d rhf1d CLI
  anglequad.c bezier_1D.c feautrier.c formal.c hydrostat.c multiatmos.c
  rhf1d.c piecewise_1D.c project.c riiplane.c writeflux_xdr.c
  writegeom_xdr.c)
rh_program(rhf1d_gcheck gcheck CLI INSTALL_NAME gcheck_1d
  anglequad.c bezier_1D.c feautrier.c formal.c gcheck.c hydrostat.c
  multiatmos.c piecewise_1D.c project.c riiplane.c writeflux_xdr.c
  writegeom_xdr.c)
rh_program(rhf1d_solveray solveray CLI INSTALL_NAME solveray_1d
  anglequad.c bezier_1D.c feautrier.c formal.c hydrostat.c multiatmos.c
  project.c piecewise_1D.c riiplane.c solveray.c writegeom_xdr.c)
rh_program(rhf1d_backgrcontr backgrcontr CLI INSTALL_NAME backgrcontr_1d
  anglequad.c backgrcontr.c multiatmos.c project.c)
# Test driver of two solves in one process (Q-62, tests/e2e/two_solves.py)
rh_program(rhf1d_twosolves twosolves CLI NOINSTALL
  anglequad.c bezier_1D.c feautrier.c formal.c hydrostat.c multiatmos.c
  piecewise_1D.c project.c riiplane.c twosolves.c writeflux_xdr.c
  writegeom_xdr.c)
# Test driver of the stop path (Q-52, tests/e2e/stop_path.py)
rh_program(rhf1d_stoptest stoptest CLI NOINSTALL
  anglequad.c bezier_1D.c feautrier.c formal.c hydrostat.c multiatmos.c
  piecewise_1D.c project.c riiplane.c stoptest.c writeflux_xdr.c
  writegeom_xdr.c)
