# The generator of the tables of bezier3_g2_moments (N-91): off by default
# (-DRH_BUILD_G2GEN=ON), not run by the build. README.md says how to regenerate
# src/transfer/bezier_g2_tables.c.

add_executable(gen_g2tables gen_g2tables.c)
target_link_libraries(gen_g2tables PRIVATE m)
find_package(OpenMP COMPONENTS C)
if(OpenMP_C_FOUND)
  target_link_libraries(gen_g2tables PRIVATE OpenMP::OpenMP_C)
endif()
