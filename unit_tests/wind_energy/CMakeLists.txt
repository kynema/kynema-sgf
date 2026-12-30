target_sources(${kynema_sgf_unit_test_exe_name} PRIVATE
  # testing utilities
  abl_test_utils.cpp

  # test cases
  test_abl_init.cpp
  test_abl_src.cpp
  test_abl_stats.cpp
  test_abl_bc.cpp
  test_abl_src_timetable.cpp
  test_boussinesq_regrid.cpp
  test_abl_terrain.cpp
  test_abl_forest.cpp
  test_abl_wall_function.cpp
  test_abl_surface_temperature.cpp
  )

if (KYNEMA_SGF_ENABLE_NETCDF)
  target_sources(${kynema_sgf_unit_test_exe_name} PRIVATE
    test_abl_init_ncf.cpp
    test_abl_stats_meso_ncf.cpp
    test_abl_meso_forcing_ncf.cpp
    test_abl_stats_init_ncf.cpp
    )
endif()
