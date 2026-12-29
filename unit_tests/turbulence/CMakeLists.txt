target_sources(${kynema_sgf_unit_test_exe_name}
  PRIVATE

  test_turbulence_init.cpp
  test_turbulence_LES.cpp
  test_turbulence_RANS.cpp
  test_turbulence_LES_bc.cpp
  test_turbulence_kosovic.cpp
  test_turbulence_repeat.cpp
  )
