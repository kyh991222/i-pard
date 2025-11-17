SUBROUTINE p_setup_ipard()
  USE i_ppsi, ONLY: i_ppsi_setup
  USE i_propa, ONLY: i_propa_setup
  USE p_wvfct, ONLY: p_rho_init
  USE p_window, ONLY: p_win_init
  USE e_motion, ONLY: e_motion_init
  USE p_current, ONLY: p_current_setup
  CALL i_ppsi_setup()
  CALL i_propa_setup()

  CALL p_Eext_setup()
  CALL p_current_setup()

  CALL p_rho_init()
  CALL p_win_init()

  CALL e_motion_init()
END SUBROUTINE p_setup_ipard
