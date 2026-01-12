SUBROUTINE p_setup()
  USE i_var, ONLY: i_var_setup
  USE i_ppsi, ONLY: i_ppsi_setup
  USE i_propa, ONLY: i_propa_setup
  USE p_wvfct, ONLY: p_rho_setup
  USE p_window, ONLY: p_win_setup
  USE e_motion, ONLY: e_motion_setup
  USE p_current, ONLY: p_current_setup
  USE p_angular, ONLY: p_angular_setup
  USE p_prjwfc, ONLY: p_prjwfc_setup
  IMPLICIT NONE
  !... should be call first
  CALL i_var_setup()
  CALL i_ppsi_setup()

  !... w/o any dependency (except read input)
  CALL i_propa_setup()
  CALL p_Eext_setup()
  CALL p_current_setup()
  CALL p_angular_setup()
  CALL p_win_setup()
  CALL p_prjwfc_setup()

  !... some dependency
  CALL e_motion_setup()
  CALL p_rho_setup()
END SUBROUTINE p_setup
