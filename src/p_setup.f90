SUBROUTINE p_setup()
  USE i_var, ONLY: i_var_setup
  USE i_ppsi, ONLY: i_ppsi_setup
  USE e_mag, ONLY: e_mag_setup
  USE i_propa, ONLY: i_propa_setup
  USE p_wvfct, ONLY: p_rho_setup
  USE p_window, ONLY: p_win_setup
  USE e_motion, ONLY: e_motion_setup
  USE p_current, ONLY: p_current_setup
  USE p_angular, ONLY: p_angular_setup
  USE p_prjwfc, ONLY: p_prjwfc_setup
  USE i_atomic, ONLY: i_atomic_init
  IMPLICIT NONE
  !... should be call first
  CALL i_var_setup()
  CALL i_ppsi_setup()
  CALL p_occ_setup()

  !... w/o any dependency (except read input)
  CALL e_mag_setup()
  CALL i_propa_setup()
  CALL p_Eext_setup()
  CALL p_current_setup()
  CALL p_angular_setup()
  CALL p_win_setup()

  !... some dependency
  CALL e_motion_setup()
  CALL p_prjwfc_setup()
  CALL p_rho_setup()
  CALL i_atomic_init()

CONTAINS
  SUBROUTINE p_occ_setup()
    USE kinds, ONLY: DP
    USE io_global, ONLY: stdout
    USE i_occ, ONLY: nocc, i_occ_apply
    IMPLICIT NONE
    REAL(DP)::nelec_old, nelec_new
    IF (nocc <= 0) RETURN
    WRITE (stdout, '(5X,A)') 'Override occupation factors'
    CALL i_occ_apply(nelec_old, nelec_new)
    WRITE (stdout, '(5X,A,F12.6)') '- # of electrons (old): ', nelec_old
    WRITE (stdout, '(5X,A,F12.6)') '- # of electrons (new): ', nelec_new
  END SUBROUTINE p_occ_setup
END SUBROUTINE p_setup
