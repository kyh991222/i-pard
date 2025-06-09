SUBROUTINE i_init_run()
  USE e_wfc, ONLY: e_cur_evc, e_next_evc
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_rho_init()
  CALL e_etot(e_cur_evc)
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
!
SUBROUTINE i_rho_init()
  USE kinds, ONLY: DP
  USE e_wfc, ONLY: e_cur_evc, e_next_evc
  USE e_scf, ONLY: e_rho_r, e_rho_g
  IMPLICIT NONE
  !
  e_next_evc = e_cur_evc
  CALL e_update_rho(e_cur_evc, e_rho_r(:, :, 1), e_rho_g(:, :, 1))
END SUBROUTINE i_rho_init
