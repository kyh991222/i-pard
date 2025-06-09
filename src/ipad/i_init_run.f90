SUBROUTINE i_init_run()
  USE e_scf, ONLY: e_old_evc, e_new_evc
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_rho_init()
  CALL e_etot(e_old_evc)
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
!
SUBROUTINE i_rho_init()
  USE kinds, ONLY: DP
  USE e_scf, ONLY: e_old_evc, e_new_evc, &
                   e_old_rho_r, e_old_rho_g
  IMPLICIT NONE
  !
  e_new_evc = e_old_evc
  CALL e_update_rho(e_old_evc, e_old_rho_r, e_old_rho_g)
END SUBROUTINE i_rho_init
