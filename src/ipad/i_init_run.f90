SUBROUTINE i_init_run()
  USE e_scf, ONLY: e_new_evc
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL e_etot(e_new_evc)
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
