SUBROUTINE i_init_run()
  USE i_io, ONLY: i_write_energy
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_write_energy()
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
