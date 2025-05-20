SUBROUTINE i_finalize(code)
  USE environment, ONLY: environment_end
  USE i_io, ONLY: i_io_close
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  CALL i_io_close()
  ! print clock
  WRITE (*, *)
  CALL print_clock("ipad")
  CALL print_clock_pw()
  !
  CALL environment_end(code)
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE i_finalize
