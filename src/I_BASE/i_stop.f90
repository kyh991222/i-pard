!> TODO: stop condition
SUBROUTINE i_check_if_stop()
  IMPLICIT NONE
END SUBROUTINE i_check_if_stop
!
SUBROUTINE i_finalize(code)
  USE environment, ONLY: environment_end
  USE io_global, ONLY: stdout
  USE i_io, ONLY: i_io_close
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code
  !
  CALL i_io_close()
  !
  ! print clock
  WRITE (stdout, '(/,A)', advance='NO') "  PW computation times:"
  CALL print_clock_pw()
  WRITE (stdout, '(/,A)') "  IPAD computation times:"
  CALL i_print_clock_ipad()
  !
  CALL environment_end(code)
  WRITE (stdout, *) "Compiled on: ", __DATE__, ' ', __TIME__
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE i_finalize
!
SUBROUTINE i_print_clock_ipad()
  IMPLICIT NONE
  CALL print_clock("i_initialize")
  CALL print_clock("i_propagation")
  CALL print_clock("i_solver")
  CALL print_clock("test")
END SUBROUTINE i_print_clock_ipad
