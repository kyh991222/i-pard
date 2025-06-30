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
  WRITE (stdout, '(/,A)') "  IPARD computation times:"
  CALL i_print_clock_ipard()
  !
  CALL environment_end(code)
  WRITE (stdout, *) "Compiled on: ", __DATE__, ' ', __TIME__
  CALL stop_pp()
  CALL do_stop()
END SUBROUTINE i_finalize
!
SUBROUTINE i_print_clock_ipard()
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CALL print_clock("i_init_run")
  CALL print_clock("i_initialize")
  CALL print_clock("i_propagation")
  CALL print_clock("i_iter_end")

  WRITE (stdout, 7556) 'i_propagator'
  CALL print_clock("i_solver")
  CALL print_clock("e_h_psi")
  CALL print_clock("e_update_rho")

  WRITE (stdout, 7556) 'i_iter_end'
  CALL print_clock("i_write_wfc")
7556 FORMAT(/, 5X, 'Called by ', A, ':')
END SUBROUTINE i_print_clock_ipard
