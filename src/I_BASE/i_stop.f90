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
  CALL dealloc_ipard()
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
SUBROUTINE dealloc_ipard()
  USE e_motion, ONLY: dealloc_e_motion_vars
  USE e_wvfct, ONLY: e_init_evc, e_prev_evc, e_curr_evc, e_next_evc, &
                     e_old_rho_r, e_new_rho_r, e_old_rho_g, e_new_rho_g, &
                     e_curr_vrs, e_next_vrs
  IMPLICIT NONE
  CALL dealloc_e_motion_vars()
  DEALLOCATE (e_init_evc)
  DEALLOCATE (e_prev_evc)
  DEALLOCATE (e_next_evc)
  DEALLOCATE (e_curr_evc)
  DEALLOCATE (e_new_rho_r)
  DEALLOCATE (e_old_rho_r)
  DEALLOCATE (e_new_rho_g)
  DEALLOCATE (e_old_rho_g)
  DEALLOCATE (e_next_vrs)
  DEALLOCATE (e_curr_vrs)
END SUBROUTINE dealloc_ipard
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
