!> TODO: stop condition
SUBROUTINE p_check_if_stop()
  IMPLICIT NONE
END SUBROUTINE p_check_if_stop
!
SUBROUTINE stop_ipard()
  USE io_files, ONLY: stdout
  USE p_io, ONLY: p_io_close
  IMPLICIT NONE
  CALL p_io_close()
  CALL dealloc_ipard()
  ! print clock
  CALL e_fin()
  WRITE (stdout, '(/,A)') "  IPARD computation times:"
  CALL p_print_clock_ipard()
END SUBROUTINE stop_ipard
!
SUBROUTINE dealloc_ipard()
  USE e_mag, ONLY: e_mag_end
  USE e_motion, ONLY: dealloc_e_motion_vars
  USE p_wvfct, ONLY: p_wvfct_deallocate
  USE i_atomic, ONLY: i_atomic_end
  USE p_prjwfc, ONLY: p_prjwfc_close
  IMPLICIT NONE
  CALL e_mag_end()
  CALL dealloc_e_motion_vars()
  CALL p_wvfct_deallocate()
  CALL i_atomic_end()
  CALL p_prjwfc_close()
END SUBROUTINE dealloc_ipard
!
SUBROUTINE p_print_clock_ipard()
  USE io_global, ONLY: stdout
  USE i_ppsi, ONLY: i_ppsi_print_clock
  USE i_atomic, ONLY: i_atomic_print_clock
  IMPLICIT NONE
  CALL print_clock("p_iter_setup")
  CALL print_clock("i_propagation")
  CALL print_clock('e_read_wfcs')
  CALL print_clock("p_iter_end")

  WRITE (stdout, 7556) 'i_propagator'
  CALL print_clock("i_solver")
  CALL print_clock("e_update_vrs")

  WRITE (stdout, 7556) 'p_iter_end'
  CALL print_clock("i_write_wfc")
  CALL print_clock("p_write_current")
  CALL print_clock("p_write_angular")
  CALL print_clock("p_write_prjwfc")

  CALL i_ppsi_print_clock()
  CALL e_rho_print_clock()
  CALL i_atomic_print_clock()
7556 FORMAT(/, 5X, 'Called by ', A, ':')
END SUBROUTINE p_print_clock_ipard
