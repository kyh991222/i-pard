SUBROUTINE i_propagation()
  USE e_wvfct, ONLY: e_prev_evc, e_curr_evc, e_next_evc
  IMPLICIT NONE
  CALL start_clock("i_propagation")
  ! ... next time step wavefunctions
  ! ! Simple start
  ! e_next_evc = e_curr_evc
  ! Linear extrapolation.
  e_next_evc = e_curr_evc + (e_curr_evc - e_prev_evc)

  CALL i_propagator_CN()

  CALL stop_clock("i_propagation")
END SUBROUTINE i_propagation
