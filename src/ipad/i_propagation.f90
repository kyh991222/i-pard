SUBROUTINE i_propagation()
  IMPLICIT NONE
  CALL start_clock("i_propagation")

  CALL i_propagator_CN()

  CALL stop_clock("i_propagation")
END SUBROUTINE i_propagation
