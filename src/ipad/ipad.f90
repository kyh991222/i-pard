!> @brief This file is main program of the ipad code.
!> @file ipad.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-28
PROGRAM ipad
  USE i_var, ONLY: nmax
  IMPLICIT NONE
  INTEGER::idx_time !< time step index
  !
  CALL i_environment("ipad", "Younghun Kim & Jeongwoo Kim")
  CALL i_initialize()
  !
  CALL i_init_run()
  iter_time: DO idx_time = 1, nmax
    CALL i_iter_start(idx_time)
    CALL i_propagation()
    CALL i_iter_end()
  END DO iter_time
  !
  ! CALL i_finalize("ipad")
  WRITE (*, *) "Compiled on: ", __DATE__, ' ', __TIME__
END PROGRAM ipad
