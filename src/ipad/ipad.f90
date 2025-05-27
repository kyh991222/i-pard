!> @brief This file is main program of the ipad code.
!> @file ipad.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-20
PROGRAM ipad
  USE i_io, ONLY: i_write_energy, i_write_wfc
  USE i_var, ONLY: nmax
  IMPLICIT NONE
  INTEGER::time_step
  !
  CALL i_environment("ipad", "Younghun Kim & Jeongwoo Kim")
  CALL i_initialize()
  !
  CALL i_init_run()
  time_iter: DO time_step = 1, nmax
    CALL i_propagation()

    CALL i_write_energy()
    CALL i_write_wfc()

    CALL i_check_if_stop()
  END DO time_iter
  !
  ! CALL i_finalize("ipad")
END PROGRAM ipad
