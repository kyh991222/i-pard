!> @brief This file is part of the RT-TDDFT package.
!> @file ipad.f90
!> @author Younghun Kim & Jeongwoo Kim
PROGRAM ipad
  USE td_io, ONLY: read_input, write_energy, write_wfc
  IMPLICIT NONE
  INTEGER::time_step
  !
  CALL initialize("ipad", "Younghun Kim & Jeongwoo Kim")
  CALL read_input()
  !
  CALL rt_init()
  time_iter: DO time_step = 1, 100
    CALL rt_propagation()
    CALL write_energy()
    CALL write_wfc()
    CALL check_stop()
  END DO time_iter
  !
  CALL finalize()
END PROGRAM ipad
