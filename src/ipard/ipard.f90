!> @brief This file is main program of the ipard code.
!> @file ipard.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-28
PROGRAM ipard
  USE kinds, ONLY: DP
  USE i_var, ONLY: nmax, idx_time, curtime
  IMPLICIT NONE
  !
  CALL i_environment("ipard", "Younghun Kim & Jeongwoo Kim")
  CALL i_initialize()
  !
  idx_time = 0
  curtime = 0.0_DP
  CALL i_init_run()
  !
  iter_time: DO idx_time = 1, nmax
    CALL i_iter_start()
    CALL i_propagation()
    CALL i_iter_end()
  END DO iter_time
  !
  CALL i_finalize("ipard")
END PROGRAM ipard
