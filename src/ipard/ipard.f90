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
  !
CONTAINS
  SUBROUTINE i_iter_start()
    USE io_files, ONLY: stdout
    USE i_var, ONLY: dt, idx_time, curtime
    USE e_wvfct, ONLY: e_prev_evc, e_curr_evc, e_next_evc, &
                       e_curr_vrs, e_next_vrs
    USE e_motion, ONLY: lmotion, e_calc_force, e_move_ions
    IMPLICIT NONE
    CALL start_clock("i_iter_start")
    WRITE (stdout, *) '=================================================='
    WRITE (stdout, '(5X, "Time step   :",I8)') idx_time
    curtime = dt*idx_time
    e_prev_evc = e_curr_evc
    e_curr_evc = e_next_evc
    e_curr_vrs = e_next_vrs
    IF (lmotion) THEN
      CALL e_calc_force()
      CALL e_move_ions()
      CALL e_update_rho()
    END IF
    CALL stop_clock("i_iter_start")
  END SUBROUTINE i_iter_start
  ! ================================================== !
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
! ================================================== !
  SUBROUTINE i_iter_end()
    USE constants, ONLY: DP
    USE io_global, ONLY: stdout
    USE i_io, ONLY: i_write_energy, i_write_wfc
    USE e_motion, ONLY: e_write_ekin
    IMPLICIT NONE
    REAL(DP), EXTERNAL::get_clock
    CALL start_clock('i_iter_end')
    WRITE (stdout, *)

    CALL i_write_energy()
    CALL i_write_wfc()
    CALL e_write_ekin()

    WRITE (stdout, 212) 'elapsed time', get_clock('ipard'), 'secs'
    CALL stop_clock('i_iter_end')
    CALL i_check_if_stop()
212 FORMAT(5X, A12, ":", F18.2, ' ', A4)
  END SUBROUTINE i_iter_end
END PROGRAM ipard
