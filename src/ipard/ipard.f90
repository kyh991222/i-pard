!> @brief This file is main program of the ipard code.
!> @file ipard.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-28
PROGRAM ipard
  USE kinds, ONLY: DP
  USE i_var, ONLY: nmax, idx_time, curtime
  USE i_propa, ONLY: i_propagation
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
  SUBROUTINE i_init_run()
    USE i_io, ONLY: i_write_energy
    USE force_mod, ONLY: force_new => force
    USE i_var, ONLY: dt_ry, force_old => force
    USE e_motion, ONLY: lmotion, e_write_ekin
    USE i_current, ONLY: i_write_current
    IMPLICIT NONE
    !
    CALL start_clock("i_init_run")
    CALL i_write_energy()

    IF (lmotion) THEN
      CALL e_forces()
      force_old = force_new
      CALL e_write_ekin()
    END IF
    CALL i_write_current()
    CALL stop_clock("i_init_run")
  END SUBROUTINE i_init_run
! ================================================== !
  SUBROUTINE i_iter_start()
    USE io_files, ONLY: stdout
    USE i_var, ONLY: dt, idx_time, curtime
    USE e_wvfct, ONLY: e_prev_evc, e_curr_evc, e_next_evc, &
                       e_curr_vrs, e_next_vrs
    USE e_motion, ONLY: lmotion, e_move_ions
    IMPLICIT NONE
    CALL start_clock("i_iter_start")
    WRITE (stdout, *) '=================================================='
    WRITE (stdout, '(5X, "Time step   :",I8)') idx_time
    curtime = dt*idx_time
    e_prev_evc = e_curr_evc
    e_curr_evc = e_next_evc
    e_curr_vrs = e_next_vrs
    IF (lmotion) THEN
      CALL e_move_ions()
      CALL e_update_rho()
    END IF
    CALL stop_clock("i_iter_start")
  END SUBROUTINE i_iter_start
! ================================================== !
  SUBROUTINE i_iter_end()
    USE constants, ONLY: DP
    USE io_global, ONLY: stdout
    USE i_io, ONLY: i_write_energy, i_write_wfc
    USE e_motion, ONLY: lmotion, e_calc_force, e_write_ekin
    USE i_current, ONLY: i_write_current
    IMPLICIT NONE
    REAL(DP), EXTERNAL::get_clock
    CALL start_clock('i_iter_end')

    CALL i_write_energy()
    CALL i_write_wfc()
    IF (lmotion) THEN
      CALL e_calc_force()
      CALL e_write_ekin()
    END IF
    CALL i_write_current()

    WRITE (stdout, 212) 'elapsed time', get_clock('ipard'), 'secs'
    CALL stop_clock('i_iter_end')
    CALL i_check_if_stop()
212 FORMAT(7X, A12, ":", F18.2, ' ', A4)
  END SUBROUTINE i_iter_end
END PROGRAM ipard
