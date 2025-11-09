!> @brief This file is main program of the ipard code.
!> @file ipard.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-28
PROGRAM ipard
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE p_var, ONLY: nstart, nmax, idx_time, curtime, dt
  USE p_io_param, ONLY: energy_step
  USE e_wvfct, ONLY: e_read_wfcs
  USE e_scf, ONLY: e_update_vrs
  USE i_propa, ONLY: propagator_id, i_propagation
  IMPLICIT NONE
  !
  CALL e_env("ipard")
  WRITE (stdout, *) ""
  WRITE (stdout, '(5X,A)') "Real-Time Time-Dependent Density Functional Theory code"
  WRITE (stdout, '(5X,A)') "generates by Younghun Kim & Jeongwoo Kim"
  WRITE (stdout, *) ""
  !
  CALL p_initialize()
  !
  idx_time = nstart
  curtime = idx_time*dt
  CALL i_init_run()
  !
  IF (propagator_id >= 0) THEN
    DO idx_time = nstart + 1, nmax
      CALL i_iter_start()
      CALL i_iter_setup()
      CALL i_propagation()
      CALL i_iter_end()
    END DO
  ELSE
    DO idx_time = nstart + energy_step, nmax, energy_step
      CALL i_iter_start()
      CALL e_read_wfcs(idx_time)
      CALL e_update_vrs()
      CALL i_iter_end()
    END DO
  END IF
  !
  CALL stop_ipard()
  CALL e_stop("ipard", __DATE__, __TIME__)
CONTAINS
  SUBROUTINE i_init_run()
    USE p_io, ONLY: p_write_energy
    USE force_mod, ONLY: force_new => force
    USE p_var, ONLY: force_old => force
    USE e_motion, ONLY: lmotion, e_write_ekin
    USE p_current, ONLY: p_write_current
    IMPLICIT NONE
    !
    CALL start_clock("i_init_run")
    CALL p_write_energy()

    IF (lmotion) THEN
      CALL e_forces()
      force_old = force_new
      CALL e_write_ekin()
    END IF
    CALL p_write_current()
    CALL stop_clock("i_init_run")
  END SUBROUTINE i_init_run
! ================================================== !
  SUBROUTINE i_iter_start()
    USE io_files, ONLY: stdout
    USE p_var, ONLY: dt, idx_time, curtime
    IMPLICIT NONE
    WRITE (stdout, *) '=================================================='
    WRITE (stdout, '(5X, "Time step   :",I8)') idx_time
    curtime = dt*idx_time
  END SUBROUTINE i_iter_start
  !
  SUBROUTINE i_iter_setup()
    USE e_scf, ONLY: e_update_vrs
    USE p_wvfct, ONLY: p_prev_evc, p_curr_evc, p_next_evc, &
                       p_curr_vrs, p_next_vrs
    USE e_motion, ONLY: lmotion, e_move_ions
    CALL start_clock("i_iter_setup")
    p_prev_evc = p_curr_evc
    p_curr_evc = p_next_evc
    p_curr_vrs = p_next_vrs
    IF (lmotion) THEN
      CALL e_move_ions()
      CALL e_update_vrs()
    END IF
    CALL stop_clock("i_iter_setup")
  END SUBROUTINE i_iter_setup
! ================================================== !
  SUBROUTINE i_iter_end()
    USE constants, ONLY: DP
    USE io_global, ONLY: stdout
    USE p_io, ONLY: p_write_energy, p_write_wfc
    USE e_motion, ONLY: lmotion, e_calc_force, e_write_ekin
    USE p_current, ONLY: p_write_current
    IMPLICIT NONE
    REAL(DP), EXTERNAL::get_clock
    CALL start_clock('i_iter_end')

    CALL p_write_energy()
    CALL p_write_wfc()
    IF (lmotion) THEN
      CALL e_calc_force()
      CALL e_write_ekin()
    END IF
    CALL p_write_current()

    WRITE (stdout, 212) 'elapsed time', get_clock('ipard'), 'secs'
    CALL stop_clock('i_iter_end')
    CALL p_check_if_stop()
212 FORMAT(7X, A12, ":", F18.2, ' ', A4)
  END SUBROUTINE i_iter_end
END PROGRAM ipard
