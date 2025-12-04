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
  CHARACTER(LEN=*), PARAMETER::m_ver = 'v0.3.0.3'
  CHARACTER(LEN=*), PARAMETER::VERSION = 'v0.14.0.1'
  !
  CALL e_env("ipard", m_ver, VERSION)
  WRITE (stdout, *) ""
  WRITE (stdout, '(5X,A)') "Real-Time Time-Dependent Density Functional Theory code"
  WRITE (stdout, '(5X,A)') "generates by Younghun Kim & Jeongwoo Kim"
  WRITE (stdout, *) ""
  !
  CALL p_initialize()
  !
  CALL p_iter_start()
  CALL p_iter_end(.TRUE.)
  !
  IF (propagator_id >= 0) THEN
    DO idx_time = nstart + 1, nmax
      CALL p_iter_start()
      CALL p_iter_setup()
      CALL i_propagation()
      CALL p_iter_end(.FALSE.)
    END DO
  ELSE
    DO idx_time = nstart + energy_step, nmax, energy_step
      CALL p_iter_start()
      CALL e_read_wfcs(idx_time)
      CALL e_update_vrs()
      CALL p_iter_end(.FALSE.)
    END DO
  END IF
  !
  CALL stop_ipard()
  CALL e_stop("ipard", __DATE__, __TIME__)
CONTAINS
  SUBROUTINE p_iter_start()
    USE io_files, ONLY: stdout
    USE p_var, ONLY: dt, idx_time, curtime
    IMPLICIT NONE
    WRITE (stdout, '("=========================")')
    WRITE (stdout, '(5X, "Time step     :",I8)') idx_time
    curtime = dt*idx_time
  END SUBROUTINE p_iter_start
  !
  SUBROUTINE p_iter_setup()
    USE e_scf, ONLY: e_update_vrs
    USE p_wvfct, ONLY: p_prev_evc, p_curr_evc, p_next_evc, &
                       p_curr_vrs, p_next_vrs
    USE e_motion, ONLY: lmotion, e_move_ions
    USE p_var, ONLY: dt_ry
    CALL start_clock("p_iter_setup")
    p_prev_evc = p_curr_evc
    p_curr_evc = p_next_evc
    p_curr_vrs = p_next_vrs
    IF (lmotion) THEN
      CALL e_move_ions(dt_ry)
    END IF
    CALL stop_clock("p_iter_setup")
  END SUBROUTINE p_iter_setup
! ================================================== !
  SUBROUTINE p_iter_end(init)
    USE constants, ONLY: DP
    USE io_global, ONLY: stdout
    USE p_io, ONLY: p_write_energy, p_write_ekin, p_write_wfc
    USE p_var, ONLY: dt_ry
    USE e_motion, ONLY: lmotion, e_calc_force, &
                        force_old, force_new
    USE p_current, ONLY: p_write_current
    USE p_angular, ONLY: p_write_angular
    IMPLICIT NONE
    LOGICAL, INTENT(IN)::init
    REAL(DP), EXTERNAL::get_clock
    CALL start_clock('p_iter_end')

    CALL p_write_energy()
    IF (.NOT. init) THEN
      CALL p_write_wfc()
    END IF

    IF (lmotion) THEN
      IF (init) THEN
        CALL e_forces()
        force_old = force_new
      ELSE
        CALL e_calc_force(dt_ry)
      END IF
      CALL p_write_ekin()
    END IF
    CALL p_write_current()
    CALL p_write_angular()

    WRITE (stdout, 212) '- elapsed time', get_clock('ipard'), 'secs'
    CALL stop_clock('p_iter_end')
    CALL p_check_if_stop()
212 FORMAT(5X, A14, ":", F18.2, ' ', A4)
  END SUBROUTINE p_iter_end
END PROGRAM ipard
