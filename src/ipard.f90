!> @brief This file is main program of the ipard code.
!> @file ipard.f90
!> @author Younghun Kim & Jeongwoo Kim
!> @date 2025-05-28
PROGRAM ipard
  USE kinds, ONLY: DP
  USE io_files, ONLY: stdout
  USE p_var, ONLY: nstart, nmax, idx_time
  USE p_io_param, ONLY: energy_step
  USE e_wvfct, ONLY: e_read_wfcs
  USE e_scf, ONLY: e_update_vrs
  USE i_propa, ONLY: propagator_id, i_propagation
  IMPLICIT NONE
  CHARACTER(LEN=*), PARAMETER::m_ver = 'v1.1.2.16'
  CHARACTER(LEN=*), PARAMETER::VERSION = 'v1.1.1.14'
  REAL(DP), EXTERNAL::get_clock
  !
  CALL e_env("ipard", m_ver, VERSION)
  WRITE (stdout, *) ""
  WRITE (stdout, '(5X,A)') "Real-Time Time-Dependent Density Functional Theory code"
  WRITE (stdout, '(5X,A)') "generates by Younghun Kim & Jeongwoo Kim"
  WRITE (stdout, *) ""
  !
  CALL p_initialize()
  WRITE (stdout, 212) '- elapsed time', get_clock('ipard'), 'secs'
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
212 FORMAT(5X, A14, ":", F18.2, ' ', A4)
CONTAINS
  SUBROUTINE p_iter_start()
    USE io_files, ONLY: stdout
    USE p_var, ONLY: dt, idx_time, curtime
    IMPLICIT NONE
    curtime = dt*idx_time
    WRITE (stdout, '("=========================")')
    WRITE (stdout, '(5X, "Time step     :",I8)') idx_time
    WRITE (stdout, '(5X, "- Time (fs)   :",F12.6)') curtime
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
    USE e_wvfct, ONLY: iks, nks
    USE p_io, ONLY: p_write_energy, p_write_ekin, p_write_wfc
    USE p_var, ONLY: dt_ry
    USE e_mag, ONLY: e_write_mag
    USE e_motion, ONLY: lmotion, e_calc_force, &
                        force_old, force_new
    USE p_prjwfc, ONLY: p_write_prjwfc
    USE p_wvfct, ONLY: p_new_rho
    !... to calculate momentum matrix
    USE e_wvfct, ONLY: npwx, npol, nbnd, e_iks_start, e_evc
    USE i_ppsi, ONLY: i_compute_pmat, i_pmat_diag
    USE p_current, ONLY: p_write_current_init, p_write_current_iter, &
                         p_write_current_fin, lcurrent, lj_mat
    USE p_angular, ONLY: p_write_angular_init, p_write_angular_iter, &
                         p_write_angular_fin, lAngular
    !
    USE i_atomic, ONLY: i_atomic_calc, i_atomic_write
    IMPLICIT NONE
    LOGICAL, INTENT(IN)::init
    LOGICAL::lreq_pmat, lreq_pmat_diag
    INTEGER::ibnd
    COMPLEX(DP), ALLOCATABLE::p_psi(:, :, :), p_mat(:, :, :), p_mat_diag(:, :)
    CALL start_clock('p_iter_end')

    IF (propagator_id >= 0) THEN
      CALL p_write_energy()
    END IF

    IF (.NOT. init) THEN
      CALL p_write_wfc()
    END IF
    CALL p_write_prjwfc()

    CALL e_write_mag(idx_time, p_new_rho)
    IF (lmotion) THEN
      IF (init) THEN
        CALL e_forces()
        force_old = force_new
      ELSE
        CALL e_calc_force(dt_ry)
      END IF
      CALL p_write_ekin()
    END IF

    !... momentum matrix calculation is too expensive.
    !... so, control it here.
    IF (MOD(idx_time, energy_step) == 0) THEN
      CALL p_Eext_calc(0.0_DP)
      lreq_pmat = lAngular
      lreq_pmat_diag = lcurrent .OR. lj_mat
      !
      IF (lreq_pmat) THEN
        ALLOCATE (p_psi(npwx*npol, nbnd, 3))
        ALLOCATE (p_mat(nbnd, nbnd, 3))
      END IF
      IF (lreq_pmat_diag) THEN
        ALLOCATE (p_mat_diag(nbnd, 3))
      END IF
      !
      CALL p_write_angular_init()
      CALL p_write_current_init()
      DO iks = 1, nks
        CALL e_iks_start()
        IF (lreq_pmat) THEN
          CALL i_compute_pmat(e_evc(:, :, iks), p_psi, p_mat)
          IF (lreq_pmat_diag) THEN
            DO ibnd = 1, nbnd
              p_mat_diag(ibnd, :) = p_mat(ibnd, ibnd, :)
            END DO
          END IF
        ELSE IF (lreq_pmat_diag) THEN
          CALL i_pmat_diag(e_evc(:, :, iks), p_mat_diag)
        END IF

        CALL p_write_angular_iter(p_mat)
        CALL p_write_current_iter(p_mat_diag)

        CALL i_atomic_calc(iks, e_evc(:, :, iks))
      END DO
      CALL p_write_angular_fin()
      CALL p_write_current_fin()
      CALL i_atomic_write(idx_time)
    END IF
    !
    IF (ALLOCATED(p_psi)) DEALLOCATE (p_psi)
    IF (ALLOCATED(p_mat)) DEALLOCATE (p_mat)
    IF (ALLOCATED(p_mat_diag)) DEALLOCATE (p_mat_diag)
    !
    !... end iter_end
    WRITE (stdout, 212) '- elapsed time', get_clock('ipard'), 'secs'
    CALL stop_clock('p_iter_end')
    CALL p_check_if_stop()
212 FORMAT(5X, A14, ":", F18.2, ' ', A4)
  END SUBROUTINE p_iter_end
END PROGRAM ipard
