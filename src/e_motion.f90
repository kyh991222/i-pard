!> Ref. PW/src/dynamics_module.f90
!> Totally replace the feature of dynamics_module.f90
!> It performs the atomic motion.
MODULE e_motion
  USE kinds, ONLY: DP
  IMPLICIT NONE
  SAVE
  PRIVATE
  LOGICAL, PUBLIC::lmotion = .TRUE.
  CHARACTER(LEN=2), PUBLIC::calc = '  '
  INTEGER::ndof !< number of degrees of freedom
  REAL(DP), ALLOCATABLE::mass(:) !< atomic masses in ry
  REAL(DP)::total_mass !< total atomic mass in ry
  REAL(DP)::temp_new !< temperature in K
  REAL(DP), ALLOCATABLE, PUBLIC::e_velo(:, :) !< velocities of ions
  !
  PUBLIC::dealloc_e_motion_vars, e_motion_init, e_move_ions, e_calc_force, &
           e_write_ekin
CONTAINS
  SUBROUTINE allocate_e_motion_vars()
    USE ions_base, ONLY: nat
    IF (.NOT. ALLOCATED(mass)) ALLOCATE (mass(nat))
    IF (.NOT. ALLOCATED(e_velo)) ALLOCATE (e_velo(3, nat))
  END SUBROUTINE allocate_e_motion_vars
  ! ================================================== !
  SUBROUTINE dealloc_e_motion_vars()
    IF (ALLOCATED(mass)) DEALLOCATE (mass)
    IF (ALLOCATED(e_velo)) DEALLOCATE (e_velo)
  END SUBROUTINE dealloc_e_motion_vars
  ! ================================================== !
  SUBROUTINE e_motion_init()
    USE constants, ONLY: amu_ry
    USE io_files, ONLY: stdout
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: amass, ityp, nat, if_pos
    USE p_var, ONLY: force_old => force
    USE p_cards, ONLY: tionvel, rd_vel
    INTEGER::iat, ipol
    REAL(DP)::factor
    !
    IF (.NOT. lmotion) RETURN
    CALL allocate_e_motion_vars()
    IF (.NOT. tionvel) THEN
      WRITE (stdout, *) '    e_motion_init: No initial velocities provided. Setting to zero.'
      e_velo = 0.0_DP
    ELSE
      WRITE (stdout, *) '    e_motion_init: Initial velocities provided.'
      DO iat = 1, nat
        factor = DSQRT(2.0D0/amass(ityp(iat))/amu_ry)/alat
        DO ipol = 1, 3
          IF (rd_vel(ipol, iat) >= 0.0_DP) THEN
            e_velo(ipol, iat) = factor*DSQRT(rd_vel(ipol, iat))
          ELSE
            e_velo(ipol, iat) = factor*-DSQRT(-rd_vel(ipol, iat))
          END IF
        END DO
      END DO
    END IF
    ALLOCATE (force_old(3, nat))

    WRITE (stdout, '(/,5X,"Atomic Motion Calculation")')
    ! ... masses in rydberg atomic units
    mass(1:nat) = amass(ityp(1:nat))*amu_ry
    total_mass = SUM(mass)
    !... the number of degrees of freedom
    IF (ANY(if_pos(:, :) == 0)) THEN
      ndof = 3*nat - COUNT(if_pos(:, :) == 0)
    ELSE
      ndof = 3*nat - 3
    END IF
  END SUBROUTINE e_motion_init
  ! ================================================== !
  SUBROUTINE e_motion_hinit0()
    USE mp_bands, ONLY: intra_bgrp_comm
    USE control_flags, ONLY: tbeta_smoothing, tq_smoothing, tqr
    USE io_files, ONLY: stdout
    USE gvect, ONLY: ecutrho, ngm, g, gg, eigts1, eigts2, eigts3
    USE gvecw, ONLY: ecutwfc
    USE cell_base, ONLY: omega, bg
    USE ions_base, ONLY: nat, tau, nsp, ityp
    USE fft_base, ONLY: dfftp
    USE vlocal, ONLY: strf
    USE realus, ONLY: generate_qpointlist, betapointlist, init_realspace_vars, real_space
    USE ldaU, ONLY: lda_plus_U, Hubbard_projectors
    !
    IF (.NOT. lmotion) RETURN
    CALL init_vloc()
    IF (tbeta_smoothing) CALL init_us_b0(ecutwfc, intra_bgrp_comm)
    IF (tq_smoothing) CALL init_us_0(ecutrho, intra_bgrp_comm)
    CALL init_us_1(nat, ityp, omega, ngm, g, gg, intra_bgrp_comm)
    IF (lda_plus_U .AND. (Hubbard_projectors == 'pseudo')) CALL init_q_aeps()
    CALL init_tab_atwfc(omega, intra_bgrp_comm)
    CALL struc_fact(nat, tau, nsp, ityp, ngm, g, bg, &
                    dfftp%nr1, dfftp%nr2, dfftp%nr3, strf, eigts1, eigts2, eigts3)
#if defined(__CUDA)
    eigts1_d = eigts1
    eigts2_d = eigts2
    eigts3_d = eigts3
#endif
    CALL setlocal()
    CALL set_rhoc()
    IF (tqr) CALL generate_qpointlist()
    !
    IF (real_space) THEN
      CALL betapointlist()
      CALL init_realspace_vars()
      WRITE (stdout, '(5X,"Real space initialisation completed")')
    END IF
  END SUBROUTINE e_motion_hinit0
  ! ================================================== !
  SUBROUTINE e_move_ions()
    USE mp, ONLY: mp_bcast
    USE mp_bands, ONLY: intra_bgrp_comm
    USE io_global, ONLY: ionode, ionode_id
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: tau, nat
    USE p_var, ONLY: dt_ry, force_old => force
    INTEGER::iat
    IF (.NOT. lmotion) RETURN
    IF (ionode) THEN
      FORALL (iat=1:nat) &
        tau(:, iat) = tau(:, iat) &
                      + e_velo(:, iat)*dt_ry & ! v dt
                      + 0.5_DP*(force_old(:, iat)/mass(iat)/alat)*dt_ry**2 ! 0.5 a dt^2
    END IF
    CALL mp_bcast(tau, ionode_id, intra_bgrp_comm)
    CALL e_motion_hinit0()
  END SUBROUTINE e_move_ions
  ! ================================================== !
  SUBROUTINE e_calc_force()
    USE ions_base, ONLY: nat
    USE cell_base, ONLY: alat
    USE force_mod, ONLY: force_new => force
    USE p_var, ONLY: dt_ry, force_old => force
    INTEGER::iat
    IF (.NOT. lmotion) RETURN
    CALL e_forces()
    FORALL (iat=1:nat) &
      e_velo(:, iat) = e_velo(:, iat) &
                       + 0.5_DP*(force_old(:, iat) + force_new(:, iat)) &
                       *dt_ry/mass(iat)/alat ! v += a dt
    force_old(:, :) = force_new(:, :)
  END SUBROUTINE e_calc_force
  ! ================================================== !
  SUBROUTINE e_write_ekin()
    USE constants, ONLY: RYtoEV, ry_to_kelvin, BOHR_RADIUS_ANGS
    USE io_files, ONLY: ionode
    USE ions_base, ONLY: nat, tau
    USE cell_base, ONLY: alat
    USE ener, ONLY: etot
    USE p_io_param, ONLY: energy_step, iunesum, iunpos
    USE p_var, ONLY: idx_time, curtime
    INTEGER::iat
    REAL(DP)::ekin, tau_tmp(3, nat)
    IF (.NOT. lmotion) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    ekin = 0.5_DP*SUM(mass(1:nat)*SUM(e_velo(:, 1:nat)**2, dim=1)) &
           *alat**2 ! 0.5 m v^2
    temp_new = ekin*ry_to_kelvin
    tau_tmp = tau*alat*BOHR_RADIUS_ANGS
    IF (ionode) THEN
      WRITE (iunesum, 2592) curtime, &
        (ekin + etot)*RYtoEV, etot*RYtoEV, ekin*RYtoEV, temp_new
      WRITE (iunpos, 2593) curtime, (tau_tmp(:, iat), iat=1, nat)
    END IF

2592 FORMAT(F14.6, 99(1X, F18.10))
2593 FORMAT(F14.6, 9999(F18.10, 1X))
  END SUBROUTINE e_write_ekin
END MODULE e_motion
