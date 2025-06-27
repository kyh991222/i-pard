!> Ref. PW/src/dynamics_module.f90
!> Totally replace the feature of dynamics_module.f90
!> It performs the atomic motion description.
MODULE e_motion
  USE kinds, ONLY: DP
  IMPLICIT NONE
  SAVE
  PRIVATE
  INTEGER::ndof !< number of degrees of freedom
  REAL(DP), ALLOCATABLE::mass(:) !< atomic masses in ry
  REAL(DP)::total_mass !< total atomic mass in ry
  REAL(DP)::temp_new !< temperature in K
  REAL(DP), ALLOCATABLE, PUBLIC::velocity(:, :) !< velocities of ions
  !
  PUBLIC::allocate_e_amd_vars, dealloc_e_amd_vars, &
           e_amd_init, e_move_ions, e_write_ekin
CONTAINS
  SUBROUTINE allocate_e_amd_vars()
    USE ions_base, ONLY: nat
    IF (.NOT. ALLOCATED(mass)) ALLOCATE (mass(nat))
    IF (.NOT. ALLOCATED(velocity)) ALLOCATE (velocity(3, nat))
  END SUBROUTINE allocate_e_amd_vars
  ! ==================================================
  SUBROUTINE dealloc_e_amd_vars()
    IF (ALLOCATED(mass)) DEALLOCATE (mass)
    IF (ALLOCATED(velocity)) DEALLOCATE (velocity)
  END SUBROUTINE dealloc_e_amd_vars
  ! ==================================================
  SUBROUTINE e_amd_init()
    USE constants, ONLY: amu_ry
    USE io_files, ONLY: stdout
    USE ions_base, ONLY: amass, ityp, nat, if_pos
    WRITE (stdout, '(/,5X,"Molecular Dynamics Calculation")')
    ! ... masses in rydberg atomic units
    mass(1:nat) = amass(ityp(1:nat))*amu_ry
    total_mass = SUM(mass)
    !... the number of degrees of freedom
    IF (ANY(if_pos(:, :) == 0)) THEN
      ndof = 3*nat - COUNT(if_pos(:, :) == 0)
    ELSE
      ndof = 3*nat - 3
    END IF
  END SUBROUTINE e_amd_init
  ! ==================================================
  SUBROUTINE e_amd_hinit0()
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
  END SUBROUTINE e_amd_hinit0
  ! ==================================================
  SUBROUTINE e_move_ions()
    USE mp, ONLY: mp_bcast
    USE mp_bands, ONLY: intra_bgrp_comm
    USE io_global, ONLY: ionode, ionode_id
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: tau, nat
    USE i_var, ONLY: dt_ry, force_old => force
    INTEGER::iat
    IF (ionode) THEN
      FORALL (iat=1:nat) &
        tau(:, iat) = tau(:, iat) &
                      + velocity(:, iat)*dt_ry & ! v dt
                      + 0.5_DP*(force_old(:, iat)/mass(iat)/alat)*dt_ry**2 ! 0.5 a dt^2
    END IF
    CALL mp_bcast(tau, ionode_id, intra_bgrp_comm)
    CALL e_amd_hinit0()
  END SUBROUTINE e_move_ions
  ! ==================================================
  SUBROUTINE e_write_ekin()
    USE constants, ONLY: ry_to_kelvin, BOHR_RADIUS_ANGS
    USE io_files, ONLY: stdout, ionode
    USE ions_base, ONLY: nat, tau
    USE cell_base, ONLY: alat
    USE force_mod, ONLY: force_new => force
    USE ener, ONLY: etot
    USE i_io, ONLY: energy_step, iunesum, iunpos
    USE i_var, ONLY: idx_time, dt_ry, curtime, force_old => force
    INTEGER::iat
    REAL(DP)::ekin, tau_tmp(3, nat)
    CALL e_forces()
    FORALL (iat=1:nat) &
      velocity(:, iat) = velocity(:, iat) &
                         + 0.5_DP*(force_old(:, iat) + force_new(:, iat)) &
                         *dt_ry/mass(iat)/alat ! v += a dt

    IF (MOD(idx_time, energy_step) == 0) THEN
      ekin = 0.5_DP*SUM(mass(1:nat)*SUM(velocity(:, 1:nat)**2, dim=1)) &
             *alat**2 ! 0.5 m v^2
      temp_new = ekin*ry_to_kelvin
      tau_tmp = tau*alat*BOHR_RADIUS_ANGS
      IF (ionode) THEN
        WRITE (iunesum, 2592) curtime, ekin + etot, etot, ekin, temp_new
        WRITE (iunpos, '("# curtime (fs) =",F14.6)') curtime
        WRITE (iunpos, 2593) (tau_tmp(:, iat), iat=1, nat)
      END IF
    END IF

    force_old(:, :) = force_new(:, :)
2592 FORMAT(99(F14.6, 1X))
2593 FORMAT(9999(F15.8, 1X))
  END SUBROUTINE e_write_ekin
END MODULE e_motion
