!> Project time propagated WFCs to ground-state WFCs
MODULE p_prjwfc
  USE kinds, ONLY: DP
  USE i_hist, ONLY: i_hist_type
  IMPLICIT NONE
  !... input parameters
  !> Carrier band/dos
  LOGICAL::lcband = .FALSE.
  LOGICAL::lcdos = .FALSE.

  !> Project target WFCs infos.
  !> Cover external bands.
  !> scf - propagate - nscf - p_prjwfc case.
  CHARACTER(LEN=256)::prj_prefix = ''
  CHARACTER(LEN=256)::prj_dir = ''
  INTEGER::prj_nbnd = 0

  !> CDOS
  REAL(DP)::cdos_Emin = 0.0_DP
  REAL(DP)::cdos_Emax = 0.0_DP
  REAL(DP)::cdos_dE = 0.0_DP
  REAL(DP)::cdos_degauss = 0.0_DP

  !... internal variables
  LOGICAL, PRIVATE::lprjwfc
  COMPLEX(DP), ALLOCATABLE, PRIVATE::prj_evc(:, :)
  REAL(DP), ALLOCATABLE::prj_et(:, :)

  INTEGER, PRIVATE::iun_cdos, iun_cband
  CHARACTER(LEN=*), PARAMETER, PRIVATE::fn_cdos = 'cdos.dat'
  CHARACTER(LEN=*), PARAMETER, PRIVATE::fn_cband = 'cband.dat'
  TYPE(i_hist_type)::cdos_val
CONTAINS
  SUBROUTINE p_prjwfc_bcast()
    USE constants, ONLY: RYTOEV, K_BOLTZMANN_RY
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode_id
    CALL mp_bcast(lcband, ionode_id, intra_image_comm)
    CALL mp_bcast(lcdos, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_nbnd, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_dir, ionode_id, intra_image_comm)

    IF (.NOT. (lcband .OR. lcdos)) RETURN
    lprjwfc = .TRUE.

    IF (prj_nbnd < 0) THEN
      CALL errore('p_prjwfc_bcast', "prj_nbnd can't be negative", 1)
    END IF

    IF (lcdos) THEN
      cdos_val%val_min = cdos_Emin/RYTOEV
      cdos_val%val_max = cdos_Emax/RYTOEV
      cdos_val%d_val = cdos_dE/RYTOEV
      cdos_val%degauss = cdos_degauss*K_BOLTZMANN_RY
      CALL cdos_val%bcast('p_prjwfc_bcast', intra_image_comm)

      IF (cdos_val%val_min >= cdos_val%val_max) THEN
        CALL errore('p_prjwfc_bcast', 'cdos_Emax must be greater than cdos_Emin', 1)
      END IF
      IF (cdos_val%d_val <= 0.0_DP) THEN
        CALL errore('p_prjwfc_bcast', 'cdos_dE must be greater than 0', 1)
      END IF
      IF (cdos_val%degauss < 0.0_DP) THEN
        CALL errore('p_prjwfc_bcast', 'cdos_degauss must be non-negative', 1)
      END IF
    END IF

  END SUBROUTINE p_prjwfc_bcast
  !
  SUBROUTINE p_prjwfc_setup()
    USE wvfct, ONLY: nbnd
    USE io_files, ONLY: ionode, restart_dir, dir => tmp_dir
    USE e_io_input, ONLY: prefix, e_set_prefix
    !
    USE p_var, ONLY: nstart, idx_time
    USE e_wvfct, ONLY: nks, nbnd
    USE p_wvfct, ONLY: p_rho_setup
    !
    USE mp_bands, ONLY: intra_bgrp_comm
    USE pw_restart_new, ONLY: read_collected_wfc
    USE wvfct, ONLY: npwx, npw, nbnd, iks => current_k, wg
    USE klist, ONLY: nks, nkstot, ngk, igk_k, xk
    USE lsda_mod, ONLY: isk, current_spin
    USE noncollin_module, ONLY: npol
    USE uspp, ONLY: nkb, vkb
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: becp, allocate_bec_type, deallocate_bec_type

    USE constants, ONLY: RYTOEV
    INTEGER, EXTERNAL::find_free_unit
    INTEGER::tmp_time, ibnd, tmp_nbnd
    CHARACTER(LEN=256)::tmp_prefix, tmp_dir
    IF (.NOT. lprjwfc) RETURN
    !
    IF (prj_nbnd == 0) prj_nbnd = nbnd
    IF (TRIM(prj_prefix) == '') prj_prefix = prefix
    IF (TRIM(prj_dir) == '') prj_dir = dir
    !
    IF (ionode) THEN
      IF (lcdos) THEN
        iun_cdos = find_free_unit()
        OPEN (iun_cdos, file=fn_cdos)
        WRITE (iun_cdos, '(A)') '# time (fs), Energy (eV), carrier dos (states/eV)'
      END IF
      IF (lcband) THEN
        iun_cband = find_free_unit()
        OPEN (iun_cband, file=fn_cband)
        WRITE (iun_cband, '(A)') '# time (fs), iks, carrier (for each band)'
      END IF
    END IF
    !
    ! Ground state Hamiltonian
    IF (nstart /= 0) THEN
      tmp_time = idx_time
      idx_time = 0
      CALL p_rho_setup()
      idx_time = tmp_time
    END IF
    ! Compute eigenvalues
    tmp_nbnd = nbnd
    nbnd = prj_nbnd
    tmp_prefix = prefix
    prefix = prj_prefix
    tmp_dir = dir
    dir = prj_dir
    CALL e_set_prefix(0)
    ALLOCATE (prj_evc(npwx*npol, nbnd))
    ALLOCATE (prj_et(nbnd, nkstot))

    CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
    DO iks = 1, nks
      npw = ngk(iks)
      current_spin = isk(iks)
      CALL read_collected_wfc(restart_dir(), iks, prj_evc)

      CALL init_us_2(npw, igk_k(1, iks), xk(:, iks), vkb)
      CALL i_g2kin(vkb)

      DO ibnd = 1, nbnd
        CALL e_compute_eigen(prj_evc(:, ibnd), prj_et(ibnd, iks))
      END DO
    END DO
    CALL deallocate_bec_type(becp)
    nbnd = tmp_nbnd
    prefix = tmp_prefix
    dir = tmp_dir
    DEALLOCATE (prj_evc)
    CALL poolrecover(prj_et, prj_nbnd, nkstot, nks)
    IF (ionode) THEN
      DO iks = 1, nkstot
        WRITE (324, '(I3, *(1X, ES14.6E3))') iks, prj_et(:, iks)
      END DO
    END IF
  END SUBROUTINE p_prjwfc_setup
  !
  SUBROUTINE p_write_prjwfc()
    USE constants, ONLY: RYTOEV
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE io_files, ONLY: restart_dir, ionode, dir => tmp_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    USE e_io_input, ONLY: prefix, e_set_prefix
    USE klist, ONLY: nkstot
    USE e_wvfct, ONLY: npwx, npol, nbnd
    !
    USE p_var, ONLY: idx_time, curtime
    USE p_io_param, ONLY: energy_step
    USE wvfct, ONLY: wg2 => wg
    USE e_wvfct, ONLY: iks, nks, e_get_evc, e_iks_start
    USE p_wvfct, ONLY: p_next_evc
    USE ener, ONLY: ef
    !
    INTEGER::tmp_nbnd, ibnd, i_bin
    CHARACTER(LEN=256)::tmp_prefix, tmp_dir
    REAL(DP), ALLOCATABLE::W_val(:, :), diff(:, :), diff_tot(:, :)
    IF (.NOT. lprjwfc) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    !
    ! Set prefix to prjwfc_prefix and restore later
    ! to read wavefunctions correctly
    tmp_prefix = prefix
    tmp_dir = dir
    prefix = prj_prefix
    dir = prj_dir
    CALL e_set_prefix(0)

    ALLOCATE (W_val(prj_nbnd, nkstot))
    ALLOCATE (prj_evc(npwx*npol, prj_nbnd))
    ALLOCATE (diff(prj_nbnd, nkstot))
    tmp_nbnd = nbnd
    diff = 0.0_DP
    IF (lcdos) cdos_val%hist_data = 0.0_DP

    DO iks = 1, nks
      CALL e_iks_start()
      nbnd = prj_nbnd
      CALL read_collected_wfc(restart_dir(), iks, prj_evc)
      nbnd = tmp_nbnd
      CALL i_prjwfc(p_next_evc(:, :, iks), prj_evc, W_val(:, iks), prj_nbnd, 0)

      diff(:nbnd, iks) = W_val(:nbnd, iks) - wg2(:nbnd, iks)
      IF (nbnd < prj_nbnd) &
        diff(nbnd + 1:, iks) = W_val(nbnd + 1:, iks)
      ! TODO: et2 from prj_prefix xml file
      !... Ref 1. qexsd.f90 - qexsd_readschema
      !... Ref 2. qexsd_copy.f90 - qexsd_copy_band_structure
      IF (lcdos) THEN
        DO ibnd = 1, prj_nbnd
          ! TODO: ef -> E_fermi
          !... Ref. i-cat/e_Ef.f90
          CALL cdos_val%add(diff(ibnd, iks), &
                            prj_et(ibnd, iks) - ef)
        END DO
      END IF
    END DO
    CALL poolrecover(W_val, prj_nbnd, nkstot, nks)
    CALL poolrecover(diff, prj_nbnd, nkstot, nks)
    IF (ionode) THEN
      DO iks = 1, nkstot
        WRITE (325, '(I3, *(1X, ES14.6E3))') iks, W_val(:, iks)
        WRITE (326, '(I3, *(1X, ES14.6E3))') iks, diff(:, iks)
      END DO
    END IF
    DEALLOCATE (W_val, prj_evc)

    IF (lcband) THEN
      ALLOCATE (diff_tot(prj_nbnd, nkstot))
      CALL poolcollect(prj_nbnd, nks, diff, nkstot, diff_tot)

      IF (ionode) THEN
        DO iks = 1, nkstot
          WRITE (iun_cband, 2365) curtime, iks, diff_tot(:, iks)
        END DO
      END IF
      DEALLOCATE (diff_tot)
2365  FORMAT(F14.6, 1X, I7, *(1X, ES13.5E3))
    END IF
    DEALLOCATE (diff)

    IF (lcdos) THEN
      CALL mp_sum(cdos_val%hist_data, inter_pool_comm)
      IF (ionode) THEN
        DO i_bin = 1, cdos_val%n_bins
          WRITE (iun_cdos, 2366) curtime, &
            cdos_val%val_bin(i_bin)*RYTOEV, cdos_val%hist_data(i_bin)/RYTOEV
          !< Ry to eV conversion
        END DO
      END IF
2366  FORMAT(F14.6, 1X, F7.3, 1X, ES13.5E3)
    END IF

    prefix = tmp_prefix
    dir = tmp_dir
  END SUBROUTINE p_write_prjwfc
END MODULE p_prjwfc
