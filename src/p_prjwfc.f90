!> Project time propagated WFCs to ground-state WFCs
MODULE p_prjwfc
  USE kinds, ONLY: DP
  USE i_hist, ONLY: i_hist_type
  IMPLICIT NONE
  !... input parameters
  !> Carrier band/dos
  LOGICAL::lcband = .FALSE.
  LOGICAL::lcdos = .FALSE.
  LOGICAL::lprj_occ = .FALSE.
  !< use occupation value instead of carrier value for projection
  LOGICAL::lOAM_gs = .FALSE.
  !< evaluate modern OAM in the fixed ground-state projection basis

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
  LOGICAL::bcdos_k = .FALSE.

  !... internal variables
  COMPLEX(DP), ALLOCATABLE, PRIVATE::gs_L(:, :, :, :)
  INTEGER, PRIVATE::iun_oam_gs(2)
  LOGICAL, PRIVATE::lprjwfc = .FALSE.
  !... Global k index if lk_shift, local k index otherwise.
  COMPLEX(DP), ALLOCATABLE, PRIVATE::prj_evc_g(:, :, :)
  REAL(DP), ALLOCATABLE::prj_et_g(:, :)
  REAL(DP), ALLOCATABLE::prj_wg_g(:, :)
  REAL(DP)::prj_ef
  LOGICAL, PRIVATE::lk_shift = .FALSE.
  INTEGER::k_shift = 0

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
    CALL mp_bcast(lprj_occ, ionode_id, intra_image_comm)
    CALL mp_bcast(lOAM_gs, ionode_id, intra_image_comm)
    CALL mp_bcast(k_shift, ionode_id, intra_image_comm)
    CALL mp_bcast(bcdos_k, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_nbnd, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_dir, ionode_id, intra_image_comm)

    IF (.NOT. (lcband .OR. lcdos .OR. lOAM_gs)) RETURN
    IF (lOAM_gs .AND. k_shift /= 0) &
      CALL errore('p_prjwfc_bcast', 'lOAM_gs requires k_shift=0', 1)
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

    IF (k_shift /= 0) THEN
      lk_shift = .TRUE.
    END IF
  END SUBROUTINE p_prjwfc_bcast
  !
  SUBROUTINE p_read_prj_band()
    USE kinds, ONLY: DP
    USE constants, ONLY: RYTOEV
    USE qexsd_module, ONLY: qexsd_readschema
    USE qes_types_module, ONLY: output_type
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode, ionode_id, stdout
    USE klist, ONLY: nks, nkstot, wk
    IMPLICIT NONE

    TYPE(output_type) :: output_obj
    CHARACTER(LEN=512) :: filename
    INTEGER, EXTERNAL :: global_kpoint_index
    INTEGER :: ierr, ik, ik_g, nks_xml, nb_copy
    REAL(DP)::wk_xml
    REAL(DP), ALLOCATABLE::max_et_g(:)

    IF (lk_shift .AND. (nks /= nkstot)) THEN
      CALL errore('p_read_prj_band', 'nks must be equal to nkstot when lk_shift is true', 1)
    END IF

    IF (ionode) THEN
      filename = TRIM(prj_dir)//TRIM(prj_prefix)//'.save/data-file-schema.xml'

      CALL qexsd_readschema(TRIM(filename), ierr, output_obj=output_obj)
      IF (ierr /= 0) CALL errore('p_read_prj_band', &
                                 'failed to read '//TRIM(filename), ierr)

      prj_nbnd = output_obj%band_structure%nbnd
      nks_xml = output_obj%band_structure%nks
      IF (nks_xml /= nkstot) CALL errore('p_read_prj_band', &
                                         'nks mismatch between propagation and prj_prefix', ABS(nks_xml - nkstot) + 1)
      ALLOCATE (prj_et_g(prj_nbnd, nkstot))
      ALLOCATE (prj_wg_g(prj_nbnd, nkstot))
      ALLOCATE (max_et_g(nkstot))
      prj_et_g = 0.0_DP
      prj_wg_g = 0.0_DP
      prj_ef = 0.0_DP

      DO ik = 1, nkstot
        nb_copy = SIZE(output_obj%band_structure%ks_energies(ik)%eigenvalues%vector)
        IF (nb_copy < prj_nbnd) CALL errore('p_read_prj_band', &
                                            'eigenvalue vector shorter than prj_nbnd', prj_nbnd - nb_copy)

        ! XML Hartree -> PW internal Ry
        prj_et_g(:, ik) = 2.0_DP &
                          *output_obj%band_structure%ks_energies(ik)%eigenvalues%vector(1:prj_nbnd)

        IF (ALLOCATED(output_obj%band_structure%ks_energies(ik)%occupations%vector)) THEN
          nb_copy = SIZE(output_obj%band_structure%ks_energies(ik)%occupations%vector)
          IF (nb_copy < prj_nbnd) CALL errore('p_read_prj_band', &
                                              'occupation vector shorter than prj_nbnd', prj_nbnd - nb_copy)

          ! XML occupation f_nk -> QE-like weighted occupation wg_nk
          wk_xml = output_obj%band_structure%ks_energies(ik)%k_point%weight
          prj_wg_g(:, ik) = wk_xml &
                            *output_obj%band_structure%ks_energies(ik)%occupations%vector(1:prj_nbnd)
        ELSE
          CALL errore('p_read_prj_band', 'occupations not found in prj_prefix XML', 1)
        END IF

        max_et_g(ik) = MAXVAL(prj_et_g(:, ik))
      END DO
      WRITE (stdout, '(5X, A, "[", F12.6, ",", F12.6, "]")') &
        "- Max eigval range (eV): ", MINVAL(max_et_g)*RYTOEV, MAXVAL(max_et_g)*RYTOEV

      ! XML Hartree -> PW internal Ry
      IF (output_obj%band_structure%fermi_energy_ispresent) THEN
        prj_ef = 2.0_DP*output_obj%band_structure%fermi_energy
      ELSE IF (output_obj%band_structure%highestOccupiedLevel_ispresent) THEN
        prj_ef = 2.0_DP*output_obj%band_structure%highestOccupiedLevel
      ELSE
        prj_ef = 0.0_DP
      END IF
      WRITE (stdout, '(5X, A, F12.6)') "- Fermi energy (eV): ", prj_ef*RYTOEV
    END IF

    CALL mp_bcast(prj_nbnd, ionode_id, intra_image_comm)

    IF (.NOT. ionode) THEN
      ALLOCATE (prj_et_g(prj_nbnd, nkstot))
      ALLOCATE (prj_wg_g(prj_nbnd, nkstot))
    END IF
    CALL mp_bcast(prj_et_g, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_wg_g, ionode_id, intra_image_comm)
    CALL mp_bcast(prj_ef, ionode_id, intra_image_comm)

    IF (.NOT. lk_shift) THEN
      DO ik = 1, nks
        ik_g = global_kpoint_index(nkstot, ik)
        prj_et_g(:, ik) = prj_et_g(:, ik_g)
        prj_wg_g(:, ik) = prj_wg_g(:, ik_g)
      END DO
    END IF

    IF (ionode) DEALLOCATE (max_et_g)
  END SUBROUTINE p_read_prj_band
!
  SUBROUTINE p_prjwfc_setup()
    USE wvfct, ONLY: nbnd
    USE io_global, ONLY: stdout
    USE io_files, ONLY: ionode, dir => tmp_dir, restart_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    USE klist, ONLY: nks, nkstot
    USE e_io_input, ONLY: prefix, e_set_prefix
    USE e_wvfct, ONLY: npwx, npol, e_iks_start, e_evc, iks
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
        IF (bcdos_k) THEN
          WRITE (iun_cdos, '(A)') '# k-point, Energy (eV), carrier dos (states/eV)'
        ELSE
          WRITE (iun_cdos, '(A)') '# time (fs), Energy (eV), carrier dos (states/eV)'
        END IF
      END IF
      IF (lcband) THEN
        iun_cband = find_free_unit()
        OPEN (iun_cband, file=fn_cband)
        WRITE (iun_cband, '(A)') '# time (fs), iks, carrier (for each band)'
      END IF
    END IF
    !
    WRITE (stdout, '(5X, A)') "Setting up projected WFCs from "//TRIM(prj_prefix)
    !... read prj_et
    CALL p_read_prj_band()
    !... read prj_evc
    IF (lk_shift) THEN
      ALLOCATE (prj_evc_g(npwx*npol, prj_nbnd, nkstot))
    ELSE
      ALLOCATE (prj_evc_g(npwx*npol, prj_nbnd, nks))
    END IF
    ! Set prefix to prjwfc_prefix and restore later
    ! to read wavefunctions correctly
    tmp_prefix = prefix
    tmp_dir = dir
    tmp_nbnd = nbnd
    prefix = prj_prefix
    dir = prj_dir
    nbnd = prj_nbnd
    CALL e_set_prefix(0)
    DO iks = 1, nks
      CALL e_iks_start()
      CALL read_collected_wfc(restart_dir(), iks, prj_evc_g(:, :, iks))
    END DO
    IF (lOAM_gs) CALL p_oam_gs_setup()
    prefix = tmp_prefix
    dir = tmp_dir
    nbnd = tmp_nbnd
  END SUBROUTINE p_prjwfc_setup
  !
  SUBROUTINE p_write_prjwfc()
    USE constants, ONLY: RYTOEV
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE io_files, ONLY: ionode, dir => tmp_dir
    USE pw_restart_new, ONLY: read_collected_wfc
    USE e_io_input, ONLY: prefix, e_set_prefix
    USE klist, ONLY: nkstot, wk
    USE e_wvfct, ONLY: npwx, npol, nbnd
    !
    USE p_var, ONLY: idx_time, curtime
    USE p_io_param, ONLY: energy_step
    USE e_wvfct, ONLY: iks, nks, e_iks_start
    USE p_wvfct, ONLY: p_next_evc
    !
    INTEGER::ik_g, ibnd, i_bin
    REAL(DP), ALLOCATABLE::W_val(:, :), diff(:, :), diff_tot(:, :)
    INTEGER, EXTERNAL::shifted_iks
    IF (.NOT. lprjwfc) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    CALL start_clock('p_write_prjwfc')
    IF (lOAM_gs) CALL p_write_oam_gs()
    IF (.NOT. (lcband .OR. lcdos)) THEN
      CALL stop_clock('p_write_prjwfc')
      RETURN
    END IF
    !

    ALLOCATE (W_val(prj_nbnd, nkstot))
    ALLOCATE (diff(prj_nbnd, nkstot))
    diff = 0.0_DP
    IF (lcdos) cdos_val%hist_data = 0.0_DP

    DO iks = 1, nks
      CALL e_iks_start()
      ik_g = shifted_iks(iks, k_shift)
      CALL i_prjwfc(p_next_evc(:, :, iks), prj_evc_g(:, :, ik_g), W_val(:, iks), prj_nbnd, k_shift)

      IF (lprj_occ) THEN
        diff(:, iks) = W_val(:, iks)
      ELSE
        diff(:, iks) = W_val(:, iks) - prj_wg_g(:, iks)
      END IF

      IF (lcdos) THEN
        IF (bcdos_k) cdos_val%hist_data = 0.0_DP
        DO ibnd = 1, prj_nbnd
          CALL cdos_val%add(diff(ibnd, iks), &
                            prj_et_g(ibnd, iks) - prj_ef)
        END DO
        IF (bcdos_k) THEN
          DO i_bin = 1, cdos_val%n_bins
            WRITE (iun_cdos, 2366) iks*1.0_DP, &
              cdos_val%val_bin(i_bin)*RYTOEV, cdos_val%hist_data(i_bin)/RYTOEV
            !< Ry to eV conversion
          END DO
        END IF
      END IF
    END DO
    ! CALL poolrecover(W_val, prj_nbnd, nkstot, nks)
    ! CALL poolrecover(diff, prj_nbnd, nkstot, nks)
    ! IF (ionode) THEN
    !   DO iks = 1, nkstot
    !     WRITE (325, '(I3, *(1X, ES14.6E3))') iks, W_val(:, iks)
    !     WRITE (326, '(I3, *(1X, ES14.6E3))') iks, diff(:, iks)
    !   END DO
    ! END IF
    DEALLOCATE (W_val)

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

    IF (lcdos .AND. (.NOT. bcdos_k)) THEN
      CALL mp_sum(cdos_val%hist_data, inter_pool_comm)
      IF (ionode) THEN
        DO i_bin = 1, cdos_val%n_bins
          WRITE (iun_cdos, 2366) curtime, &
            cdos_val%val_bin(i_bin)*RYTOEV, cdos_val%hist_data(i_bin)/RYTOEV
          !< Ry to eV conversion
        END DO
      END IF
2366  FORMAT(F8.3, 1X, F7.3, 1X, ES13.5E3)
    END IF

    CALL stop_clock('p_write_prjwfc')
  END SUBROUTINE p_write_prjwfc
  ! Called with nbnd=prj_nbnd, before restoring propagation dimensions.
  SUBROUTINE p_oam_gs_setup()
    USE io_global, ONLY: ionode
    USE e_wvfct, ONLY: nks
    USE noncollin_module, ONLY: nspin_lsda
    USE lsda_mod, ONLY: lsda
    USE uspp, ONLY: okvan
    USE paw_variables, ONLY: okpaw
    INTEGER::ispin
    INTEGER, EXTERNAL::find_free_unit
    CHARACTER(LEN=32)::fname

    ! Plain overlaps are valid for norm-conserving wavefunctions only.
    IF (okvan .OR. okpaw) CALL errore('p_oam_gs_setup', &
      'lOAM_gs requires norm-conserving pseudopotentials', 1)
    ALLOCATE (gs_L(prj_nbnd, prj_nbnd, 3, nks))
    CALL p_oam_gs_update(.TRUE.)

    IF (.NOT. ionode) RETURN
    DO ispin = 1, nspin_lsda
      fname = 'OAM_gs.dat'
      IF (lsda .AND. ispin == 1) fname = 'OAM_gs.up.dat'
      IF (lsda .AND. ispin == 2) fname = 'OAM_gs.dw.dat'
      iun_oam_gs(ispin) = find_free_unit()
      OPEN (unit=iun_oam_gs(ispin), file=TRIM(fname), status='replace')
      WRITE (iun_oam_gs(ispin), '(A)') '# GS-projected modern OAM; units: hbar'
      WRITE (iun_oam_gs(ispin), '(A)') '# Time(fs), Lx, Ly, Lz (occupation/k weighted)'
    END DO
  END SUBROUTINE p_oam_gs_setup

  ! The GS basis/energy denominators stay fixed; momentum includes A(t)
  ! and the gauge phase of the nonlocal projectors at the observation time.
  SUBROUTINE p_oam_gs_update(initial)
    USE wvfct, ONLY: et
    USE e_wvfct, ONLY: npwx, npw, npol, nbnd, nks, iks, e_iks_start
    USE lsda_mod, ONLY: current_spin
    USE i_ppsi, ONLY: i_compute_pmat
    USE i_angular, ONLY: i_L_mod
    USE i_gauge_vel, ONLY: field_type
    LOGICAL, INTENT(IN)::initial
    REAL(DP), ALLOCATABLE::saved_et(:, :)
    COMPLEX(DP), ALLOCATABLE::ppsi(:, :, :), pmat(:, :, :)
    INTEGER::saved_nbnd, saved_iks, saved_npw, saved_spin

    IF (field_type == 0) THEN
      IF (.NOT. initial) RETURN  ! Field-free operator is cached once.
    ELSE
      IF (initial) RETURN       ! First observation also uses its actual field.
      ! Do not use E_current or |A| as a gate: A may be nonzero at E=0,
      ! and a pulse returning to A=0 must replace the previous matrix.
      CALL p_Eext_calc(0.0_DP)
    END IF

    saved_nbnd = nbnd
    saved_iks = iks
    saved_npw = npw
    saved_spin = current_spin
    nbnd = prj_nbnd
    CALL MOVE_ALLOC(et, saved_et)
    ALLOCATE (et(nbnd, nks))
    et = prj_et_g(:, 1:nks)
    ALLOCATE (ppsi(npwx*npol, nbnd, 3), pmat(nbnd, nbnd, 3))
    DO iks = 1, nks
      CALL e_iks_start()
      CALL i_compute_pmat(prj_evc_g(:, :, iks), ppsi, pmat)
      CALL i_L_mod(pmat, pmat, gs_L(:, :, :, iks))
    END DO
    DEALLOCATE (ppsi, pmat, et)
    CALL MOVE_ALLOC(saved_et, et)
    nbnd = saved_nbnd
    iks = saved_iks
    npw = saved_npw
    current_spin = saved_spin
  END SUBROUTINE p_oam_gs_update

  ! C(m,n)=<psi_m(0)|psi_n(t)>; retain all m,m' coherences.
  SUBROUTINE p_oam_gs_contract(coeff, lmat, values)
    COMPLEX(DP), INTENT(IN)::coeff(:, :), lmat(:, :, :)
    REAL(DP), INTENT(OUT)::values(SIZE(coeff, 2), 3)
    COMPLEX(DP)::lc(SIZE(coeff, 1), SIZE(coeff, 2))
    INTEGER::ipol, ibnd
    DO ipol = 1, 3
      lc = MATMUL(lmat(:, :, ipol), coeff)
      DO ibnd = 1, SIZE(coeff, 2)
        values(ibnd, ipol) = REAL(DOT_PRODUCT(coeff(:, ibnd), lc(:, ibnd)), DP)
      END DO
    END DO
  END SUBROUTINE p_oam_gs_contract

  SUBROUTINE p_write_oam_gs()
    USE io_global, ONLY: ionode
    USE e_wvfct, ONLY: npwx, npw, npol, nbnd, nks, iks, e_iks_start
    USE p_wvfct, ONLY: p_next_evc
    USE p_var, ONLY: curtime
    USE wvfct, ONLY: wg
    USE lsda_mod, ONLY: current_spin, lsda
    USE noncollin_module, ONLY: nspin_lsda
    USE mp, ONLY: mp_sum
    USE mp_bands, ONLY: intra_bgrp_comm
    USE mp_pools, ONLY: inter_pool_comm
    COMPLEX(DP)::coeff(prj_nbnd, nbnd)
    REAL(DP)::values(nbnd, 3), total(3, 2)
    INTEGER::ipol, ispin, offset
    CALL p_oam_gs_update(.FALSE.)
    total = 0.0_DP
    DO iks = 1, nks
      CALL e_iks_start()
      coeff = (0.0_DP, 0.0_DP)
      DO ispin = 1, npol
        offset = (ispin - 1)*npwx
        CALL zgemm('C', 'N', prj_nbnd, nbnd, npw, (1.0_DP, 0.0_DP), &
          prj_evc_g(offset + 1, 1, iks), npwx*npol, &
          p_next_evc(offset + 1, 1, iks), npwx*npol, (1.0_DP, 0.0_DP), coeff, prj_nbnd)
      END DO
      CALL mp_sum(coeff, intra_bgrp_comm)
      CALL p_oam_gs_contract(coeff, gs_L(:, :, :, iks), values)
      ispin = 1
      IF (lsda) ispin = current_spin
      DO ipol = 1, 3
        total(ipol, ispin) = total(ipol, ispin) + SUM(wg(:, iks)*values(:, ipol))
      END DO
    END DO
    ! Overlaps and GS matrix already contain the plane-wave reduction.
    CALL mp_sum(total, inter_pool_comm)
    IF (ionode) THEN
      DO ispin = 1, nspin_lsda
        WRITE (iun_oam_gs(ispin), '(F14.6, 3(1X, ES20.12))') curtime, total(:, ispin)
      END DO
    END IF
  END SUBROUTINE p_write_oam_gs

  SUBROUTINE p_prjwfc_close()
    USE io_global, ONLY: ionode
    USE noncollin_module, ONLY: nspin_lsda
    INTEGER::ispin
    IF (ionode .AND. lOAM_gs) THEN
      DO ispin = 1, nspin_lsda
        CLOSE (iun_oam_gs(ispin))
      END DO
    END IF
    IF (ALLOCATED(gs_L)) DEALLOCATE (gs_L)
  END SUBROUTINE p_prjwfc_close
END MODULE p_prjwfc
