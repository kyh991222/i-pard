MODULE p_angular
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode
  USE noncollin_module, ONLY: nspin_lsda
  IMPLICIT NONE
  PRIVATE
  !
  LOGICAL::lAngular
  LOGICAL, PUBLIC::lSAM = .FALSE.
  INTEGER::iun_SAM(2)
  LOGICAL, PUBLIC::lOAM = .FALSE.
  INTEGER::iun_OAM(2)
  LOGICAL, PUBLIC::lrxp = .FALSE.
  INTEGER::iun_rxp(2)
  LOGICAL, PUBLIC::lSLI = .FALSE.
  INTEGER::iun_SLI(2)
  !
  INTEGER::apol, isp_lsda !< 2 if lsda, 1 other
  REAL(DP)::Angular_Momentum(3, 2) !< (apol, isp)
  PUBLIC::p_angular_bcast, p_angular_setup, &
           p_angular_close, p_write_angular
CONTAINS
  SUBROUTINE p_angular_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_global, ONLY: ionode_id
    CALL mp_bcast(lSAM, ionode_id, intra_image_comm)
    CALL mp_bcast(lOAM, ionode_id, intra_image_comm)
    CALL mp_bcast(lrxp, ionode_id, intra_image_comm)
    CALL mp_bcast(lSLI, ionode_id, intra_image_comm)
    lAngular = lSAM .OR. lOAM .OR. lrxp .OR. lSLI
  END SUBROUTINE p_angular_bcast
  !
  FUNCTION p_lsda_fname(prefix, ispin) RESULT(fname)
    USE lsda_mod, ONLY: lsda
    CHARACTER(LEN=*), INTENT(IN)::prefix
    INTEGER, INTENT(IN)::ispin
    CHARACTER(LEN=256)::fname
    IF (lsda) THEN
      IF (ispin == 1) THEN
        fname = TRIM(prefix)//'.up.dat'
      ELSE
        fname = TRIM(prefix)//'.dw.dat'
      END IF
    ELSE
      fname = TRIM(prefix)//'.dat'
    END IF
  END FUNCTION p_lsda_fname
  SUBROUTINE p_angular_setup()
    USE lsda_mod, ONLY: lsda
    INTEGER, EXTERNAL::find_free_unit
    IF (.NOT. lAngular) RETURN
    IF (lrxp) CALL errore('p_angular', 'rxp not implemented yet.', 1)
    IF (lSLI) CALL errore('p_angular', 'SLI not implemented yet.', 1)
    !
    IF (.NOT. ionode) RETURN
    DO isp_lsda = 1, nspin_lsda
      IF (lSAM) THEN
        iun_SAM(isp_lsda) = find_free_unit()
        OPEN (unit=iun_SAM(isp_lsda), file=TRIM(p_lsda_fname('SAM', isp_lsda)))
        WRITE (iun_SAM(isp_lsda), '(A)') "# Units: hbar/2 (spin), mu_B(m_spin)"
        WRITE (iun_SAM(isp_lsda), '(A)') '# Time(fs), SAM'
      END IF
      !
      IF (lOAM) THEN
        iun_OAM(isp_lsda) = find_free_unit()
        OPEN (unit=iun_OAM(isp_lsda), file=TRIM(p_lsda_fname('OAM', isp_lsda)))
        WRITE (iun_OAM(isp_lsda), '(A)') "# Units: hbar (OAM), mu_B(m_orb)"
        WRITE (iun_OAM(isp_lsda), '(A)') '# Time(fs), OAM'
      END IF
      !
      IF (lrxp) THEN
        iun_rxp(isp_lsda) = find_free_unit()
        OPEN (unit=iun_rxp(isp_lsda), file=TRIM(p_lsda_fname('rxp', isp_lsda)))
        WRITE (iun_rxp(isp_lsda), '(A)') "# Units: hbar (rxp), mu_B(m_orb)"
        WRITE (iun_rxp(isp_lsda), '(A)') '# Time(fs), rxp'
      END IF
      !
      IF (lSLI) THEN
        iun_SLI(isp_lsda) = find_free_unit()
        OPEN (unit=iun_SLI(isp_lsda), file=TRIM(p_lsda_fname('SLI', isp_lsda)))
        WRITE (iun_SLI(isp_lsda), '(A)') "# Units: hbar (SLI), mu_B(m_orb)"
        WRITE (iun_SLI(isp_lsda), '(A)') '# Time(fs), SLI'
      END IF
    END DO
  END SUBROUTINE p_angular_setup
  !
  SUBROUTINE p_angular_close()
    IF (.NOT. ionode) RETURN
    IF (.NOT. lAngular) RETURN
    DO isp_lsda = 1, nspin_lsda
      IF (lSAM) CLOSE (iun_SAM(isp_lsda))
      IF (lOAM) CLOSE (iun_OAM(isp_lsda))
      IF (lrxp) CLOSE (iun_rxp(isp_lsda))
      IF (lSLI) CLOSE (iun_SLI(isp_lsda))
    END DO
  END SUBROUTINE p_angular_close
  !
  SUBROUTINE p_write_angular()
    USE p_var, ONLY: idx_time
    USE p_io_param, ONLY: energy_step
    IF (.NOT. lAngular) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    CALL start_clock("p_write_angular")
    IF (lSAM) CALL p_write_SAM()
    IF (lOAM) CALL p_write_OAM()
    IF (lrxp) CALL p_write_rxp()
    IF (lSLI) CALL p_write_SLI()
    CALL stop_clock("p_write_angular")
  END SUBROUTINE p_write_angular
  !
  SUBROUTINE p_write_SAM()
    USE mp, ONLY: mp_sum
    USE mp_bands, ONLY: intra_bgrp_comm
    USE mp_pools, ONLY: inter_pool_comm
    USE wvfct, ONLY: wg
    USE e_wvfct, ONLY: npwx, npwx, npol, nbnd, iks, nks, e_evc, &
                       e_iks_start
    USE lsda_mod, ONLY: isp => current_spin
    USE i_angular, ONLY: i_Pauli
    USE p_var, ONLY: curtime
    INTEGER::ibnd
    COMPLEX(DP)::SAM_psi(npwx*npol, nbnd)
    COMPLEX(DP)::SAM_mat(nbnd)
    Angular_Momentum = 0.0_DP
    DO iks = 1, nks
      CALL e_iks_start()
      DO apol = 1, 3
        CALL i_Pauli(e_evc(:, :, iks), SAM_psi, apol)
        CALL i_observ_G_diag(e_evc(:, :, iks), SAM_psi, SAM_mat)
        DO ibnd = 1, nbnd
          Angular_Momentum(apol, isp) = Angular_Momentum(apol, isp) + &
                                        wg(ibnd, iks)*DBLE(SAM_mat(ibnd))
        END DO
      END DO
    END DO
    !
    CALL mp_sum(Angular_Momentum, intra_bgrp_comm)
    CALL mp_sum(Angular_Momentum, inter_pool_comm)
    !
    IF (.NOT. ionode) RETURN
    DO isp_lsda = 1, nspin_lsda
      WRITE (iun_SAM(isp_lsda), '(F12.6, 3X, 3F12.6)') &
        curtime, (Angular_Momentum(apol, isp_lsda), apol=1, 3)
    END DO
  END SUBROUTINE p_write_SAM
  !
  SUBROUTINE p_write_OAM()
    USE i_const, ONLY: hbar
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE wvfct, ONLY: wg
    USE e_wvfct, ONLY: npwx, npwx, npol, nbnd, iks, nks, e_evc, &
                       e_iks_start
    USE lsda_mod, ONLY: isp => current_spin
    USE i_ppsi, ONLY: i_compute_pmat
    USE i_angular, ONLY: i_L_mod_diag
    USE p_var, ONLY: curtime
    INTEGER::ibnd
    COMPLEX(DP)::p_psi(npwx*npol, nbnd, 3)
    COMPLEX(DP)::p_mat(nbnd, nbnd, 3)
    REAL(DP)::OAM_mat(nbnd, 3)
    Angular_Momentum = 0.0_DP
    DO iks = 1, nks
      CALL e_iks_start()
      CALL i_compute_pmat(e_evc(:, :, iks), p_psi, p_mat)
      CALL i_L_mod_diag(p_mat, p_mat, OAM_mat)
      DO apol = 1, 3
        DO ibnd = 1, nbnd
          Angular_Momentum(apol, isp) = Angular_Momentum(apol, isp) + &
                                        wg(ibnd, iks)*DBLE(OAM_mat(ibnd, apol))
        END DO
      END DO
    END DO
    !
    CALL mp_sum(Angular_Momentum, inter_pool_comm)
    !
    IF (.NOT. ionode) RETURN
    DO isp_lsda = 1, nspin_lsda
      WRITE (iun_OAM(isp_lsda), '(F12.6, 3X, 3F12.6)') &
        curtime, (Angular_Momentum(apol, isp_lsda), apol=1, 3)
    END DO
  END SUBROUTINE p_write_OAM
  !
  SUBROUTINE p_write_rxp()
    ! TODO
  END SUBROUTINE p_write_rxp
  !
  SUBROUTINE p_write_SLI()
    ! TODO
  END SUBROUTINE p_write_SLI
END MODULE p_angular
