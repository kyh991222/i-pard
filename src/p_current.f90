MODULE p_current
  USE constants, ONLY: DP, ELECTRON_SI
  USE i_const, ONLY: RY_SEC, e1
  IMPLICIT NONE
  LOGICAL::lcurrent = .FALSE.
  INTEGER::dim = 3
  INTEGER, PRIVATE::apol(3) = [1, 2, 3]
  !< ipol of p_mat in j_mat
  REAL(DP)::V_D
  !< volume of dimension
  CHARACTER(LEN=*), PARAMETER, PRIVATE::file_current = "current.txt"
  !> a.u. to microAmpere
  REAL(DP)::conv_factor = &
             1.0E+6_DP*(ELECTRON_SI/e1) &
             /(RY_SEC)
CONTAINS
  SUBROUTINE p_current_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(lcurrent, ionode_id, intra_image_comm)
    CALL mp_bcast(dim, ionode_id, intra_image_comm)
  END SUBROUTINE p_current_bcast
  !
  SUBROUTINE p_current_setup()
    USE constants, ONLY: BOHR_RADIUS_ANGS
    USE cell_base, ONLY: at, alat
    USE cell_base, ONLY: omega
    USE p_io_param, ONLY: iuncurrent
    IF (.NOT. lcurrent) RETURN
    !
    OPEN (unit=iuncurrent, file=file_current)
    SELECT CASE (dim)
    CASE (1)
      WRITE (iuncurrent, '(A)') '# Current density in 1D'
      WRITE (iuncurrent, '(A)') '# unit: microA'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jz'
      !> assume 1D along z direction
      apol = 3
      V_D = ABS(at(3, 3))*alat
    CASE (2)
      WRITE (iuncurrent, '(A)') '# Current density in 2D'
      WRITE (iuncurrent, '(A)') '# unit: microA/Angstrom'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jx, Jy'
      conv_factor = conv_factor/BOHR_RADIUS_ANGS
      !> assume 2D in xy plane
      V_D = ABS(at(1, 1)*at(2, 2) - at(1, 2)*at(2, 1)) &
            *alat*alat
    CASE (3)
      WRITE (iuncurrent, '(A)') '# Current density in 3D'
      WRITE (iuncurrent, '(A)') '# unit: microA/Angstrom^2'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jx, Jy, Jz'
      conv_factor = conv_factor/(BOHR_RADIUS_ANGS**2)
      V_D = omega
    CASE default
      CALL errore("i_current_init", "invalid dimension for current calculation", 1)
    END SELECT
  END SUBROUTINE p_current_setup
  SUBROUTINE p_write_current()
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE wvfct, ONLY: nbnd, wg, npw, iks => current_k
    USE klist, ONLY: nks, ngk
    USE lsda_mod, ONLY: isk, current_spin
    USE i_const, ONLY: m_inv, e1
    USE p_io_param, ONLY: iuncurrent, energy_step
    USE p_var, ONLY: curtime, idx_time
    USE p_wvfct, ONLY: p_next_evc
    USE i_ppsi, ONLY: i_pmat_diag
    INTEGER::ibnd, ipol, jpol
    COMPLEX(DP)::p_mat(nbnd, 3)
    REAL(DP)::j_val(dim)
    !
    IF (.NOT. lcurrent) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    !
    CALL start_clock("p_write_current")
    CALL p_Eext_calc(0.0_DP)
    j_val = 0.0_DP
    DO iks = 1, nks
      npw = ngk(iks)
      current_spin = isk(iks)
      CALL i_pmat_diag(p_next_evc(:, :, iks), p_mat)
      !> J = -e/V/m * sum_nk w_nk * p_nk
      DO ibnd = 1, nbnd
        DO ipol = 1, dim
          jpol = apol(ipol)
          j_val(ipol) = j_val(ipol) &
                        - e1/V_D*m_inv*wg(ibnd, iks) &
                        *REAL(p_mat(ibnd, jpol), DP)
        END DO
      END DO
    END DO
    CALL mp_sum(j_val, inter_pool_comm)
    WRITE (iuncurrent, '(F12.6, 3(1X, F18.10))') &
      curtime, (j_val(ipol)*conv_factor, ipol=1, dim)
    CALL stop_clock("p_write_current")
  END SUBROUTINE p_write_current

END MODULE p_current
