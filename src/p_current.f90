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

  REAL(DP), ALLOCATABLE::j_val(:)

  LOGICAL::lj_mat = .FALSE.
  REAL(DP), ALLOCATABLE::j_mat(:, :, :)
  !< size: (dim, nbnd, nkstot)
CONTAINS
  SUBROUTINE p_current_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(lcurrent, ionode_id, intra_image_comm)
    CALL mp_bcast(lj_mat, ionode_id, intra_image_comm)
    CALL mp_bcast(dim, ionode_id, intra_image_comm)
    IF (dim < 1 .OR. dim > 3) CALL errore("p_current_bcast", "invalid dimension for current calculation", dim)
  END SUBROUTINE p_current_bcast
  !
  SUBROUTINE p_current_setup()
    USE constants, ONLY: BOHR_RADIUS_ANGS
    USE cell_base, ONLY: at, alat
    USE cell_base, ONLY: omega
    USE p_io_param, ONLY: iuncurrent
    IF (.NOT. (lcurrent .OR. lj_mat)) RETURN
    SELECT CASE (dim)
    CASE (1)
      !> assume 1D along z direction
      apol = 3
      V_D = ABS(at(3, 3))*alat
    CASE (2)
      !> assume 2D in xy plane
      conv_factor = conv_factor/BOHR_RADIUS_ANGS
      !> assume 2D in xy plane
      V_D = ABS(at(1, 1)*at(2, 2) - at(1, 2)*at(2, 1)) &
            *alat*alat
    CASE (3)
      conv_factor = conv_factor/(BOHR_RADIUS_ANGS**2)
      V_D = omega
    END SELECT
    !
    IF (.NOT. lcurrent) RETURN
    OPEN (unit=iuncurrent, file=file_current)
    SELECT CASE (dim)
    CASE (1)
      WRITE (iuncurrent, '(A)') '# Current density in 1D'
      WRITE (iuncurrent, '(A)') '# unit: microA'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jz'
    CASE (2)
      WRITE (iuncurrent, '(A)') '# Current density in 2D'
      WRITE (iuncurrent, '(A)') '# unit: microA/Angstrom'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jx, Jy'
    CASE (3)
      WRITE (iuncurrent, '(A)') '# Current density in 3D'
      WRITE (iuncurrent, '(A)') '# unit: microA/Angstrom^2'
      WRITE (iuncurrent, '(A)') '# Time(fs), Jx, Jy, Jz'
    CASE default
      CALL errore("i_current_init", "invalid dimension for current calculation", 1)
    END SELECT
  END SUBROUTINE p_current_setup
  ! ================================================== !
  SUBROUTINE p_write_current_init()
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nkstot
    IF (lcurrent) THEN
      ALLOCATE (j_val(dim))
      j_val = 0.0_DP
    END IF
    IF (lj_mat) THEN
      ALLOCATE (j_mat(dim, nbnd, nkstot))
      j_mat = 0.0_DP
    END IF
  END SUBROUTINE p_write_current_init
  !
  SUBROUTINE p_write_current_iter(p_mat)
    USE i_const, ONLY: m_inv
    USE wvfct, ONLY: wg
    USE e_wvfct, ONLY: nbnd, iks
    INTEGER::ibnd, ipol, jpol
    COMPLEX(DP), INTENT(IN)::p_mat(nbnd, 3)
    IF (lcurrent) THEN
      CALL start_clock("p_write_current")
      !> J = -e/V/m * sum_nk w_nk * p_nk
      DO ibnd = 1, nbnd
        DO ipol = 1, dim
          jpol = apol(ipol)
          j_val(ipol) = j_val(ipol) &
                        - e1/V_D*m_inv*wg(ibnd, iks) &
                        *REAL(p_mat(ibnd, jpol), DP)
        END DO
      END DO
      CALL stop_clock("p_write_current")
    END IF
    IF (lj_mat) THEN
      CALL start_clock("p_write_jmat")
      !> J_nk = -e/V/m p_nk
      DO ibnd = 1, nbnd
        DO ipol = 1, dim
          jpol = apol(ipol)
          j_mat(ipol, ibnd, iks) = -e1/V_D*m_inv*REAL(p_mat(ibnd, jpol), DP)
        END DO
      END DO
      CALL stop_clock("p_write_jmat")
    END IF
  END SUBROUTINE p_write_current_iter
  !
  SUBROUTINE p_write_current_fin()
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE p_var, ONLY: curtime
    USE p_io_param, ONLY: iuncurrent

    USE io_global, ONLY: ionode
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nkstot, nks
    INTEGER::ipol, iks
    INTEGER::iun_jmat
    INTEGER, EXTERNAL::find_free_unit
    IF (lcurrent) THEN
      CALL mp_sum(j_val, inter_pool_comm)
      WRITE (iuncurrent, '(F12.6, 3(1X, F18.10))') &
        curtime, (j_val(ipol)*conv_factor, ipol=1, dim)
      DEALLOCATE (j_val)
    END IF
    IF (lj_mat) THEN
      CALL poolrecover(j_mat, dim*nbnd, nkstot, nks)
      IF (ionode) THEN
        iun_jmat = find_free_unit()
        OPEN (unit=iun_jmat, file="j_mat.bin", &
              form="unformatted", access="stream", status="replace")
        WRITE (iun_jmat) j_mat*conv_factor
        CLOSE (iun_jmat)
      END IF
      DEALLOCATE (j_mat)
    END IF
  END SUBROUTINE p_write_current_fin
END MODULE p_current
