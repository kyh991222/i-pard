!> Extra forces
MODULE i_ext
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  LOGICAL::use_tot_fint = .FALSE.
  !< use total internal forces
  !< not impose: total internal forces = 0
  LOGICAL::lext
  INTEGER::field_type = 0
  !< Field type
  !  1: A(r,t) = A(r)
  !  2: A(r,t) = A*t = -c(E_0)t
  !
  ! E = -(1/c)(∂A/∂t)
  REAL(DP)::E_amp(3) = 0  !< electric field amplitude
  REAL(DP)::E_current(3)  !< electric field current at current time step
  !
  REAL(DP)::vec_pot(3) !< vector potential
  !
CONTAINS
  SUBROUTINE i_ext_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(field_type, ionode_id, intra_image_comm)
    CALL mp_bcast(E_amp, ionode_id, intra_image_comm)
  END SUBROUTINE i_ext_bcast
  ! ==================================================
  SUBROUTINE i_ext_checkin()
    IF (field_type == 0) RETURN
    IF (field_type < 0 .OR. field_type > 2) &
      CALL errore('i_ipard_checkin', 'field_type must be between 0 and 2', 1)
    !
    IF (ALL(E_amp == 0)) &
      CALL errore('i_ipard_checkin', 'No E_amp with but field_type given.', 1)
  END SUBROUTINE
  ! ==================================================
  SUBROUTINE i_ext_init()
    USE constants, ONLY: BOHR_RADIUS_ANGS
    USE io_files, ONLY: stdout, ionode
    USE i_const, ONLY: E_ry2si
    USE i_var, ONLY: idx_time, nmax
    USE i_io_param, ONLY: iunEfield
    lext = .TRUE.
    WRITE (stdout, "(5X,A,I)") 'Field type:', field_type
    WRITE (stdout, "(5X,A,3F)") 'E_amp(V/Angstrom):', E_amp
    !
    SELECT CASE (field_type)
    CASE (0)
      lext = .FALSE.
      vec_pot = 0.0_DP
      E_current = 0.0_DP
    CASE (1)
    CASE (2)
    CASE default
      CALL errore('i_ext_init', 'Unknown field_type', 1)
    END SELECT
    !
    IF (ionode .AND. (field_type /= 0)) THEN
      OPEN (unit=iunEfield, file='Efield.dat')
      WRITE (iunEfield, '(A)') '# Time_step   E_x,y,z(V/Angstrom), A_x,y,z(V)'
      DO idx_time = 1, nmax
        CALL i_calc_ext(0.0_DP)
        WRITE (iunEfield, '(I8,6F20.10)') idx_time, E_current, &
          vec_pot*BOHR_RADIUS_ANGS !< c*t from ry to angstrom
      END DO
      idx_time = 0
      E_current = 0.0_DP
      vec_pot = 0.0_DP
      CLOSE (iunEfield)
    END IF

    ! V/Angstrom to atomic unit
    E_amp = E_amp/E_ry2si
  END SUBROUTINE i_ext_init
  ! ==================================================
  !> Ref) PW/src/g2_kin.f90
  SUBROUTINE i_g2kin_ext()
    USE constants, ONLY: sqrt2
    USE cell_base, ONLY: tpiba2, tpiba
    USE gvecw, ONLY: ecfixed, qcutz, q2sigma
    USE klist, ONLY: xk, ngk, igk_k
    USE gvect, ONLY: g
    USE wvfct, ONLY: g2kin, iks => current_k
    USE i_const, ONLY: alpha
    INTEGER::ig, npw, i
    REAL(DP)::xk1, xk2, xk3
    !
    npw = ngk(iks)
    xk1 = xk(1, iks)
    xk2 = xk(2, iks)
    xk3 = xk(3, iks)
    !
    !$acc parallel loop present(g2kin, g, igk_k)
    DO i = 1, npw
      ! IPARD CHANGED
      g2kin(i) = ((xk1 + g(1, igk_k(i, iks)) + vec_pot(1)*alpha/sqrt2/tpiba)**2 + &
                  (xk2 + g(2, igk_k(i, iks)) + vec_pot(2)*alpha/sqrt2/tpiba)**2 + &
                  (xk3 + g(3, igk_k(i, iks)) + vec_pot(3)*alpha/sqrt2/tpiba)**2)*tpiba2
    END DO
    !
    IF (qcutz > 0.D0) THEN
      !$acc parallel loop present(g2kin)
      DO ig = 1, npw
        g2kin(ig) = g2kin(ig) + qcutz* &
                    (1.D0 + ERF((g2kin(ig) - ecfixed)/q2sigma))
      END DO
    END IF
    !$acc update self(g2kin)
    RETURN
    !
  END SUBROUTINE i_g2kin_ext
  ! ==================================================
  SUBROUTINE i_gauge_ext(psi)
    USE constants, ONLY: sqrt2
    USE fft_interfaces, ONLY: fft_interpolate
    USE fft_base, ONLY: dffts, dfftp
    USE fft_wave, ONLY: wave_g2r, wave_r2g
    USE cell_base, ONLY: alat
    USE wvfct, ONLY: npw, npwx, iks => current_k
    USE klist, ONLY: igk_k, ngk
    USE uspp, ONLY: nkb
    USE i_const, ONLY: alpha
    USE e_wvfct, ONLY: posi_d
    COMPLEX(DP), INTENT(INOUT) :: psi(npwx, nkb)
    INTEGER::ikb, iir
    REAL(DP)::factor, phase
    COMPLEX(DP) :: grids(dffts%nnr), gridd(dfftp%nnr)
    !
    factor = alpha*alat/sqrt2
    DO ikb = 1, nkb
      CALL wave_g2r(psi(1:npw, ikb:ikb), grids, dffts, igk=igk_k(:, iks))
      CALL fft_interpolate(dffts, grids, dfftp, gridd)

      !... psi(r,t) <- psi(r) * exp(i alpha A(r))
      DO iir = 1, dfftp%nnr
        phase = SUM(vec_pot(1:3)*posi_d(1:3, iir)*factor)
        gridd(iir) = gridd(iir)*DCMPLX(DCOS(phase), -DSIN(phase))
      END DO

      CALL fft_interpolate(dfftp, gridd, dffts, grids)
      CALL wave_r2g(grids, psi(1:npw, ikb:ikb), dffts, igk=igk_k(:, iks))
    END DO
  END SUBROUTINE i_gauge_ext
  ! ==================================================
  SUBROUTINE i_calc_ext(shift)
    USE i_const, ONLY: SOL
    USE i_var, ONLY: idx_time, dt_ry
    REAL(DP), INTENT(IN)::shift
    REAL(DP)::cur_time_ry
    cur_time_ry = (idx_time + shift)*dt_ry
    !
    SELECT CASE (field_type)
    CASE (1)
      ! A(r,t) = A
      vec_pot = E_amp
      E_current = 0
    CASE (2)
      ! A(r,t) = A*t
      vec_pot = -(E_amp*SOL*2.0_DP)*cur_time_ry
      E_current = E_amp
    END SELECT
  END SUBROUTINE i_calc_ext
  ! ==================================================
  SUBROUTINE i_force_int(force, ipol)
    !> Internal Forces.
    USE kinds, ONLY: DP
    USE ions_base, ONLY: nat
    REAL(DP), INTENT(INOUT) :: force(3, nat)
    INTEGER, INTENT(IN)::ipol
  END SUBROUTINE i_force_int
  SUBROUTINE i_force_ext(force)
    !> External Forces.
    !> Ref) PW/src/add_efield.f90
    USE kinds, ONLY: DP
    USE constants, ONLY: e2
    USE ions_base, ONLY: nat, ityp, zv
    REAL(DP), INTENT(INOUT) :: force(3, nat)
    INTEGER::iat
    REAL(DP)::e1
    !
    IF (.NOT. lext) RETURN !< early return
    e1 = SQRT(e2)
    CALL i_calc_ext(0.0_DP)
    DO iat = 1, nat
      force(:, iat) = force(:, iat) + e1*E_current(:) &
                      *zv(ityp(iat))
    END DO
  END SUBROUTINE i_force_ext
END MODULE i_ext
