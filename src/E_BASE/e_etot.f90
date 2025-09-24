SUBROUTINE e_etot()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm, inter_pool_comm
  USE io_global, ONLY: stdout
  USE control_flags, ONLY: gamma_only
  USE wvfct, ONLY: npw, npwx, nbnd, current_k, eigen => et, wg
  USE klist, ONLY: nks, ngk, igk_k, xk
  USE gvect, ONLY: g, gg, ngm, gcutm, gstart
  USE fft_base, ONLY: dfftp
  USE cell_base, ONLY: omega, alat, at, bg
  USE ions_base, ONLY: nat, nsp, ityp, zv, tau
  !
  USE lsda_mod, ONLY: isk, current_spin, lsda
  USE noncollin_module, ONLY: noncolin, npol
  USE becmod, ONLY: becp, allocate_bec_type, deallocate_bec_type
  USE uspp, ONLY: nkb, vkb, okvan
  USE uspp_init, ONLY: init_us_2
  USE paw_variables, ONLY: okpaw, ddd_paw
  !
  USE scf, ONLY: v, rho
  USE vlocal, ONLY: strf
  USE extfield, ONLY: etotefield
  USE ener, ONLY: etot, ewld, etxc, ehart, epaw
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_wvfct, ONLY: e_charge, e_next_evc
  USE i_ext, ONLY: lext, i_g2kin_ext, i_gauge_ext
  IMPLICIT NONE
  REAL(DP), EXTERNAL::ewald
  INTEGER::ibnd
  REAL(DP)::Energy !< Energy of the electrons
  REAL(DP)::epot   !< Potential energy of the electrons
  REAL(DP)::h_sum
  REAL(DP)::s_sum
  COMPLEX(DP)::H_evc(npwx*npol, nbnd)
  COMPLEX(DP)::S_evc(npwx*npol, nbnd)
  !
  CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  Energy = 0.0_DP
  DO current_k = 1, nks
    npw = ngk(current_k)
    current_spin = isk(current_k)

    CALL init_us_2(npw, igk_k(1, current_k), xk(:, current_k), vkb)
    ! ... Kinetic energy
    IF (lext) THEN
      CALL i_g2kin_ext(current_k)
      CALL i_gauge_ext(vkb)
    ELSE
      CALL g2_kin(current_k)
    END IF

    ! ... eigenvalue energy
    CALL e_h_psi(nbnd, e_next_evc(:, :, current_k), h_evc(:, :))

    IF (okvan) THEN
      s_evc(:, :) = ZERO_DCMPLX
      CALL s_psi(npwx, npw, nbnd, e_next_evc(:, :, current_k), s_evc(:, :))
    END IF

    DO ibnd = 1, nbnd
      h_sum = SUM(DBLE(CONJG(e_next_evc(1:npw, ibnd, current_k))*h_evc(1:npw, ibnd)))
      IF (okvan) s_sum = SUM(DBLE(CONJG(e_next_evc(1:npw, ibnd, current_k))*s_evc(1:npw, ibnd)))

      IF (noncolin) THEN
        h_sum = h_sum + &
                SUM(DBLE( &
                    CONJG(e_next_evc(npwx + 1:npwx + npw, ibnd, current_k)) &
                    *h_evc(npwx + 1:npwx + npw, ibnd)))
        IF (okvan) s_sum = s_sum + &
                           SUM(DBLE( &
                               CONJG(e_next_evc(npwx + 1:npwx + npw, ibnd, current_k)) &
                               *s_evc(npwx + 1:npwx + npw, ibnd)))
      END IF

      CALL mp_sum(h_sum, intra_bgrp_comm)
      IF (okvan) THEN
        CALL mp_sum(s_sum, intra_bgrp_comm)
        eigen(ibnd, current_k) = h_sum/s_sum
      ELSE
        eigen(ibnd, current_k) = h_sum
      END IF
    END DO

    Energy = Energy + &
             SUM(eigen(:, current_k)*wg(:, current_k))
  END DO
  CALL mp_sum(Energy, inter_pool_comm)

  ! ... E_pot = int {V*rho}d^3r
  IF (.NOT. lsda) THEN
    epot = SUM(v%of_r(:, :)*rho%of_r(:, :))
  ELSE
    epot = SUM(v%of_r(:, 1)*(rho%of_r(:, 1) + rho%of_r(:, 2)) &
               + v%of_r(:, 2)*(rho%of_r(:, 1) - rho%of_r(:, 2)))*0.5
  END IF
  epot = epot*omega/(dfftp%nr1*dfftp%nr2*dfftp%nr3)
  CALL mp_sum(epot, intra_bgrp_comm)

  ! ... ewald energy
  ewld = ewald(alat, nat, nsp, ityp, zv, at, bg, tau, &
               omega, g, gg, ngm, gcutm, gstart, gamma_only, strf)

  ! ... total energy
  Energy = Energy - epot
  IF (okpaw) Energy = Energy - SUM(ddd_paw(:, :, :)*rho%bec(:, :, :))
  etot = Energy + ewld + etxc + ehart + etotefield
  IF (okpaw) etot = etot + epaw
  !
  CALL e_write_ener_info()
  CALL deallocate_bec_type(becp)
  RETURN
CONTAINS
  SUBROUTINE e_write_ener_info()
    USE constants, ONLY: RYtoEV
    USE ldau, ONLY: eth
    USE i_io_param, ONLY: iunetot, iuneigen
    USE i_var, ONLY: curtime
    !
211 FORMAT(5X, A12, ":", F18.10, ' ', A2)
    WRITE (stdout, 211) "charge      ", e_charge
    WRITE (stdout, 211) "Total energy", etot, "Ry"
2592 FORMAT(F14.6, 99(1X, F18.10))
    WRITE (iunetot, 2592) curtime, etot*RYtoEV, ehart*RYtoEV, etxc*RYtoEV, &
      ewld*RYtoEV, Energy*RYtoEV, eth*RYtoEV, epaw*RYtoEV
    WRITE (iuneigen, 2592) curtime, eigen*RYtoEV
  END SUBROUTINE e_write_ener_info
END SUBROUTINE e_etot
