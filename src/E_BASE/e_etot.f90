SUBROUTINE e_etot(e_evc)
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
  USE lsda_mod, ONLY: isk, current_spin, nspin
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
  USE e_scf, ONLY: e_charge
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::e_evc(npwx*npol, nbnd, nks)
  REAL(DP), EXTERNAL::ewald
  INTEGER::ibnd, ipw, ispin, iir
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

    ! ... Kinetic energy
    CALL g2_kin(current_k)
    vkb(:, :) = ZERO_DCMPLX
    CALL init_us_2(npw, igk_k(1, current_k), xk(:, current_k), vkb)

    ! ... eigenvalue energy
    h_evc(:, :) = ZERO_DCMPLX
    CALL e_h_psi(nbnd, e_evc(:, :, current_k), h_evc(:, :))

    IF (okvan) THEN
      s_evc(:, :) = ZERO_DCMPLX
      CALL s_psi(npwx, npw, nbnd, e_evc(:, :, current_k), s_evc(:, :))
    END IF

    DO ibnd = 1, nbnd
      h_sum = 0.0_DP
      IF (okvan) s_sum = 0.0_DP

      DO ipw = 1, npw
        h_sum = h_sum + DBLE(CONJG(e_evc(ipw, ibnd, current_k))*h_evc(ipw, ibnd))
        IF (okvan) s_sum = s_sum + DBLE(CONJG(e_evc(ipw, ibnd, current_k))*s_evc(ipw, ibnd))
      END DO

      IF (noncolin) THEN
        DO ipw = npwx + 1, npwx + npw
          h_sum = h_sum + DBLE(CONJG(e_evc(ipw, ibnd, current_k))*h_evc(ipw, ibnd))
          IF (okvan) s_sum = s_sum + DBLE(CONJG(e_evc(ipw, ibnd, current_k))*s_evc(ipw, ibnd))
        END DO
      END IF

      CALL mp_sum(h_sum, intra_bgrp_comm)
      IF (okvan) CALL mp_sum(s_sum, intra_bgrp_comm)

      IF (okvan) eigen(ibnd, current_k) = h_sum/s_sum
      IF (.NOT. okvan) eigen(ibnd, current_k) = h_sum
    END DO

    DO ibnd = 1, nbnd
      Energy = Energy + eigen(ibnd, current_k)*wg(ibnd, current_k)
    END DO
  END DO
  CALL mp_sum(Energy, inter_pool_comm)

  ! ... E_pot = int {V*rho}d^3r
  epot = 0.0_DP
  DO ispin = 1, nspin
    DO iir = 1, dfftp%nnr
      epot = epot + v%of_r(iir, ispin)*rho%of_r(iir, ispin)
    END DO
  END DO

  epot = epot/(dfftp%nr1*dfftp%nr2*dfftp%nr3)*omega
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
  WRITE (stdout, *)
  WRITE (stdout, '("     charge      :",F18.10)') e_charge
  WRITE (stdout, '("     Total energy:",F18.10," Ry")') etot
  CALL deallocate_bec_type(becp)
END SUBROUTINE e_etot
