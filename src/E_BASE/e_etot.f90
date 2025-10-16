SUBROUTINE e_etot()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm, inter_pool_comm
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
  IMPLICIT NONE
  REAL(DP), EXTERNAL::ewald
  INTEGER::ibnd, ipw
  REAL(DP)::Energy !< Energy of the electrons
  REAL(DP)::epot   !< Potential energy of the electrons
  REAL(DP)::h_sum
  REAL(DP)::s_sum
  COMPLEX(DP)::H_evc(npwx*npol)
  COMPLEX(DP)::S_evc(npwx*npol)
  !
  CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  Energy = 0.0_DP
  DO current_k = 1, nks
    npw = ngk(current_k)
    current_spin = isk(current_k)

    ! ... Kinetic energy
    CALL init_us_2(npw, igk_k(1, current_k), xk(:, current_k), vkb)
    CALL i_g2kin(current_k, vkb, 0.0_DP)

    ! ... eigenvalue energy

    DO ibnd = 1, nbnd
      CALL e_hs_1psi(e_next_evc(:, ibnd, current_k), H_evc, S_evc)
      h_sum = 0.0_DP
      s_sum = 0.0_DP
      DO ipw = 1, npw
        h_sum = h_sum + DBLE(CONJG(e_next_evc(ipw, ibnd, current_k))*H_evc(ipw))
        IF (okvan) THEN
          s_sum = s_sum + DBLE(CONJG(e_next_evc(ipw, ibnd, current_k))*S_evc(ipw))
        END IF

        IF (noncolin) THEN
          h_sum = h_sum + &
                  DBLE( &
                  CONJG(e_next_evc(npwx + ipw, ibnd, current_k)) &
                  *H_evc(npwx + ipw))
          IF (okvan) THEN
            s_sum = s_sum + &
                    DBLE( &
                    CONJG(e_next_evc(npwx + ipw, ibnd, current_k)) &
                    *S_evc(npwx + ipw))
          END IF
        END IF
      END DO

      CALL mp_sum(h_sum, intra_bgrp_comm)
      IF (okvan) THEN
        CALL mp_sum(s_sum, intra_bgrp_comm)
        eigen(ibnd, current_k) = h_sum/s_sum
      ELSE
        eigen(ibnd, current_k) = h_sum
      END IF
      Energy = Energy + eigen(ibnd, current_k)*wg(ibnd, current_k)
    END DO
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
    USE io_files, ONLY: ionode, stdout
    USE klist, ONLY: nkstot
    USE ldau, ONLY: eth
    USE i_io_param, ONLY: iunetot, iuneigen
    USE i_var, ONLY: curtime
    REAL(DP)::eigen_tot(nbnd, nkstot)
    !
    ! CALL poolcollect(nbnd, nks, eigen, nkstot, eigen_tot)
    IF (.NOT. ionode) RETURN
211 FORMAT(7X, A12, ":", F18.10, ' ', A2)
    WRITE (stdout, 211) "charge      ", e_charge
    WRITE (stdout, 211) "Total energy", etot, "Ry"
2592 FORMAT(F14.6, 9999(1X, F18.10))
    WRITE (iunetot, 2592) curtime, etot*RYtoEV, ehart*RYtoEV, etxc*RYtoEV, &
      ewld*RYtoEV, Energy*RYtoEV, eth*RYtoEV, epaw*RYtoEV
    ! WRITE (iuneigen, 2592) curtime, eigen*RYtoEV
  END SUBROUTINE e_write_ener_info
END SUBROUTINE e_etot
