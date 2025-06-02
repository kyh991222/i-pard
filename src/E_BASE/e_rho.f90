SUBROUTINE e_rho(e_evc, e_rho_r, e_rho_g)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm
  USE fft_base, ONLY: dffts, dfftp
  USE fft_interfaces, ONLY: fwfft, invfft, fft_interpolate
  !
  USE cell_base, ONLY: omega
  USE klist, ONLY: nks, ngk, igk_k
  USE gvecs, ONLY: doublegrid
  USE gvect, ONLY: ngm
  USE wvfct, ONLY: npw, npwx, nbnd, wg
  !
  USE wavefunctions, ONLY: psic
  USE uspp, ONLY: okvan, becsum
  USE paw_variables, ONLY: okpaw
  !
  USE scf, ONLY: rho, rho_core, rhog_core, &
                 v, vnew, vltot, vrs, kedtau
  USE ener, ONLY: ehart, etxc, vtxc
  USE lsda_mod, ONLY: lsda, nspin, isk
  USE noncollin_module, ONLY: npol
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_scf, ONLY: e_charge, e_vrs
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::e_evc(npwx*npol, nbnd, nks)
  REAL(DP), INTENT(INOUT)::e_rho_r(dfftp%nnr, nspin)
  COMPLEX(DP), INTENT(OUT)::e_rho_g(ngm, nspin)
  INTEGER::idx_ks, ibnd, ispin
  REAL(DP)::grids(dffts%nnr)
  REAL(DP)::gridd(dfftp%nnr)
  REAL(DP)::eth
  !
  ! ... Build rho
  e_rho_r(:, :) = 0.D0
  e_rho_g(:, :) = 0.D0
  ispin = 1
  DO idx_ks = 1, nks
    npw = ngk(idx_ks)
    IF (lsda) ispin = isk(idx_ks)
    grids(:) = 0.D0
    gridd(:) = 0.D0
    DO ibnd = 1, nbnd
      IF (wg(ibnd, idx_ks) == 0.D0) CYCLE
      ! ... FFT from G-space to R-space
      psic(1:dffts%nnr) = ZERO_DCMPLX
      psic(dffts%nl(igk_k(1:npw, idx_ks))) = e_evc(1:npw, ibnd, idx_ks)
      CALL invfft('Wave', psic, dffts)
      ! ... charge density: rho = |psi|^2
      grids(1:dffts%nnr) = grids(1:dffts%nnr) &
                           + DBLE(psic(1:dffts%nnr) &
                                  *CONJG(psic(1:dffts%nnr)))*wg(ibnd, idx_ks)
    END DO
    CALL fft_interpolate(dffts, grids, dfftp, gridd)
    e_rho_r(1:dfftp%nnr, ispin) = e_rho_r(1:dfftp%nnr, ispin) + gridd(1:dfftp%nnr)
  END DO
  CALL mp_sum(e_rho_r, inter_pool_comm)

  e_rho_r(:, :) = e_rho_r(:, :)/omega
  ! ... convert to G-space
  DO ispin = 1, nspin
    psic(:) = 0.D0
    psic(1:dfftp%nnr) = DCMPLX(e_rho_r(1:dfftp%nnr, ispin), 0.D0)
    CALL fwfft('Rho', psic, dfftp)
    e_rho_g(1:ngm, ispin) = psic(dfftp%nl(1:ngm))
  END DO

  ! ... save charge density
  rho%of_r(:, :) = 0.D0
  rho%of_g(:, :) = 0.D0
  IF (nspin /= 2) THEN
    rho%of_r(1:dfftp%nnr, 1:nspin) = e_rho_r(1:dfftp%nnr, 1:nspin)
    rho%of_g(1:ngm, 1:nspin) = e_rho_g(1:ngm, 1:nspin)
  ELSE
    ! rho > 1=tot / 2=mag
    ! e_rho > 1=spin up / 2=spin down
    rho%of_r(1:dfftp%nnr, 1) = e_rho_r(1:dfftp%nnr, 1) + e_rho_r(1:dfftp%nnr, 2)
    rho%of_r(1:dfftp%nnr, 2) = e_rho_r(1:dfftp%nnr, 1) - e_rho_r(1:dfftp%nnr, 2)
    rho%of_g(1:ngm, 1) = e_rho_g(1:ngm, 1) + e_rho_g(1:ngm, 2)
    rho%of_g(1:ngm, 2) = e_rho_g(1:ngm, 1) - e_rho_g(1:ngm, 2)
  END IF

  ! ... Compute Hartree and XC contribution of charge density
  ehart = 0.D0
  e_charge = 0.D0
  vnew%of_r(:, :) = v%of_r(:, :)
  CALL e_v_of_rho(e_charge)
  vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)

  ! ... Compute total local potential
  vrs = 0.0D0
  CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, doublegrid)
  e_vrs(:, :, 2) = 0.0D0
  e_vrs(1:dffts%nnr, 1:nspin, 2) = vrs(1:dffts%nnr, 1:nspin)
  RETURN
END SUBROUTINE e_rho

