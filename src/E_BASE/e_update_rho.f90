!> Update rho and potentials
SUBROUTINE e_update_rho()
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
  USE scf, ONLY: v, vnew, vltot, vrs, kedtau
  USE lsda_mod, ONLY: lsda, nspin, isk
  USE noncollin_module, ONLY: npol
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_scf, ONLY: e_charge, e_next_evc, e_new_rho_r, e_new_rho_g, e_next_vrs
  IMPLICIT NONE
  INTEGER::idx_ks, ibnd, ispin
  REAL(DP)::grids(dffts%nnr)
  REAL(DP)::gridd(dfftp%nnr)
  !
  ! ... Build rho
  ispin = 1
  e_new_rho_r(:, :) = 0._DP
  DO idx_ks = 1, nks
    npw = ngk(idx_ks)
    IF (lsda) ispin = isk(idx_ks)
    !
    grids(:) = 0._DP
    gridd(:) = 0._DP
    DO ibnd = 1, nbnd
      IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
      ! ... FFT from G-space to R-space
      psic(:) = ZERO_DCMPLX
      psic(dffts%nl(igk_k(1:npw, idx_ks))) = e_next_evc(1:npw, ibnd, idx_ks)
      CALL invfft('Wave', psic, dffts)
      ! ... charge density: rho = |psi|^2
      grids(:) = grids(:) &
                 + DBLE(psic(:) &
                        *CONJG(psic(:)))*wg(ibnd, idx_ks)
    END DO
    CALL fft_interpolate(dffts, grids, dfftp, gridd)
    !
    e_new_rho_r(:, ispin) = e_new_rho_r(:, ispin) + gridd(:)
  END DO
  CALL mp_sum(e_new_rho_r, inter_pool_comm)

  e_new_rho_r(:, :) = e_new_rho_r(:, :)/omega
  ! ... convert to G-space
  DO ispin = 1, nspin
    psic(:) = 0._DP
    psic(:) = DCMPLX(e_new_rho_r(:, ispin), 0._DP)
    CALL fwfft('Rho', psic, dfftp)
    e_new_rho_g(:, ispin) = psic(dfftp%nl(:))
  END DO

  CALL e_set_rho(e_new_rho_r, e_new_rho_g)

  ! ... Compute Hartree and XC contribution of charge density
  e_charge = 0._DP
  vnew%of_r(:, :) = v%of_r(:, :)
  CALL e_v_of_rho(e_charge)
  vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)

  ! ... Compute total local potential
  CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, doublegrid)
  e_next_vrs = vrs
  RETURN
END SUBROUTINE e_update_rho
