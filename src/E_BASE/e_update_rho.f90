!> Update rho and potentials
!> Ref 1. PW/src/sum_band.f90
!> Ref 2. PP/src/local_dos.f90
SUBROUTINE e_update_rho()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm
  USE fft_base, ONLY: dffts, dfftp
  USE fft_interfaces, ONLY: fwfft, invfft, fft_interpolate
  USE fft_wave, ONLY: wave_g2r
  !
  USE cell_base, ONLY: omega
  USE klist, ONLY: nks, ngk, igk_k
  USE gvecs, ONLY: doublegrid
  USE wvfct, ONLY: npwx, npw, nbnd, wg
  !
  USE wavefunctions, ONLY: psic
  !
  USE scf, ONLY: v, vnew, vltot, vrs, kedtau
  USE lsda_mod, ONLY: lsda, nspin, isk
  USE noncollin_module, ONLY: noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_scf, ONLY: e_charge, e_next_evc, e_new_rho_r, e_new_rho_g, e_next_vrs
  IMPLICIT NONE
  INTEGER::idx_ks, ibnd, ispin
  REAL(DP)::grids(dffts%nnr)
  REAL(DP)::gridd(dfftp%nnr)
  COMPLEX(DP), ALLOCATABLE::cwfcs1(:, :), cwfcs2(:, :)
  !
  CALL start_clock('e_update_rho')
  ! ... Build rho
  ispin = 1
  e_new_rho_r(:, :) = 0._DP
  IF (.NOT. noncolin) THEN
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
        grids(:) = grids(:) + wg(ibnd, idx_ks) &
                   *DBLE(psic(1:dffts%nnr)*CONJG(psic(1:dffts%nnr)))
      END DO
      CALL fft_interpolate(dffts, grids, dfftp, gridd)
      !
      e_new_rho_r(:, ispin) = e_new_rho_r(:, ispin) + gridd(:)
    END DO
  ELSE
    ALLOCATE (cwfcs1(dffts%nnr, nbnd))
    ALLOCATE (cwfcs2(dffts%nnr, nbnd))

    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), cwfcs1(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
        CALL wave_g2r(e_next_evc(npwx + 1:npwx + npw, ibnd:ibnd, idx_ks), cwfcs2(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
      END DO

      grids = 0
      gridd = 0
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        ! ... rho = |psi1|^2 + |psi2|^2
        grids(:) = grids(:) + wg(ibnd, idx_ks) &
                   *(DBLE(cwfcs1(:, ibnd))**2 &
                     + DIMAG(cwfcs1(:, ibnd))**2 &
                     + DBLE(cwfcs2(:, ibnd))**2 &
                     + DIMAG(cwfcs2(:, ibnd))**2)
      END DO
      CALL fft_interpolate(dffts, grids, dfftp, gridd)
      e_new_rho_r(:, 1) = e_new_rho_r(:, 1) + gridd(:)

      grids = 0
      gridd = 0
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        ! ... rho = 2*Re(psi1*Conj(psi2))
        grids(:) = grids(:) + 2.0D0*wg(ibnd, idx_ks) &
                   *(DBLE(cwfcs1(:, ibnd))*DBLE(cwfcs2(:, ibnd)) &
                     + DIMAG(cwfcs1(:, ibnd))*DIMAG(cwfcs2(:, ibnd)))
      END DO
      CALL fft_interpolate(dffts, grids, dfftp, gridd)
      e_new_rho_r(:, 2) = e_new_rho_r(:, 2) + gridd(:)

      grids = 0
      gridd = 0
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        ! ... rho = 2*Im(psi1*Conj(psi2))
        grids(:) = grids(:) + 2.0D0*wg(ibnd, idx_ks)* &
                   (DBLE(cwfcs1(:, ibnd))*DIMAG(cwfcs2(:, ibnd)) &
                    - DIMAG(cwfcs1(:, ibnd))*DBLE(cwfcs2(:, ibnd)))
      END DO
      CALL fft_interpolate(dffts, grids, dfftp, gridd)
      e_new_rho_r(:, 3) = e_new_rho_r(:, 3) + gridd(:)

      grids = 0
      gridd = 0
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        ! ... rho = |psi1|^2 - |psi2|^2
        grids(:) = grids(:) + wg(ibnd, idx_ks)* &
                   (DBLE(cwfcs1(:, ibnd))**2 &
                    + DIMAG(cwfcs1(:, ibnd))**2 &
                    - DBLE(cwfcs2(:, ibnd))**2 &
                    - DIMAG(cwfcs2(:, ibnd))**2)
      END DO
      CALL fft_interpolate(dffts, grids, dfftp, gridd)
      e_new_rho_r(:, 4) = e_new_rho_r(:, 4) + gridd(:)
    END DO
  END IF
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
  !
  CALL stop_clock('e_update_rho')
  RETURN
END SUBROUTINE e_update_rho
