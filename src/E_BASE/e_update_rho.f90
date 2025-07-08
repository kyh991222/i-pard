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
  INTEGER::idx_ks, ibnd, ispin, j
  REAL(DP)::grids(dffts%nnr)
  REAL(DP)::gridd(dfftp%nnr)
  REAL(DP)::grids1(dffts%nnr), grids2(dffts%nnr), grids3(dffts%nnr), grids4(dffts%nnr)
  REAL(DP)::gridd1(dfftp%nnr), gridd2(dfftp%nnr), gridd3(dfftp%nnr), gridd4(dfftp%nnr)
  REAL(DP)::wg_val
  REAL(DP)::re1(dffts%nnr), im1(dffts%nnr), re2(dffts%nnr), im2(dffts%nnr)
  REAL(DP)::abs2_1(dffts%nnr), abs2_2(dffts%nnr)
  COMPLEX(DP), ALLOCATABLE::cwfcs1(:, :), cwfcs2(:, :)
  !
  CALL start_clock('e_update_rho')
  ! ... Build rho
  ispin = 1
  e_new_rho_r = 0._DP
  IF (.NOT. noncolin) THEN
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      IF (lsda) ispin = isk(idx_ks)
      !
      grids(:) = 0._DP
      DO ibnd = 1, nbnd
        wg_val = wg(ibnd, idx_ks)
        IF (wg_val == 0._DP) CYCLE
        ! ... FFT from G-space to R-space
        psic(:) = ZERO_DCMPLX
        psic(dffts%nl(igk_k(1:npw, idx_ks))) = e_next_evc(1:npw, ibnd, idx_ks)
        CALL invfft('Wave', psic, dffts)
        ! ... charge density: rho = |psi|^2 (optimized)
        DO j = 1, dffts%nnr
          grids(j) = grids(j) + wg_val*(DBLE(psic(j))**2 + DIMAG(psic(j))**2)
        END DO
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

      ! Pre-transform all wavefunctions for this k-point
      DO ibnd = 1, nbnd
        IF (wg(ibnd, idx_ks) == 0._DP) CYCLE
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), cwfcs1(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
        CALL wave_g2r(e_next_evc(npwx + 1:npwx + npw, ibnd:ibnd, idx_ks), cwfcs2(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
      END DO

      ! Initialize temporary arrays for all spin components
      grids1 = 0._DP
      grids2 = 0._DP
      grids3 = 0._DP
      grids4 = 0._DP

      ! Compute all spin components in a single loop
      DO ibnd = 1, nbnd
        wg_val = wg(ibnd, idx_ks)
        IF (wg_val == 0._DP) CYCLE

        ! Pre-compute components once (avoid array assignments)
        DO j = 1, dffts%nnr
          re1(j) = DBLE(cwfcs1(j, ibnd))
          im1(j) = DIMAG(cwfcs1(j, ibnd))
          re2(j) = DBLE(cwfcs2(j, ibnd))
          im2(j) = DIMAG(cwfcs2(j, ibnd))

          abs2_1(j) = re1(j)**2 + im1(j)**2
          abs2_2(j) = re2(j)**2 + im2(j)**2

        END DO
        ! rho = |psi1|^2 + |psi2|^2
        grids1(:) = grids1(:) + wg_val*(abs2_1(:) + abs2_2(:))

        ! rho = 2*Re(psi1*Conj(psi2))
        grids2(:) = grids2(:) + 2.0D0*wg_val*(re1(:)*re2(:) + im1(:)*im2(:))

        ! rho = 2*Im(psi1*Conj(psi2))
        grids3(:) = grids3(:) + 2.0D0*wg_val*(re1(:)*im2(:) - im1(:)*re2(:))

        ! rho = |psi1|^2 - |psi2|^2
        grids4(:) = grids4(:) + wg_val*(abs2_1(:) - abs2_2(:))
      END DO

      ! Perform FFT interpolations
      CALL fft_interpolate(dffts, grids1, dfftp, gridd1)
      CALL fft_interpolate(dffts, grids2, dfftp, gridd2)
      CALL fft_interpolate(dffts, grids3, dfftp, gridd3)
      CALL fft_interpolate(dffts, grids4, dfftp, gridd4)
      e_new_rho_r(:, 1) = e_new_rho_r(:, 1) + gridd1(:)
      e_new_rho_r(:, 2) = e_new_rho_r(:, 2) + gridd2(:)
      e_new_rho_r(:, 3) = e_new_rho_r(:, 3) + gridd3(:)
      e_new_rho_r(:, 4) = e_new_rho_r(:, 4) + gridd4(:)
    END DO

    DEALLOCATE (cwfcs1, cwfcs2)
  END IF
  CALL mp_sum(e_new_rho_r, inter_pool_comm)
  e_new_rho_r(:, :) = e_new_rho_r(:, :)/omega

  ! ... convert to G-space (optimized)
  DO ispin = 1, nspin
    psic(1:dfftp%nnr) = DCMPLX(e_new_rho_r(1:dfftp%nnr, ispin), 0._DP)
    psic(dfftp%nnr + 1:) = ZERO_DCMPLX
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
