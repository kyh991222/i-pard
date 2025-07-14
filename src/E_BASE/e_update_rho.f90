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
  USE scf, ONLY: rho, v, vnew, vltot, vrs, kedtau
  USE lsda_mod, ONLY: lsda, nspin, isk
  USE noncollin_module, ONLY: noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE e_scf, ONLY: e_charge, e_next_evc, e_new_rho_r, e_new_rho_g, e_next_vrs
  IMPLICIT NONE
  INTEGER::ispin
  REAL(DP)::wg_val
  !
  CALL start_clock('e_update_rho')
  ! ... Build rho
  ispin = 1
  e_new_rho_r = 0._DP
  IF (.NOT. noncolin) THEN
    CALL e_update_rho_collin()
  ELSE
    CALL e_update_rho_noncolin()
  END IF
  CALL mp_sum(e_new_rho_r, inter_pool_comm)
  e_new_rho_r(:, :) = e_new_rho_r(:, :)/omega

  ! ... convert to G-space (optimized)
  DO ispin = 1, nspin
    psic(1:dfftp%nnr) = DCMPLX(e_new_rho_r(1:dfftp%nnr, ispin), 0._DP)
    CALL fwfft('Rho', psic, dfftp)
    e_new_rho_g(:, ispin) = psic(dfftp%nl(:))
  END DO

  rho%of_r(:, :) = e_new_rho_r(:, :)
  rho%of_g(:, :) = e_new_rho_g(:, :)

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

CONTAINS
  SUBROUTINE e_update_rho_collin()
    REAL(DP)::grids_local(dffts%nnr)
    REAL(DP)::gridd_local(dfftp%nnr)
    REAL(DP)::spin_factor
    INTEGER::idx_ks, ibnd, iir

    DO idx_ks = 1, nks
      npw = ngk(idx_ks)

      ! Determine spin factor for magnetization: +1 for spin up, -1 for spin down
      spin_factor = 1.0_DP
      IF (lsda .AND. isk(idx_ks) == 2) spin_factor = -1.0_DP

      grids_local(:) = 0._DP
      DO ibnd = 1, nbnd
        wg_val = wg(ibnd, idx_ks)
        IF (wg_val == 0._DP) CYCLE
        ! ... FFT from G-space to R-space
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), psic(:), dffts, &
                      igk=igk_k(:, idx_ks))
        ! ... charge density: rho = |psi|^2
        DO iir = 1, dffts%nnr
          grids_local(iir) = grids_local(iir) + wg_val*(DBLE(psic(iir))**2 + DIMAG(psic(iir))**2)
        END DO
      END DO

      CALL fft_interpolate(dffts, grids_local, dfftp, gridd_local)

      ! Optimized: directly compute total density (up+down) and magnetization (up-down)
      IF (lsda) THEN
        ! For LSDA: accumulate both total density and magnetization simultaneously
        e_new_rho_r(:, 1) = e_new_rho_r(:, 1) + gridd_local(:)                    ! total density (up+down)
        e_new_rho_r(:, 2) = e_new_rho_r(:, 2) + spin_factor*gridd_local(:)      ! magnetization (up-down)
      ELSE
        ! For non-spin-polarized case
        e_new_rho_r(:, 1) = e_new_rho_r(:, 1) + gridd_local(:)
      END IF
    END DO

  END SUBROUTINE e_update_rho_collin
  !
  SUBROUTINE e_update_rho_noncolin()
    REAL(DP)::grids1(dffts%nnr), grids2(dffts%nnr), grids3(dffts%nnr), grids4(dffts%nnr)
    REAL(DP)::gridd1(dfftp%nnr), gridd2(dfftp%nnr), gridd3(dfftp%nnr), gridd4(dfftp%nnr)
    COMPLEX(DP), ALLOCATABLE::cwfcs1(:, :), cwfcs2(:, :)
    REAL(DP)::re1_val, im1_val, re2_val, im2_val
    REAL(DP)::abs2_1_val, abs2_2_val
    INTEGER::idx_ks, ibnd, iir
    !
    ALLOCATE (cwfcs1(dffts%nnr, nbnd))
    ALLOCATE (cwfcs2(dffts%nnr, nbnd))
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      grids1 = 0._DP
      grids2 = 0._DP
      grids3 = 0._DP
      grids4 = 0._DP
      !
      DO ibnd = 1, nbnd
        wg_val = wg(ibnd, idx_ks)
        IF (wg_val == 0._DP) CYCLE
        ! ... FFT from G-space to R-space
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), cwfcs1(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
        CALL wave_g2r(e_next_evc(npwx + 1:npwx + npw, ibnd:ibnd, idx_ks), cwfcs2(:, ibnd), dffts, &
                      igk=igk_k(:, idx_ks))
        !... charge density
        DO iir = 1, dffts%nnr
          re1_val = DBLE(cwfcs1(iir, ibnd))
          im1_val = DIMAG(cwfcs1(iir, ibnd))
          re2_val = DBLE(cwfcs2(iir, ibnd))
          im2_val = DIMAG(cwfcs2(iir, ibnd))

          abs2_1_val = re1_val**2 + im1_val**2
          abs2_2_val = re2_val**2 + im2_val**2

          ! rho = |psi1|^2 + |psi2|^2
          grids1(iir) = grids1(iir) + wg_val*(abs2_1_val + abs2_2_val)
          ! rho = 2*Re(psi1*Conj(psi2))
          grids2(iir) = grids2(iir) + 2.0D0*wg_val*(re1_val*re2_val + im1_val*im2_val)
          ! rho = 2*Im(psi1*Conj(psi2))
          grids3(iir) = grids3(iir) + 2.0D0*wg_val*(re1_val*im2_val - im1_val*re2_val)
          ! rho = |psi1|^2 - |psi2|^2
          grids4(iir) = grids4(iir) + wg_val*(abs2_1_val - abs2_2_val)
        END DO
      END DO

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
  END SUBROUTINE e_update_rho_noncolin
END SUBROUTINE e_update_rho
