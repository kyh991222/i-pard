!> Update rho and potentials
!> Ref 1. PW/src/sum_band.f90
!> Ref 2. PP/src/local_dos.f90
SUBROUTINE e_update_rho()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: inter_pool_comm
  USE fft_base, ONLY: dffts, dfftp
  USE fft_rho, ONLY: rho_r2g, rho_g2r

  USE gvecs, ONLY: doublegrid
  USE wvfct, ONLY: npwx, npw, nbnd, wg
  !
  USE scf, ONLY: v, vnew, vltot, kedtau, rhoz_or_updw
  USE lsda_mod, ONLY: lsda, nspin
  USE noncollin_module, ONLY: noncolin
  !
  USE e_wvfct, ONLY: e_charge, e_new_rho, e_next_vrs
  USE i_ext, ONLY: i_calc_ext
  IMPLICIT NONE
  !
  CALL start_clock('e_update_rho')
  ! ... Build rho
  e_new_rho%of_r = 0._DP
  IF (.NOT. noncolin) THEN
    CALL e_update_rho_collin()
  ELSE
    CALL e_update_rho_noncolin()
  END IF
  CALL mp_sum(e_new_rho%of_r, inter_pool_comm)

  ! ... convert to G-space (optimized)
  CALL rho_r2g(dfftp, e_new_rho%of_r, e_new_rho%of_g)
  IF (lsda) CALL rhoz_or_updw(e_new_rho, 'r_and_g', '->rhoz')

  CALL i_calc_ext()

  ! ... Compute Hartree and XC contribution of charge density
  e_charge = 0._DP
  vnew%of_r(:, :) = v%of_r(:, :)
  CALL e_v_of_rho(e_charge)
  vnew%of_r(:, :) = v%of_r(:, :) - vnew%of_r(:, :)

  ! ... Compute total local potential
  CALL set_vrs(e_next_vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, nspin, doublegrid)
  !
  CALL stop_clock('e_update_rho')
  RETURN

CONTAINS
  SUBROUTINE e_update_rho_collin()
    USE fft_wave, ONLY: wave_g2r
    USE fft_interfaces, ONLY: fft_interpolate
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k, ngk, nks
    USE wavefunctions, ONLY: psic
    USE lsda_mod, ONLY: lsda, isk, current_spin
    USE e_wvfct, ONLY: e_next_evc
    REAL(DP)::grids_local(dffts%nnr)
    REAL(DP)::gridd_local(dfftp%nnr)
    INTEGER::idx_ks, ibnd, iir
    REAL(DP)::w1

    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      IF (lsda) current_spin = isk(idx_ks)

      grids_local = 0._DP
      DO ibnd = 1, nbnd
        w1 = wg(ibnd, idx_ks)/omega
        IF (w1 == 0._DP) CYCLE
        ! ... FFT from G-space to R-space
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), &
                      psic, dffts, igk=igk_k(:, idx_ks))
        !
        ! ... increment the charge density ...
        !
        CALL get_rho(grids_local, dffts%nnr, w1, psic)
      END DO

      CALL fft_interpolate(dffts, grids_local, dfftp, gridd_local)

      e_new_rho%of_r(:, current_spin) = &
        e_new_rho%of_r(:, current_spin) + gridd_local(:)
    END DO

  END SUBROUTINE e_update_rho_collin
  !
  SUBROUTINE e_update_rho_noncolin()
    USE fft_wave, ONLY: wave_g2r
    USE fft_interfaces, ONLY: fft_interpolate
    USE cell_base, ONLY: omega
    USE klist, ONLY: igk_k, ngk, nks
    USE wavefunctions, ONLY: psic_nc
    USE noncollin_module, ONLY: domag, npol
    USE e_wvfct, ONLY: e_next_evc
    REAL(DP)::grids(dffts%nnr, 4)
    REAL(DP)::gridd(dfftp%nnr, 4)
    REAL(DP)::re1_val, im1_val, re2_val, im2_val
    REAL(DP)::abs2_1_val, abs2_2_val
    INTEGER::idx_ks, ibnd, ipol
    REAL(DP)::w1
    !
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      grids = 0._DP
      !
      DO ibnd = 1, nbnd
        w1 = wg(ibnd, idx_ks)/omega
        IF (w1 == 0._DP) CYCLE
        ! Noncollinear case without task groups
        !
        CALL wave_g2r(e_next_evc(1:npw, ibnd:ibnd, idx_ks), &
                      psic_nc(:, 1), dffts, igk=igk_k(:, idx_ks))
        CALL wave_g2r(e_next_evc(npwx + 1:npwx + npw, ibnd:ibnd, idx_ks), &
                      psic_nc(:, 2), dffts, igk=igk_k(:, idx_ks))
        !
        ! increment the charge density ...
        !
        DO ipol = 1, npol
          CALL get_rho(grids(:, 1), dffts%nnr, w1, psic_nc(:, ipol))
        END DO
        !
        ! In this case, calculate also the three
        ! components of the magnetization (stored in rho%of_r(ir,2-4))
        !
        IF (domag) THEN
          CALL get_rho_domag(grids(:, :), dffts%nnr, w1, psic_nc(:, :))
        ELSE
          grids(:, 2:4) = 0.0_DP
        END IF
      END DO

      CALL fft_interpolate(dffts, grids(:, 1), dfftp, gridd(:, 1))
      CALL fft_interpolate(dffts, grids(:, 2), dfftp, gridd(:, 2))
      CALL fft_interpolate(dffts, grids(:, 3), dfftp, gridd(:, 3))
      CALL fft_interpolate(dffts, grids(:, 4), dfftp, gridd(:, 4))
      e_new_rho%of_r = e_new_rho%of_r + gridd
    END DO
  END SUBROUTINE e_update_rho_noncolin
END SUBROUTINE e_update_rho
! ================================================== !
SUBROUTINE get_rho(rho_loc, nrxxs_loc, w1_loc, psic_loc)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER :: nrxxs_loc
  REAL(DP) :: rho_loc(nrxxs_loc)
  REAL(DP) :: w1_loc
  COMPLEX(DP) :: psic_loc(nrxxs_loc)
  INTEGER :: ir
  !$omp parallel do
  DO ir = 1, nrxxs_loc
    !
    rho_loc(ir) = rho_loc(ir) + &
                  w1_loc*(DBLE(psic_loc(ir))**2 + &
                          AIMAG(psic_loc(ir))**2)
    !
  END DO
  !$omp end parallel do
END SUBROUTINE get_rho
! ================================================== !
SUBROUTINE get_rho_domag(rho_loc, nrxxs_loc, w1_loc, psic_loc)
  USE kinds, ONLY: DP
  IMPLICIT NONE
  INTEGER :: nrxxs_loc
  REAL(DP) :: rho_loc(:, :)
  REAL(DP) :: w1_loc
  COMPLEX(DP) :: psic_loc(:, :)
  INTEGER :: ir
  !$omp parallel do
  DO ir = 1, nrxxs_loc
    !
    rho_loc(ir, 2) = rho_loc(ir, 2) + w1_loc*2.D0* &
                     (DBLE(psic_loc(ir, 1))*DBLE(psic_loc(ir, 2)) + &
                      AIMAG(psic_loc(ir, 1))*AIMAG(psic_loc(ir, 2)))

    rho_loc(ir, 3) = rho_loc(ir, 3) + w1_loc*2.D0* &
                     (DBLE(psic_loc(ir, 1))*AIMAG(psic_loc(ir, 2)) - &
                      DBLE(psic_loc(ir, 2))*AIMAG(psic_loc(ir, 1)))

    rho_loc(ir, 4) = rho_loc(ir, 4) + w1_loc* &
                     (DBLE(psic_loc(ir, 1))**2 + AIMAG(psic_loc(ir, 1))**2 &
                      - DBLE(psic_loc(ir, 2))**2 - AIMAG(psic_loc(ir, 2))**2)
    !
  END DO
  !$omp end parallel do
END SUBROUTINE get_rho_domag
