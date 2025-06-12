!> @brief Time propagator using Crank-Nicolson method. \n
!! \f$ (1+i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^{n+1}_{m+1} = (1-i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^n \f$ \n
!! Use self-consistent method to compute \f$ H^{n+1/2}_m \f$ \n
!! \f$ n \f$ is idx_time, \f$ m \f$ is idx_ham.
SUBROUTINE i_propagator_CN()
  USE kinds, ONLY: DP
  USE io_global, ONLY: stdout
  USE mp, ONLY: mp_sum
  USE fft_base, ONLY: dffts, dfftp
  USE wvfct, ONLY: npw, npwx, nbnd, current_k
  USE klist, ONLY: nks, ngk
  USE gvect, ONLY: ngm
  USE uspp, ONLY: okvan, nkb
  USE becmod, ONLY: becp, allocate_bec_type, &
                    deallocate_bec_type
  !
  USE scf, ONLY: vrs
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE i_var, ONLY: dt_ry, mmax
  USE e_scf, ONLY: e_curr_evc, e_next_evc, &
                   e_old_rho_r, e_new_rho_r, &
                   e_old_rho_g, e_new_rho_g, &
                   e_curr_vrs, e_next_vrs
  USE klist, ONLY: igk_k, xk
  USE uspp, ONLY: vkb
  USE uspp_init, ONLY: init_us_2
  IMPLICIT NONE
  LOGICAL::biter !< flag for Hamiltonian iteration
  INTEGER::idx_ham !< iterative method to solve midpoint
  INTEGER::idx_ks  !< k-point index
  REAL(DP)::drho !< change in charge density
  REAL(DP)::l_sum
  REAL(DP)::thr_sum
  !
  COMPLEX(DP)::H_evc(npwx*npol, nbnd) ! H |evc>
  COMPLEX(DP)::S_evc(npwx*npol, nbnd) ! S |evc>
  COMPLEX(DP)::b_rhs(npwx*npol, nbnd) ! right-hand side for linear system Ax=b
  !
  biter = .TRUE.
  idx_ham = 0
  l_sum = 0.0_DP
  thr_sum = 0.0_DP
  !
  DO WHILE (biter)
    idx_ham = idx_ham + 1

    ! midpoint Hamiltonian
    vrs(:, :) = 0.0_DP
    vrs(:, :) = 0.5_DP*(e_curr_vrs + e_next_vrs)
    DO idx_ks = 1, nks
      npw = ngk(idx_ks)
      current_k = idx_ks
      CALL g2_kin(idx_ks)

      CALL allocate_bec_type(nkb, nbnd, becp)
      CALL e_h_psi(nbnd, e_curr_evc(:, :, idx_ks), H_evc)

      ! compute b (right-hand side) for linear system Ax=b
      b_rhs(:, :) = ZERO_DCMPLX
      IF (okvan) THEN
        CALL s_psi(npwx, npw, nbnd, e_curr_evc(1:npwx*npol, :, idx_ks), S_evc(:, :))
        b_rhs(1:npw, :) = S_evc(1:npw, :) &
                          - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(1:npw, :)
        IF (noncolin) THEN
          b_rhs(npwx + 1:npwx + npw, :) = S_evc(npwx + 1:npwx + npw, :) &
                                          - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(npwx + 1:npwx + npw, :)
        END IF
      ELSE
        b_rhs(1:npw, :) = e_curr_evc(1:npw, :, idx_ks) &
                          - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(1:npw, :)
        IF (noncolin) THEN
          b_rhs(npwx + 1:npwx + npw, :) = e_curr_evc(npwx + 1:npwx + npw, :, idx_ks) &
                                          - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(npwx + 1:npwx + npw, :)
        END IF
      END IF
      ! solve linear system Ax=b
      CALL i_solver(idx_ham, b_rhs(:, :), e_next_evc(:, :, idx_ks), &
                    l_sum, thr_sum)
    END DO

    ! ... finalize Hamiltonian
    CALL deallocate_bec_type(becp)
    l_sum = l_sum/DBLE(nbnd)/DBLE(nks)
    thr_sum = thr_sum/DBLE(nbnd)/DBLE(nks)
    WRITE (stdout, '(10x," m, l_sum, thr: ",I4,2E14.5)') idx_ham, l_sum, thr_sum

    ! ... finalize wavefunctions and charge density
    CALL i_normalize(e_next_evc(:, :, :))
    e_old_rho_r = e_new_rho_r
    e_old_rho_g = e_new_rho_g
    CALL e_update_rho()

    ! ... check convergence
    CALL CN_check_convergence()
    IF (.NOT. biter) THEN
      WRITE (stdout, '(5x,"drho: ",E12.5)') drho
    END IF
  END DO
  !
CONTAINS
  SUBROUTINE CN_check_convergence()
    IF (l_sum > 10._DP) THEN
      RETURN
    ELSE IF (idx_ham > mmax) THEN
      biter = .FALSE.
      RETURN
    ELSE IF (idx_ham /= 1) THEN
      CALL calc_drho()
    END IF
  END SUBROUTINE CN_check_convergence
  !
  SUBROUTINE calc_drho()
    USE mp_global, ONLY: intra_bgrp_comm, me_bgrp
    USE cell_base, ONLY: omega
    USE e_scf, ONLY: e_charge
    USE i_var, ONLY: eps
    INTEGER:: iir, ispin, ix, iy, iz, iqq, jj
    INTEGER:: nr3_start, nr3_end
    REAL(DP):: drho_tmp(dfftp%nr1, dfftp%nr2, dfftp%nr3)
    REAL(DP):: rho_r_tmp(dfftp%nnr, nspin)
    !
    ! ... Difference of charge density
    IF (noncolin) THEN
      rho_r_tmp(:, 1) = e_old_rho_r(:, 1) - e_new_rho_r(:, 1)
    ELSE
      rho_r_tmp(:, :) = e_old_rho_r(:, :) - e_new_rho_r(:, :)
    END IF
    !
    ! Parallelize the calculation
    nr3_start = 1
    DO jj = 1, me_bgrp
      nr3_start = nr3_start + dfftp%nr3p(jj)
    END DO

    ! Map 3D to (x,y,z)
    drho_tmp = 0.0_DP
    DO iz = 1, dfftp%nr3p(me_bgrp + 1)
      DO iy = 1, dfftp%nr2
        DO ix = 1, dfftp%nr1
          iqq = (iz - 1)*(dfftp%nr1x*dfftp%nr2x) + (iy - 1)*dfftp%nr1 + ix
          IF (noncolin) THEN
            drho_tmp(ix, iy, iz + nr3_start - 1) = drho_tmp(ix, iy, iz + nr3_start - 1) + rho_r_tmp(iqq, 1)
          ELSE
            drho_tmp(ix, iy, iz + nr3_start - 1) = drho_tmp(ix, iy, iz + nr3_start - 1) + SUM(rho_r_tmp(iqq, 1:nspin))
          END IF
        END DO
      END DO
    END DO
    CALL mp_sum(drho_tmp, intra_bgrp_comm)

    ! Total difference of charge density
    drho = SUM(ABS(drho_tmp))

    ! Normalize the charge density difference in each electron
    drho = drho/(dfftp%nr1*dfftp%nr2*dfftp%nr3)*omega
    drho = ABS(drho)/e_charge

    ! Check convergence
    IF (eps > drho) THEN
      biter = .FALSE.
    END IF

  END SUBROUTINE calc_drho
END SUBROUTINE i_propagator_CN
