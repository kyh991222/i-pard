!> @brief Implicit Crank-Nicolson method. \
!! \f$ (1+i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^{n+1}_{m+1} = (1-i\frac{\Delta t}{2} H^{n+1/2}_m)\psi^n \f$ \
!! Use self-consistent method to compute \f$ H^{n+1/2}_m \f$ \
!! \f$ n \f$ is idx_time, \f$ m \f$ is idx_ham.
SUBROUTINE i_propagator_imCN()
  USE kinds, ONLY: DP
  USE io_global, ONLY: stdout
  USE wvfct, ONLY: npw, npwx, nbnd, iks => current_k
  USE klist, ONLY: nks, ngk, igk_k, xk
  USE uspp_init, ONLY: init_us_2
  USE uspp, ONLY: nkb, vkb
  USE becmod, ONLY: becp, allocate_bec_type, &
                    deallocate_bec_type
  !
  USE scf, ONLY: vrs
  USE lsda_mod, ONLY: lsda, current_spin, isk
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  USE i_var, ONLY: eps_drho
  USE e_scf, ONLY: e_update_vrs
  USE p_var, ONLY: dt_ry
  USE p_wvfct, ONLY: p_prev_evc, &
                     p_curr_evc, p_next_evc, &
                     p_old_rho, p_new_rho, &
                     p_curr_vrs, p_next_vrs
  USE i_propa, ONLY: idx_ham, mmax
  USE p_window, ONLY: window
  USE i_solver, ONLY: i_solve, l_sum, &
                      i_solver_init, i_solver_fin

  IMPLICIT NONE
  INTEGER::ibnd, ipw
  REAL(DP)::drho !< change in charge density
  !
  COMPLEX(DP)::H_evc(npwx*npol) ! H |evc>
  COMPLEX(DP)::S_evc(npwx*npol) ! S |evc>
  COMPLEX(DP)::b_rhs(npwx*npol, nbnd) ! right-hand side for linear system Ax=b
  !
  ! Linear extrapolation.
  p_next_evc = p_curr_evc + (p_curr_evc - p_prev_evc)
  CALL i_solver_init()
  CALL allocate_bec_type(nkb, nbnd, becp)
  !
  DO
    idx_ham = idx_ham + 1

    ! midpoint Hamiltonian
    vrs = 0.5_DP*(p_curr_vrs + p_next_vrs)
    DO iks = 1, nks
      npw = ngk(iks)
      IF (lsda) current_spin = isk(iks)

      CALL init_us_2(npw, igk_k(1, iks), xk(:, iks), vkb)
      CALL p_g2kin(vkb, -1.0_DP)

      ! compute b (right-hand side) for linear system Ax=b
      DO ibnd = 1, nbnd
        ! fixed wavefunction
        IF (window(ibnd, iks)) CYCLE
        !
        b_rhs(:, ibnd) = ZERO_DCMPLX
        CALL e_hs_1psi(p_curr_evc(:, ibnd, iks), H_evc, S_evc)
        DO ipw = 1, npw
          b_rhs(ipw, ibnd) = S_evc(ipw) &
                             - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(ipw)
          IF (noncolin) THEN
            b_rhs(npwx + ipw, ibnd) = S_evc(npwx + ipw) &
                                      - DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(npwx + ipw)
          END IF
        END DO
        ! solve linear system Ax=b
        CALL i_solve(b_rhs(:, ibnd), p_next_evc(:, ibnd, iks))
      END DO
    END DO

    ! ... finalize Hamiltonian
    CALL i_solver_fin()

    ! ... finalize wavefunctions and charge density
    CALL p_normalize()
    p_old_rho%of_r = p_new_rho%of_r
    p_old_rho%of_g = p_new_rho%of_g
    CALL e_update_vrs()

    ! ... check convergence
    IF (l_sum > 10._DP) THEN
      ! nothing
    ELSE IF (idx_ham > mmax) THEN
      CALL calc_drho()
      EXIT
    ELSE IF (idx_ham /= 1) THEN
      CALL calc_drho()
      IF (drho < eps_drho) THEN
        EXIT
      END IF
    END IF
  END DO

  WRITE (stdout, '(10x,"drho: ",E12.5)') drho
  CALL deallocate_bec_type(becp)
  !
CONTAINS
  SUBROUTINE calc_drho()
    USE mp, ONLY: mp_sum
    USE mp_global, ONLY: intra_bgrp_comm, me_bgrp
    USE fft_base, ONLY: dfftp
    USE cell_base, ONLY: omega
    USE e_scf, ONLY: e_charge
    INTEGER:: ix, iy, iz, iqq, jj
    INTEGER:: nr3_start
    REAL(DP):: drho_tmp(dfftp%nr1, dfftp%nr2, dfftp%nr3)
    REAL(DP):: rho_r_tmp(dfftp%nnr)
    !
    ! ... Difference of charge density
    rho_r_tmp(:) = p_old_rho%of_r(:, 1) - p_new_rho%of_r(:, 1)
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
          drho_tmp(ix, iy, iz + nr3_start - 1) = drho_tmp(ix, iy, iz + nr3_start - 1) + rho_r_tmp(iqq)
        END DO
      END DO
    END DO
    CALL mp_sum(drho_tmp, intra_bgrp_comm)

    ! Total difference of charge density
    drho = SUM(ABS(drho_tmp))

    ! Normalize the charge density difference in each electron
    drho = drho/(dfftp%nr1*dfftp%nr2*dfftp%nr3)*omega
    drho = ABS(drho)/e_charge

  END SUBROUTINE calc_drho
END SUBROUTINE i_propagator_imCN
