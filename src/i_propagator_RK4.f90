!> @brief Explicit Runge-Kutta method 4th order.
SUBROUTINE i_propagator_RK4()
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npw, npwx, nbnd, iks => current_k
  USE klist, ONLY: nks, ngk, igk_k, xk
  USE uspp_init, ONLY: init_us_2
  USE uspp, ONLY: nkb, vkb
  USE becmod, ONLY: becp, allocate_bec_type, &
                    deallocate_bec_type
  !
  USE lsda_mod, ONLY: lsda, current_spin, isk
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX, zi
  USE e_scf, ONLY: e_update_vrs
  USE p_var, ONLY: dt_ry
  USE e_wave, ONLY: e_curr_evc, e_next_evc, &
                    e_old_rho, &
                    e_new_rho
  USE p_window, ONLY: window
  USE i_solver, ONLY: i_solve, i_solver_init, i_solver_fin
  IMPLICIT NONE
  INTEGER::ibnd, ipw
  COMPLEX(DP)::tmp_evc(npwx*npol)
  COMPLEX(DP)::k_RK(npwx*npol) !< slope using previous k_RK
  COMPLEX(DP)::H_evc(npwx*npol)
  COMPLEX(DP)::S_evc(npwx*npol)
  !
  ! Simple start
  CALL allocate_bec_type(nkb, nbnd, becp)
  !
  DO iks = 1, nks
    npw = ngk(iks)
    IF (lsda) current_spin = isk(iks)

    CALL init_us_2(npw, igk_k(1, iks), xk(:, iks), vkb)
    CALL p_g2kin(vkb, -1.0_DP)

    DO ibnd = 1, nbnd
      ! fixed wavefunction
      IF (window(ibnd, iks)) CYCLE
      !
      !... Stage 1
      CALL e_hs_1psi(e_curr_evc(:, ibnd, iks), H_evc, S_evc)
      DO ipw = 1, npw
        k_RK(ipw) = -zi*H_evc(ipw)
        e_next_evc(ipw, ibnd, iks) = e_curr_evc(ipw, ibnd, iks) + (dt_ry/6)*k_RK(ipw)
        tmp_evc(ipw) = e_curr_evc(ipw, ibnd, iks) &
                       + (dt_ry/2)*k_RK(ipw)

        IF (noncolin) THEN
          k_RK(ipw + npwx) = -zi*H_evc(ipw + npwx)
          e_next_evc(ipw + npwx, ibnd, iks) = e_next_evc(ipw + npwx, ibnd, iks) &
                                              + (dt_ry/6)*k_RK(ipw + npwx)
          tmp_evc(ipw + npwx) = e_curr_evc(ipw + npwx, ibnd, iks) &
                                + (dt_ry/2)*k_RK(ipw + npwx)

        END IF
      END DO
      !... Stage 2
      ! CALL p_g2kin(iks, vkb, -0.5_DP)
      CALL e_hs_1psi(tmp_evc, H_evc, S_evc)
      DO ipw = 1, npw
        k_RK(ipw) = -zi*H_evc(ipw)
        e_next_evc(ipw, ibnd, iks) = e_next_evc(ipw, ibnd, iks) + (dt_ry/3)*k_RK(ipw)
        tmp_evc(ipw) = e_curr_evc(ipw, ibnd, iks) &
                       + (dt_ry/2)*k_RK(ipw)

        IF (noncolin) THEN
          k_RK(ipw + npwx) = -zi*H_evc(ipw + npwx)
          e_next_evc(ipw + npwx, ibnd, iks) = e_next_evc(ipw + npwx, ibnd, iks) &
                                              + (dt_ry/3)*k_RK(ipw + npwx)
          tmp_evc(ipw + npwx) = e_curr_evc(ipw + npwx, ibnd, iks) &
                                + (dt_ry/2)*k_RK(ipw + npwx)
        END IF
      END DO
      !... Stage 3
      ! CALL p_g2kin(iks, vkb, -0.5_DP)
      CALL e_hs_1psi(tmp_evc, H_evc, S_evc)
      DO ipw = 1, npw
        k_RK(ipw) = -zi*H_evc(ipw)
        e_next_evc(ipw, ibnd, iks) = e_next_evc(ipw, ibnd, iks) + (dt_ry/3)*k_RK(ipw)
        tmp_evc(ipw) = e_curr_evc(ipw, ibnd, iks) &
                       + dt_ry*k_RK(ipw)

        IF (noncolin) THEN
          k_RK(ipw + npwx) = -zi*H_evc(ipw + npwx)
          e_next_evc(ipw + npwx, ibnd, iks) = e_next_evc(ipw + npwx, ibnd, iks) &
                                              + (dt_ry/3)*k_RK(ipw + npwx)
          tmp_evc(ipw + npwx) = e_curr_evc(ipw + npwx, ibnd, iks) &
                                + dt_ry*k_RK(ipw + npwx)
        END IF
      END DO
      !... Stage 4
      ! CALL p_g2kin(iks, vkb, 0.0_DP)
      CALL e_hs_1psi(tmp_evc, H_evc, S_evc)
      DO ipw = 1, npw
        k_RK(ipw) = -zi*H_evc(ipw)
        e_next_evc(ipw, ibnd, iks) = e_next_evc(ipw, ibnd, iks) + (dt_ry/6)*k_RK(ipw)

        IF (noncolin) THEN
          k_RK(ipw + npwx) = -zi*H_evc(ipw + npwx)
          e_next_evc(ipw + npwx, ibnd, iks) = e_next_evc(ipw + npwx, ibnd, iks) &
                                              + (dt_ry/6)*k_RK(ipw + npwx)
        END IF
      END DO
    END DO
  END DO
  ! ... finalize wavefunctions and charge density
  CALL p_normalize(e_next_evc(:, :, :))
  e_old_rho%of_r = e_new_rho%of_r
  e_old_rho%of_g = e_new_rho%of_g
  !... TODO: code changes not coresponding to move to imeow.
  CALL e_update_vrs()
  ! TODO: code changes not coresponding to move to imeow. ...!

  CALL deallocate_bec_type(becp)
END SUBROUTINE i_propagator_RK4
