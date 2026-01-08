!> Conjugate Gradient Squared method
!> for solving the linear system of equations
!> Ref) Sonneveld, Peter. (1989)
SUBROUTINE i_solve_cgs(b_rhs, x_lhs)
  USE constants, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npw, npwx
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX, ONE_DCMPLX
  USE p_var, ONLY: dt_ry
  USE i_propa, ONLY: idx_ham
  USE i_solver, ONLY: l_max, l_thr, max_l, max_thr
  !
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol)
  COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol) !< Guess of solution
  !
  INTEGER::ipw
  INTEGER::iter_l !< iteration index
  REAL(DP)::l_tol !< current norm of residual
  !
  COMPLEX(DP)::alpha    !< step size
  COMPLEX(DP)::sigma    !< denominator for alpha
  COMPLEX(DP)::beta     !< residual norm growth
  COMPLEX(DP)::rho_old  !< residual norm (old)
  COMPLEX(DP)::rho_new  !< residual norm (new)
  !
  COMPLEX(DP)::H_evc(npwx*npol) !< Hamiltonian applied wavefunction
  COMPLEX(DP)::S_evc(npwx*npol) !< S matrix applied wavefunction
  COMPLEX(DP)::r_evc(npwx*npol) !< current residual vector
  COMPLEX(DP)::z_evc(npwx*npol) !< initial residual vector (conjugated value)
  COMPLEX(DP)::d_evc(npwx*npol) !< direction vector (sum)
  COMPLEX(DP)::u_evc(npwx*npol) !< search direction 1
  COMPLEX(DP)::q_evc(npwx*npol) !< search direction 2
  COMPLEX(DP)::p_evc(npwx*npol) !< auxiliary vector
  COMPLEX(DP)::v_evc(npwx*npol) !< auxiliary vector
  COMPLEX(DP)::i_half_dt
  !
  i_half_dt = DCMPLX(0.0_DP, 0.5_DP*dt_ry)

  ! ... compute initial residual
  CALL e_hs_1psi(x_lhs, H_evc, S_evc)
  DO ipw = 1, npw
    r_evc(ipw) = b_rhs(ipw) - (S_evc(ipw) + i_half_dt*H_evc(ipw))
    z_evc(ipw) = CONJG(r_evc(ipw))
    IF (noncolin) THEN
      r_evc(npwx + ipw) = b_rhs(npwx + ipw) &
                          - (S_evc(npwx + ipw) &
                             + i_half_dt*H_evc(npwx + ipw))
      z_evc(npwx + ipw) = CONJG(r_evc(npwx + ipw))
    END IF
  END DO
  !
  ! ... initialization
  iter_l = 0
  rho_new = ONE_DCMPLX
  q_evc = ZERO_DCMPLX
  u_evc = ZERO_DCMPLX
  p_evc = ZERO_DCMPLX
  !
  DO ! WHILE (.TRUE.)
    iter_l = iter_l + 1
    ! ... rho = <r, z>
    rho_old = rho_new
    rho_new = ZERO_DCMPLX
    DO ipw = 1, npw
      rho_new = rho_new + r_evc(ipw)*z_evc(ipw)
      IF (noncolin) THEN
        rho_new = rho_new + r_evc(npwx + ipw)*z_evc(npwx + ipw)
      END IF
    END DO
    CALL mp_sum(rho_new, intra_bgrp_comm)

    ! ... beta = rho_new / rho_old
    IF (iter_l == 1) THEN
      beta = ONE_DCMPLX
    ELSE
      beta = rho_new/rho_old
    END IF

    DO ipw = 1, npw
      IF (iter_l == 1) THEN
        u_evc(ipw) = r_evc(ipw)
        p_evc(ipw) = u_evc(ipw)
        IF (noncolin) THEN
          u_evc(npwx + ipw) = r_evc(npwx + ipw)
          p_evc(npwx + ipw) = u_evc(npwx + ipw)
        END IF
      ELSE
        ! ... u = r + beta*q
        u_evc(ipw) = r_evc(ipw) + beta*q_evc(ipw)
        ! ... p_new = u + beta*(q+beta*p_old)
        p_evc(ipw) = u_evc(ipw) + beta &
                     *(q_evc(ipw) + beta*p_evc(ipw))
        IF (noncolin) THEN
          u_evc(npwx + ipw) = r_evc(npwx + ipw) &
                              + beta*q_evc(npwx + ipw)
          p_evc(npwx + ipw) = u_evc(npwx + ipw) + beta &
                              *(q_evc(npwx + ipw) + beta*p_evc(npwx + ipw))
        END IF
      END IF
    END DO

    ! ... v = Ap, A=(I+i dt/2 H)
    CALL e_hs_1psi(p_evc, H_evc, S_evc)

    ! ... sigma = <v, z>
    sigma = ZERO_DCMPLX
    DO ipw = 1, npw
      v_evc(ipw) = S_evc(ipw) + i_half_dt*H_evc(ipw)
      sigma = sigma + v_evc(ipw)*z_evc(ipw)
      IF (noncolin) THEN
        v_evc(npwx + ipw) = S_evc(npwx + ipw) &
                            + i_half_dt*H_evc(npwx + ipw)
        sigma = sigma + v_evc(npwx + ipw)*z_evc(npwx + ipw)
      END IF
    END DO
    CALL mp_sum(sigma, intra_bgrp_comm)
    ! ... alpha = rho / sigma
    alpha = rho_new/sigma

    DO ipw = 1, npw
      ! ... q = u - alpha*v
      q_evc(ipw) = u_evc(ipw) - alpha*v_evc(ipw)
      ! ... d = u + q
      d_evc(ipw) = u_evc(ipw) + q_evc(ipw)
      ! ... x = x + alpha*d
      x_lhs(ipw) = x_lhs(ipw) + alpha*d_evc(ipw)
      IF (noncolin) THEN
        q_evc(npwx + ipw) = u_evc(npwx + ipw) - alpha*v_evc(npwx + ipw)
        d_evc(npwx + ipw) = u_evc(npwx + ipw) + q_evc(npwx + ipw)
        x_lhs(npwx + ipw) = x_lhs(npwx + ipw) + alpha*d_evc(npwx + ipw)
      END IF
    END DO

    CALL e_hs_1psi(x_lhs, H_evc, S_evc)
    l_tol = 0.0_DP
    DO ipw = 1, npw
      ! ... r = b - Ax
      H_evc(ipw) = b_rhs(ipw) - (S_evc(ipw) + i_half_dt*H_evc(ipw))
      ! ... norm
      l_tol = l_tol + H_evc(ipw)*CONJG(H_evc(ipw))
      IF (noncolin) THEN
        H_evc(npwx + ipw) = b_rhs(npwx + ipw) &
                            - (S_evc(npwx + ipw) &
                               + i_half_dt*H_evc(npwx + ipw))
        l_tol = l_tol + H_evc(npwx + ipw)*CONJG(H_evc(npwx + ipw))
      END IF
    END DO
    CALL mp_sum(l_tol, intra_bgrp_comm)

    ! ... convergence check
    IF ((l_tol < l_thr) &
        .OR. (iter_l == l_max)) THEN
      max_l = MAX(max_l, iter_l)
      max_thr = MAX(max_thr, l_tol)
      EXIT
    END IF

    CALL e_hs_1psi(d_evc, H_evc, S_evc)
    DO ipw = 1, npw
      ! ... alpha*Ad
      H_evc(ipw) = S_evc(ipw) + i_half_dt*H_evc(ipw)
      ! ... r = r - alpha*Ad
      r_evc(ipw) = r_evc(ipw) - alpha*H_evc(ipw)
      IF (noncolin) THEN
        H_evc(npwx + ipw) = S_evc(npwx + ipw) &
                            + i_half_dt*H_evc(npwx + ipw)
        r_evc(npwx + ipw) = r_evc(npwx + ipw) &
                            - alpha*H_evc(npwx + ipw)
      END IF
    END DO
  END DO
END SUBROUTINE i_solve_cgs
