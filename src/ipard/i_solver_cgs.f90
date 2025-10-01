!> Conjugate Gradient Squared method
!> for solving the linear system of equations
!> Ref) Sonneveld, Peter. (1989)
SUBROUTINE i_solve_cgs(idx_ham, iks, ibnd, b_rhs, x_lhs, l_sum, thr_sum)
  USE constants, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npw, npwx
  USE uspp, ONLY: okvan
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX, ONE_DCMPLX
  USE i_var, ONLY: dt_ry, lmax
  USE i_window, ONLY: window
  !
  IMPLICIT NONE
  INTEGER, INTENT(IN)::idx_ham !< index of Hamiltonian iteration
  INTEGER, INTENT(IN)::iks !< k-point index
  INTEGER, INTENT(IN)::ibnd !< band index
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol)
  COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol) !< Guess of solution
  REAL(DP), INTENT(INOUT)::l_sum
  REAL(DP), INTENT(INOUT)::thr_sum
  !
  INTEGER::ipw
  INTEGER::iter_n !< iteration index
  !
  REAL(DP)::norm_0 !< initial norm of residual
  REAL(DP)::norm_n !< current norm of residual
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
  ! fixed wavefunction
  IF (window(ibnd, iks)) RETURN
  i_half_dt = DCMPLX(0.0_DP, 0.5_DP*dt_ry)

  norm_0 = 0.0_DP
  DO ipw = 1, npw
    norm_0 = norm_0 + b_rhs(ipw)*CONJG(b_rhs(ipw))
    IF (noncolin) THEN
      norm_0 = norm_0 + b_rhs(npwx + ipw)*CONJG(b_rhs(npwx + ipw))
    END IF
  END DO
  CALL mp_sum(norm_0, intra_bgrp_comm)
  ! TODO: 필요?
  norm_0 = DSQRT(ABS(norm_0))*1.E-7_DP**2
  IF (idx_ham == 1) norm_0 = norm_0*1000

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
  iter_n = 0
  rho_new = ONE_DCMPLX
  q_evc = ZERO_DCMPLX
  u_evc = ZERO_DCMPLX
  p_evc = ZERO_DCMPLX
  !
  DO ! WHILE (.TRUE.)
    iter_n = iter_n + 1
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
    IF (iter_n == 1) THEN
      beta = ONE_DCMPLX
    ELSE
      beta = rho_new/rho_old
    END IF

    DO ipw = 1, npw
      IF (iter_n == 1) THEN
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

    ! ... v = Ap, A=(I-i dt/2 H)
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
    norm_n = 0.0_DP
    DO ipw = 1, npw
      ! ... r = b - Ax
      H_evc(ipw) = b_rhs(ipw) - (S_evc(ipw) + i_half_dt*H_evc(ipw))
      ! ... norm
      norm_n = norm_n + H_evc(ipw)*CONJG(H_evc(ipw))
      IF (noncolin) THEN
        H_evc(npwx + ipw) = b_rhs(npwx + ipw) &
                            - (S_evc(npwx + ipw) &
                               + i_half_dt*H_evc(npwx + ipw))
        norm_n = norm_n + H_evc(npwx + ipw)*CONJG(H_evc(npwx + ipw))
      END IF
    END DO
    CALL mp_sum(norm_n, intra_bgrp_comm)

    ! ... convergence check
    IF ((norm_n < norm_0) &
        .OR. (iter_n == lmax) &
        .OR. ((iter_n > 10) .AND. (norm_n < norm_0*1000))) THEN
      l_sum = l_sum + iter_n
      thr_sum = thr_sum + ABS(norm_n)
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
