!> Conjugate Gradient Squared method
!> for solving the linear system of equations
!> Ref) Sonneveld, Peter. (1989)
SUBROUTINE i_solve_cgs(idx_ham, iks, b_rhs, x_lhs, l_sum, thr_sum)
  USE constants, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npw, npwx, nbnd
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
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol, nbnd) !< Guess of solution
  REAL(DP), INTENT(INOUT)::l_sum
  REAL(DP), INTENT(INOUT)::thr_sum
  !
  INTEGER::ibnd
  LOGICAL::biter  !< flag for iterative
  INTEGER::iter_n !< iteration index
  !
  REAL(DP)::norm_0(nbnd)!< initial norm of residual
  REAL(DP)::norm_n      !< current norm of residual
  !
  COMPLEX(DP)::alpha    !< step size
  COMPLEX(DP)::sigma    !< denominator for alpha
  COMPLEX(DP)::beta     !< residual norm growth
  COMPLEX(DP)::rho_old  !< residual norm (old)
  COMPLEX(DP)::rho_new  !< residual norm (new)
  !
  COMPLEX(DP)::H_evc(npwx*npol) !< Hamiltonian applied wavefunction
  COMPLEX(DP)::S_evc(npwx*npol) !< S matrix applied wavefunction
  COMPLEX(DP)::r_evc(npwx*npol) !< current residual
  COMPLEX(DP)::z_evc(npwx*npol) !< initial residual
  COMPLEX(DP)::d_evc(npwx*npol) !< direction vector (sum)
  COMPLEX(DP)::u_evc(npwx*npol) !< search direction 1
  COMPLEX(DP)::q_evc(npwx*npol) !< search direction 2
  COMPLEX(DP)::p_evc(npwx*npol) !< auxiliary vector
  COMPLEX(DP)::v_evc(npwx*npol) !< auxiliary vector
  !
  norm_0(:) = 0.0_DP
  DO ibnd = 1, nbnd
    norm_0(ibnd) = SUM(b_rhs(1:npw, ibnd)*CONJG(b_rhs(1:npw, ibnd)))
    IF (noncolin) THEN
      norm_0(ibnd) = norm_0(ibnd) &
                     + SUM(b_rhs(npwx + 1:npwx + npw, ibnd) &
                           *CONJG(b_rhs(npwx + 1:npwx + npw, ibnd)))
    END IF
  END DO
  CALL mp_sum(norm_0, intra_bgrp_comm)
  ! TODO: 필요?
  norm_0 = DSQRT(ABS(norm_0))*1.E-7_DP**2
  IF (idx_ham == 1) norm_0 = norm_0*1000
  !
  DO ibnd = 1, nbnd
    IF (window(ibnd, iks)) CYCLE
    ! ... compute initial residual
    H_evc(1:npwx*npol) = ZERO_DCMPLX
    r_evc(:) = ZERO_DCMPLX
    CALL e_h_psi(1, x_lhs(1:npwx*npol, ibnd), H_evc(1:npwx*npol))
    IF (okvan) THEN
      S_evc = ZERO_DCMPLX
      CALL s_psi(npwx, npw, 1, x_lhs(1:npwx*npol, ibnd), S_evc(1:npwx*npol))
      r_evc = b_rhs(:, ibnd) - (S_evc + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc)
    ELSE
      r_evc = b_rhs(:, ibnd) - (x_lhs(:, ibnd) + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc)
    END IF
    !
    d_evc(:) = ZERO_DCMPLX
    z_evc(:) = r_evc(:)
    d_evc(1:npw) = r_evc(1:npw)
    z_evc(1:npw) = r_evc(1:npw)
    IF (noncolin) THEN
      d_evc(npwx + 1:npwx + npw) = r_evc(npwx + 1:npwx + npw)
      z_evc(npwx + 1:npwx + npw) = r_evc(npwx + 1:npwx + npw)
    END IF
    ! ... initialization
    biter = .TRUE.
    iter_n = 0
    alpha = ONE_DCMPLX
    rho_new = ONE_DCMPLX
    q_evc(:) = ZERO_DCMPLX
    u_evc(:) = ZERO_DCMPLX
    p_evc(:) = ZERO_DCMPLX
    !
    DO WHILE (biter)
      iter_n = iter_n + 1
      rho_old = rho_new
      ! ... rho = <r, z>
      rho_new = SUM(r_evc(1:npw)*CONJG(z_evc(1:npw)))
      IF (noncolin) THEN
        rho_new = rho_new &
                  + SUM(r_evc(npwx + 1:npwx + npw) &
                        *CONJG(z_evc(npwx + 1:npwx + npw)))
      END IF
      CALL mp_sum(rho_new, intra_bgrp_comm)

      IF (iter_n == 1) THEN
        beta = ONE_DCMPLX
        u_evc(1:npw) = r_evc(1:npw)
        IF (noncolin) THEN
          u_evc(npwx + 1:npwx + npw) = r_evc(npwx + 1:npwx + npw)
        END IF

        p_evc(1:npw) = u_evc(1:npw)
        IF (noncolin) THEN
          p_evc(npwx + 1:npwx + npw) = u_evc(npwx + 1:npwx + npw)
        END IF
      ELSE
        ! ... beta = rho_new / rho_old
        beta = rho_new/rho_old
        ! ... u = r + beta*q
        u_evc(1:npw) = r_evc(1:npw) + beta*q_evc(1:npw)
        IF (noncolin) THEN
          u_evc(npwx + 1:npwx + npw) = r_evc(npwx + 1:npwx + npw) &
                                       + beta*q_evc(npwx + 1:npwx + npw)
        END IF
        ! ... p_new = u + beta*(q+beta*p_old)
        p_evc(1:npw) = u_evc(1:npw) + beta &
                       *(q_evc(1:npw) + beta*p_evc(1:npw))
        IF (noncolin) THEN
          p_evc(npwx + 1:npwx + npw) = u_evc(npwx + 1:npwx + npw) + beta &
                                       *(q_evc(npwx + 1:npwx + npw) + beta*p_evc(npwx + 1:npwx + npw))
        END IF
      END IF

      ! ... v = Ap, A=(I-i dt/2 H)
      H_evc = ZERO_DCMPLX
      CALL e_h_psi(1, p_evc(1:npwx*npol), H_evc(1:npwx*npol))
      IF (okvan) THEN
        S_evc = ZERO_DCMPLX
        CALL s_psi(npwx, npw, 1, p_evc(1:npwx*npol), S_evc(1:npwx*npol))
        v_evc = S_evc + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc
      ELSE
        v_evc = p_evc + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc
      END IF

      ! ... sigma = <v, z>
      sigma = SUM(v_evc(1:npw)*CONJG(z_evc(1:npw)))
      IF (noncolin) THEN
        sigma = sigma &
                + SUM(v_evc(npwx + 1:npwx + npw) &
                      *CONJG(z_evc(npwx + 1:npwx + npw)))
      END IF
      CALL mp_sum(sigma, intra_bgrp_comm)
      ! ... alpha = rho / sigma
      alpha = rho_new/sigma

      ! ... q = u - alpha*v
      q_evc(1:npw) = u_evc(1:npw) - alpha*v_evc(1:npw)
      IF (noncolin) THEN
        q_evc(npwx + 1:npwx + npw) = u_evc(npwx + 1:npwx + npw) &
                                     - alpha*v_evc(npwx + 1:npwx + npw)
      END IF

      ! ... d = u + q
      d_evc = ZERO_DCMPLX
      d_evc(1:npw) = u_evc(1:npw) + q_evc(1:npw)
      IF (noncolin) THEN
        d_evc(npwx + 1:npwx + npw) = u_evc(npwx + 1:npwx + npw) &
                                     + q_evc(npwx + 1:npwx + npw)
      END IF

      ! ... x = x + alpha*d
      x_lhs(1:npw, ibnd) = x_lhs(1:npw, ibnd) + alpha*d_evc(1:npw)
      IF (noncolin) THEN
        x_lhs(npwx + 1:npwx + npw, ibnd) = x_lhs(npwx + 1:npwx + npw, ibnd) &
                                           + alpha*d_evc(npwx + 1:npwx + npw)
      END IF

      ! ... r = b - Ax
      H_evc = ZERO_DCMPLX
      CALL e_h_psi(1, x_lhs(1:npwx*npol, ibnd), H_evc(1:npwx*npol))
      IF (okvan) THEN
        S_evc = ZERO_DCMPLX
        CALL s_psi(npwx, npw, 1, x_lhs(1:npwx*npol, ibnd), S_evc(1:npwx*npol))
        H_evc(:) = b_rhs(:, ibnd) - (S_evc(:) + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(:))
      ELSE
        H_evc(:) = b_rhs(:, ibnd) - (x_lhs(:, ibnd) + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(:))
      END IF
      ! ... norm
      norm_n = SUM(H_evc(1:npw)*CONJG(H_evc(1:npw)))
      IF (noncolin) THEN
        norm_n = norm_n &
                 + SUM(H_evc(npwx + 1:npwx + npw) &
                       *CONJG(H_evc(npwx + 1:npwx + npw)))
      END IF
      CALL mp_sum(norm_n, intra_bgrp_comm)
      ! ... convergence check
      IF ((norm_n < norm_0(ibnd)) &
          .OR. (iter_n == lmax) &
          .OR. ((iter_n > 10) .AND. (norm_n < norm_0(ibnd)*1000))) THEN
        l_sum = l_sum + iter_n
        thr_sum = thr_sum + ABS(norm_n)

        biter = .FALSE.
      END IF

      ! ... r = r - alpha*Ad
      H_evc(:) = ZERO_DCMPLX
      CALL e_h_psi(1, d_evc(1:npwx*npol), H_evc(1:npwx*npol))

      IF (okvan) THEN
        S_evc = ZERO_DCMPLX
        CALL s_psi(npwx, npw, 1, d_evc(1:npwx*npol), S_evc(1:npwx*npol))
        H_evc(:) = S_evc + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(:)
      ELSE
        H_evc(:) = d_evc + DCMPLX(0.0_DP, dt_ry*0.5_DP)*H_evc(:)
      END IF

      r_evc(1:npw) = r_evc(1:npw) - alpha*H_evc(1:npw)
      IF (noncolin) THEN
        r_evc(npwx + 1:npwx + npw) = r_evc(npwx + 1:npwx + npw) &
                                     - alpha*H_evc(npwx + 1:npwx + npw)
      END IF
    END DO
  END DO
END SUBROUTINE i_solve_cgs
