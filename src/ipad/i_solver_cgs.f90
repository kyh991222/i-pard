SUBROUTINE i_solve_cgs(idx_ham, b_rhs, x_lhs)
  USE constants, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npw, npwx, nbnd
  USE noncollin_module, ONLY: npol, noncolin
  IMPLICIT NONE
  INTEGER, INTENT(IN)::idx_ham !< index of Hamiltonian iteration
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT)::x_lhs(npwx*npol, nbnd)
  INTEGER::ibnd, ipw, idt
  !
  REAL(DP)::norm_0(nbnd) !< norm of residual vector
  REAL(DP)::norm_l(nbnd) !< norm of residual vector
  !
  norm_0 = 0.0_DP
  DO ibnd = 1, nbnd
    norm_0(ibnd) = SUM(ABS(b_rhs(1:npw, ibnd)))
    IF (noncolin) THEN
      norm_0(ibnd) = norm_0(ibnd) &
                     + SUM(ABS(b_rhs(npwx + 1:npwx + npw, ibnd)))
    END IF
  END DO
  CALL mp_sum(norm_0, intra_bgrp_comm)
  !
END SUBROUTINE i_solve_cgs
