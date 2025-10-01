SUBROUTINE i_solver(idx_ham, iks, ibnd, b_rhs, x_lhs, l_sum, thr_sum)
  USE constants, ONLY: DP
  USE wvfct, ONLY: npwx
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  INTEGER, INTENT(IN)::idx_ham
  INTEGER, INTENT(IN)::iks
  INTEGER, INTENT(IN)::ibnd
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol)
  COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol)
  REAL(DP), INTENT(INOUT)::l_sum
  REAL(DP), INTENT(INOUT)::thr_sum
  !
  CALL start_clock("i_solver")

  CALL i_solve_cgs(idx_ham, iks, ibnd, b_rhs, x_lhs, l_sum, thr_sum)

  CALL stop_clock("i_solver")
END SUBROUTINE i_solver
