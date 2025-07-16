SUBROUTINE i_solver(idx_ham, iks, b_rhs, x_lhs, l_sum, thr_sum)
  USE constants, ONLY: DP
  USE wvfct, ONLY: npwx, nbnd
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  INTEGER, INTENT(IN)::idx_ham
  INTEGER, INTENT(IN)::iks
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol, nbnd)
  REAL(DP), INTENT(INOUT)::l_sum
  REAL(DP), INTENT(INOUT)::thr_sum
  !
  CALL start_clock("i_solver")

  CALL i_solve_cgs(idx_ham, iks, b_rhs, x_lhs, l_sum, thr_sum)

  CALL stop_clock("i_solver")
END SUBROUTINE i_solver
