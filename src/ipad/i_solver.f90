SUBROUTINE i_solver(idx_ham, b_rhs, x_lhs)
  USE constants, ONLY: DP
  USE wvfct, ONLY: npwx, nbnd
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  INTEGER, INTENT(IN)::idx_ham
  COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT)::x_lhs(npwx*npol, nbnd)
  !
  CALL start_clock("i_solver")

  ! CALL i_solve_cgs(idx_ham, b_rhs, x_lhs)

  CALL stop_clock("i_solver")
END SUBROUTINE i_solver
