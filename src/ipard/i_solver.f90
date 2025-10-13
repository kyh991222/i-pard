MODULE i_solver
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  REAL(DP)::l_sum
  REAL(DP)::thr_sum
CONTAINS
  SUBROUTINE i_solver_init()
    USE i_propa, ONLY: idx_ham
    idx_ham = 0
    l_sum = 0
    thr_sum = 0.0_DP
  END SUBROUTINE i_solver_init
  SUBROUTINE i_solver_fin()
    USE mp, ONLY: mp_sum
    USE mp_pools, ONLY: inter_pool_comm
    USE klist, ONLY: nkstot
    USE wvfct, ONLY: nbnd
    USE io_files, ONLY: stdout
    USE i_propa, ONLY: idx_ham
    CALL mp_sum(l_sum, inter_pool_comm)
    CALL mp_sum(thr_sum, inter_pool_comm)
    l_sum = l_sum/nbnd/nkstot
    thr_sum = thr_sum/nbnd/nkstot
    WRITE (stdout, '(10x,"m, l_sum, thr: ",I4,2E14.5)') idx_ham, l_sum, thr_sum
  END SUBROUTINE i_solver_fin
  SUBROUTINE i_solve(ibnd, b_rhs, x_lhs)
    USE constants, ONLY: DP
    USE wvfct, ONLY: npwx, iks => current_k
    USE noncollin_module, ONLY: npol
    USE i_window, ONLY: window
    IMPLICIT NONE
    INTEGER, INTENT(IN)::ibnd
    COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol)
    COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol)
    !
    ! fixed wavefunction
    IF (window(ibnd, iks)) RETURN
    CALL start_clock("i_solver")

    CALL i_solve_cgs(b_rhs, x_lhs)

    CALL stop_clock("i_solver")
  END SUBROUTINE i_solve
END MODULE i_solver
