MODULE i_solver
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  !... linear solver iter
  INTEGER::l_max = 300
  REAL(DP)::l_thr = 1.0E-14_DP
  !
  !... maximum over all solved linear systems
  INTEGER::max_l
  REAL(DP)::max_thr
CONTAINS
  SUBROUTINE i_solver_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(l_max, ionode_id, intra_image_comm)
    IF (l_max < 1) CALL errore('i_solver_bcast', 'l_max must be >= 1', l_max)
    CALL mp_bcast(l_thr, ionode_id, intra_image_comm)
    IF (l_thr <= 0.0_DP) CALL errore('i_solver_bcast', 'l_thr must be > 0', 1)
  END SUBROUTINE i_solver_bcast
  SUBROUTINE i_solver_setup()
    USE io_files, ONLY: stdout
    WRITE (stdout, '(5X,A)') "Linear Solver: CGS"
    WRITE (stdout, '(5X,A, I5)') "- l_max = ", l_max
    WRITE (stdout, '(5X,A,ES13.5E3)') "- l_thr = ", l_thr
  END SUBROUTINE i_solver_setup
  SUBROUTINE i_solver_header()
    USE io_files, ONLY: stdout
    WRITE (stdout, '(7X,A)') "max step, tol (linalg)"
  END SUBROUTINE i_solver_header
  SUBROUTINE i_solver_init()
    max_l = 0
    max_thr = 0.0_DP
  END SUBROUTINE i_solver_init
  SUBROUTINE i_solver_fin()
    USE mp, ONLY: mp_max
    USE mp_pools, ONLY: inter_pool_comm
    USE io_files, ONLY: stdout
    CALL mp_max(max_l, inter_pool_comm)
    CALL mp_max(max_thr, inter_pool_comm)
    WRITE (stdout, '(9X,I5,1X,ES14.6E3)') max_l, max_thr
  END SUBROUTINE i_solver_fin
  SUBROUTINE i_solve(b_rhs, x_lhs)
    USE constants, ONLY: DP
    USE wvfct, ONLY: npwx
    USE noncollin_module, ONLY: npol
    IMPLICIT NONE
    COMPLEX(DP), INTENT(IN)::b_rhs(npwx*npol)
    COMPLEX(DP), INTENT(INOUT)::x_lhs(npwx*npol)
    !
    CALL start_clock("i_solver")

    CALL i_solve_cgs(b_rhs, x_lhs)

    CALL stop_clock("i_solver")
  END SUBROUTINE i_solve
END MODULE i_solver
