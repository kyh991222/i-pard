MODULE i_propa
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  INTEGER::idx_ham
  !< index of Hamiltonian iteration
  !< for implicit method
  CHARACTER(LEN=30)::propagator
  INTEGER::propagator_id = 1
  !... propagator iter
  INTEGER::m_max = 20
  REAL(DP)::m_thr = 1.0E-6_DP
CONTAINS
  SUBROUTINE i_propa_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(propagator, ionode_id, intra_image_comm)
    CALL mp_bcast(m_max, ionode_id, intra_image_comm)
    IF (m_max < 1) CALL errore('i_propa_bcast', 'm_max must be >= 1', m_max)
    CALL mp_bcast(m_thr, ionode_id, intra_image_comm)
    IF (m_thr <= 0.0_DP) CALL errore('i_propa_bcast', 'm_thr must be > 0', 1)
  END SUBROUTINE i_propa_bcast
  ! ================================================== !
  SUBROUTINE i_propa_setup()
    USE io_global, ONLY: stdout
    USE i_utils, ONLY: capitalize
    USE p_io_param, ONLY: wfc_step
    USE p_var, ONLY: nmax
    USE e_motion, ONLY: lmotion
    USE i_solver, ONLY: i_solver_setup
    LOGICAL::use_solver
    use_solver = .FALSE.
    !
    CALL capitalize(propagator)
    SELECT CASE (TRIM(propagator))
    CASE ('READ', 'READ-ONLY')
      propagator_id = -1
      WRITE (stdout, '(5X,A)') 'Propagator: No propagation (wfc read from file)'
      !
      wfc_step = nmax + 1 !< no save wfc
      IF (lmotion) THEN
        CALL errore('i_read_only_setup', &
                    'read-only with ionic motion is not implemented.', 1)
      END IF
    CASE ('LINEARIZED CRANK-NICOLSON', 'LINEARIZED CN', 'LCN')
      propagator_id = 0
      use_solver = .TRUE.
      WRITE (stdout, '(5X,A)') 'Propagator: Linearized Crank-Nicolson'
    CASE ('IMPLICIT CN', 'IMCN')
      propagator_id = 1
      use_solver = .TRUE.
      WRITE (stdout, '(5X,A)') 'Propagator: Implicit Crank-Nicolson'
    CASE ('RUNGE-KUTTA4', 'RK4')
      propagator_id = 2
      WRITE (stdout, '(5X,A)') 'Propagator: Explicit Runge-Kutta (4th)'
    CASE DEFAULT
      CALL errore('i_iosys', 'Unsupported propagator: '//TRIM(propagator), 1)
    END SELECT
    !
    WRITE (stdout, '(5X,A, I5)') "- m_max = ", m_max
    WRITE (stdout, '(5X,A,ES13.5E3)') "- m_thr = ", m_thr
    !
    IF (use_solver) THEN
      CALL i_solver_setup()
    END IF
  END SUBROUTINE i_propa_setup
  ! ================================================== !
  SUBROUTINE i_propagation()
    IMPLICIT NONE
    CALL start_clock("i_propagation")

    SELECT CASE (propagator_id)
    CASE (0)
      CALL i_propagator_LCN()
    CASE (1)
      CALL i_propagator_imCN()
    CASE (2)
      CALL i_propagator_RK4()
    END SELECT

    CALL stop_clock("i_propagation")
  END SUBROUTINE i_propagation
END MODULE i_propa
