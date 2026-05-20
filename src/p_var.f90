MODULE p_var
  USE kinds, ONLY: DP
  IMPLICIT NONE
  SAVE
  PUBLIC
  !... time steps
  REAL(DP)::dt = -1.0_DP !< time step in fs
  REAL(DP)::dt_ry !< time step in Ry
  REAL(DP)::curtime !< current idx_ham time in fs

  INTEGER::idx_time = 0 !< idx of time step
  INTEGER::nmax = -1!< maximum idx of time steps
  INTEGER::nstart = 0 !< starting idx of time steps
CONTAINS
  SUBROUTINE p_var_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    USE i_const, ONLY: FS_RY
    INTEGER, INTENT(IN)::e_mpi_comm
    CALL mp_bcast(dt, ionode_id, e_mpi_comm)
    CALL mp_bcast(nmax, ionode_id, e_mpi_comm)
    CALL mp_bcast(nstart, ionode_id, e_mpi_comm)
    dt_ry = dt*FS_RY
    idx_time = nstart
  END SUBROUTINE p_var_bcast
  !
  SUBROUTINE p_var_checkin()
    USE kinds, ONLY: DP
    IF (dt <= 0.0_DP) &
      CALL errore('p_control_checkin', 'dt must be positive', 1)
    IF (nmax < 0) &
      CALL errore('p_control_checkin', "nstep can't be negative", 1)
    IF (nstart < 0) THEN
      CALL errore('p_control_checkin', 'nstart must be non-negative', 1)
    ELSE IF (nstart > nmax) THEN
      CALL errore('p_control_checkin', "nstart can't be greater than nstep", 1)
    END IF
  END SUBROUTINE p_var_checkin
END MODULE p_var
