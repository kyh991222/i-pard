MODULE p_io_param
  IMPLICIT NONE
  PUBLIC
  !
  INTEGER:: energy_step = -1
  INTEGER:: wfc_step = -1
  LOGICAL::lwrite_eigen = .FALSE.
  !
  ! ... IO units
  !> io unit for total energy
  INTEGER, PARAMETER::iunetot = 200
  CHARACTER(len=20)::file_etot = "Etot.txt"
  !> io unit for eigenvalues
  INTEGER, PARAMETER::iuneigen = 201
  CHARACTER(len=20)::file_eigen = "eigen.txt"
  !> io unit for energy sum
  INTEGER, PARAMETER::iunesum = 202
  CHARACTER(len=20)::file_esum = "Esum.txt"
  !> io unit for atomic position
  INTEGER, PARAMETER::iunpos = 203
  CHARACTER(len=20)::file_pos = "pos.txt"
  !> io unit for window
  INTEGER, PARAMETER::iunwin = 204
  !> io unit for current
  INTEGER, PARAMETER::iuncurrent = 205
  INTEGER, PARAMETER::iunEfield = 206
CONTAINS
  SUBROUTINE p_io_param_bcast(e_mpi_comm)
    USE mp, ONLY: mp_bcast
    USE io_global, ONLY: ionode_id
    INTEGER, INTENT(IN)::e_mpi_comm
    CALL mp_bcast(energy_step, ionode_id, e_mpi_comm)
    CALL mp_bcast(wfc_step, ionode_id, e_mpi_comm)
    CALL mp_bcast(lwrite_eigen, ionode_id, e_mpi_comm)
  END SUBROUTINE p_io_param_bcast
  !
  SUBROUTINE p_io_param_checkin()
    IF (energy_step <= 0) &
      CALL errore('p_control_checkin', 'energy_step must be positive', 1)
    IF (wfc_step <= 0) &
      CALL errore('p_control_checkin', 'wfc_step must be positive', 1)
  END SUBROUTINE p_io_param_checkin
END MODULE p_io_param
