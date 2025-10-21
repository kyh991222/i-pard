MODULE i_io_param
  IMPLICIT NONE
  PUBLIC
  !
  INTEGER:: energy_step
  INTEGER:: wfc_step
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
END MODULE i_io_param
