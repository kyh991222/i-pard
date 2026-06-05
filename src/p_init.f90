SUBROUTINE p_initialize()
  USE control_flags, ONLY: lscf
  USE io_files, ONLY: stdout
  USE p_io, ONLY: p_io_open
  IMPLICIT NONE
  CALL p_read_input()
  !
  ! print QE & PW informations
  CALL e_init("IPARD")
  ! need to write charge density data file.
  lscf = .TRUE.
  !
  CALL p_setup()
  CALL p_io_open()
END SUBROUTINE p_initialize

!> @brief Read input data.
!! See Quantum Espresso files for more details.
! Modules/read_input.f90
SUBROUTINE p_read_input()
  USE io_files, ONLY: stdout
  USE e_io_input, ONLY: e_open_input, e_close_input, e_read_qe
  USE p_namelists, ONLY: p_read_namelists
  USE p_cards, ONLY: p_read_cards
  USE p_var, ONLY: nstart
  !
  USE control_flags, ONLY: noinv
  USE symm_base, ONLY: invsym, nosym
  IMPLICIT NONE
  !
  CALL e_open_input()

  WRITE (stdout, *)
  WRITE (stdout, *) '    Reading input data...'
  CALL p_read_namelists()
  CALL p_read_cards()
  CALL e_close_input()
  !
  CALL e_read_qe(nstart)
  ! set symmetry flags
  invsym = .FALSE.
  nosym = .TRUE.
  noinv = .TRUE.
END SUBROUTINE p_read_input
