SUBROUTINE i_initialize()
  USE i_io, ONLY: i_io_open
  IMPLICIT NONE
  CALL start_clock('i_initialize')
  !
  CALL i_read_input()
  !
  ! print QE & PW informations
  CALL summary()
  CALL memory_report()
  CALL print_ks_energies()
  !
  CALL i_io_open()
  CALL stop_clock('i_initialize')
END SUBROUTINE i_initialize
