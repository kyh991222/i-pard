SUBROUTINE i_initialize()
  USE i_io, ONLY: i_io_open
  IMPLICIT NONE
  CALL i_read_input()
  !
  ! print QE & PW informations
  CALL e_init("IPARD")
  !
  CALL i_io_open()
END SUBROUTINE i_initialize
