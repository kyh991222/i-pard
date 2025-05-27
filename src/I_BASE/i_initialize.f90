SUBROUTINE i_environment(code, authors)
  USE mp_global, ONLY: mp_startup
  USE environment, ONLY: environment_start
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code, authors
  !
  CALL mp_startup()
  CALL environment_start(code)
  WRITE (stdout, *) "    Real-Time Time-Dependent Density Functional Theory code"
  WRITE (stdout, *) "        generates by ", authors
  WRITE (stdout, *)
END SUBROUTINE i_environment
!
SUBROUTINE i_initialize()
  USE check_stop, ONLY: check_stop_init
  USE i_input, ONLY: i_read_input
  USE i_io, ONLY: i_io_open
  IMPLICIT NONE
  CALL start_clock('i_initialize')
  !
  CALL i_read_input()
  CALL i_io_open()
  !
  CALL check_stop_init()
  CALL setup()
  ! print QE & PW informations
  CALL summary()
  CALL memory_report()
  CALL print_ks_energies()
  !
  CALL stop_clock('i_initialize')
END SUBROUTINE i_initialize
