SUBROUTINE i_initialize(code, authors)
  USE mp_global, ONLY: mp_startup
  USE environment, ONLY: environment_start
  USE io_global, ONLY: stdout
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: code, authors
  CALL mp_startup()
  CALL environment_start(code)
  WRITE (stdout, *) "    Real-Time Time-Dependent Density Functional Theory code"
  WRITE (stdout, *) "        generates by ", authors
  WRITE (stdout, *)
END SUBROUTINE i_initialize
