!> @brief TODO
SUBROUTINE i_check_if_stop()
  IMPLICIT NONE
END SUBROUTINE i_check_if_stop
!
SUBROUTINE i_print_clock(label)
  ! ref) qe/UtilXlib/clocks_handler.f90
  USE mytime, ONLY: nclock, clock_label, &
                    walltime, f_wall, t0wall
  !
  CHARACTER(LEN=*), INTENT(IN)::label
  INTEGER::n
  CHARACTER(LEN=12) label_
  !
  label_ = TRIM(label)
  DO n = 1, nclock
    IF (clock_label(n) == label) THEN
      WRITE (stdout, 1000) label, walltime(n) + f_wall() - t0wall(n)
      RETURN
    END IF
  END DO
1000 FORMAT(5X, A, F10.2, "secs")
END SUBROUTINE i_print_clock
