MODULE i_utils
  IMPLICIT NONE
  PUBLIC
CONTAINS
  SUBROUTINE capitalize(in_char)
    USE upf_utils, ONLY: capital
    CHARACTER(LEN=*), INTENT(INOUT) :: in_char
    INTEGER :: idx
    ! Convert the input string to uppercase
    DO idx = 1, LEN_TRIM(in_char)
      in_char(idx:idx) = capital(in_char(idx:idx))
    END DO
  END SUBROUTINE capitalize
END MODULE i_utils
