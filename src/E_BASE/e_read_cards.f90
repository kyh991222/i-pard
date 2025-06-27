!> Ref. Modules/read_cards.f90
!> Need to totally copy.
!> Because we will use custom cards.
SUBROUTINE e_read_cards()
  USE kinds, ONLY: DP
  USE parser, ONLY: parse_unit, read_line, field_count
  USE io_global, ONLY: qestdin
  USE i_utils, ONLY: capitalize
  USE read_cards_module
  IMPLICIT NONE
  CHARACTER(len=256)::line
  CHARACTER(len=80)::card
  INTEGER::ios
  LOGICAL::tend
  !
  parse_unit = qestdin
  DO
    CALL read_line(line, end_of_file=tend)
    IF (tend) EXIT
    IF (empty_line()) CYCLE
    CALL capitalize(line)
    !
    READ (line, *, iostat=ios) card
    IF (ios /= 0) card = ''
    !
    SELECT CASE (TRIM(card))
    CASE ('ATOMIC_VELOCITIES')
      CALL e_read_velocities()
    END SELECT
  END DO
CONTAINS
  FUNCTION empty_line()
    !> Check if the line is empty
    !> or comment, slash, "END"
    LOGICAL::empty_line
    empty_line = .FALSE.
    IF (line == ' ' .OR. line(1:1) == '#' .OR. &
        line == '/' .OR. line(1:1) == '!' .OR. &
        line == 'END') empty_line = .TRUE.
  END FUNCTION empty_line
  !
  SUBROUTINE e_read_velocities()
    USE input_parameters, ONLY: rd_vel, tionvel
    USE ions_base, ONLY: nat
    INTEGER::nfield, idx
    INTEGER::iat, ipol
    REAL(DP)::vel_tmp(3)
    !
    IF (tionvel) THEN
      CALL errore(' card_ion_velocities ', ' two occurrences', 2)
    END IF
    rd_vel = 0
    !
    DO idx = 1, nat
      CALL read_line(line)
      IF (empty_line()) EXIT
      CALL field_count(nfield, line)
      !
      IF (nfield == 4) THEN !> iat, vel_x, vel_y, vel_z
        READ (line, *) iat, vel_tmp(1:3)
        rd_vel(:, iat) = vel_tmp(:)
      ELSE IF (nfield == 3) THEN !> iat, ipol, vel_cpol
        READ (line, *) iat, ipol, vel_tmp(1)
        rd_vel(ipol, iat) = vel_tmp(1)
      ELSE
        CALL errore(' e_read_velocities ', &
        & ' wrong entries in ATOMIC_VELOCITIES ', idx)
      END IF
    END DO
    !
    tionvel = .TRUE.
  END SUBROUTINE e_read_velocities
END SUBROUTINE e_read_cards
