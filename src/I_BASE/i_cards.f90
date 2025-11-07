!> Ref. Modules/read_cards.f90
!> Need to totally copy.
!> Because we will use custom cards.
MODULE i_cards
  USE kinds, ONLY: DP
  USE parser, ONLY: read_line, field_count
  IMPLICIT NONE
  PRIVATE
  LOGICAL::tend
  CHARACTER(len=256)::line
  CHARACTER(len=80)::card
  PUBLIC::i_read_cards

  !... ATOMIC_VELOCITIES
  LOGICAL, PUBLIC::tionvel = .FALSE.
  REAL(DP), PUBLIC::rd_vel(3, 1000)
CONTAINS
  SUBROUTINE i_read_cards()
    USE kinds, ONLY: DP
    USE parser, ONLY: parse_unit
    USE io_global, ONLY: qestdin
    USE i_utils, ONLY: capitalize, is_empty_line
    USE read_cards_module
    INTEGER::ios
    !
    parse_unit = qestdin
    DO
      CALL read_line(line, end_of_file=tend)
      IF (tend) EXIT
      IF (is_empty_line(line)) CYCLE
      CALL capitalize(line)
      !
      READ (line, *, iostat=ios) card
      IF (ios /= 0) card = ''
      !
      SELECT CASE (TRIM(card))
      CASE ('ATOMIC_VELOCITIES')
        CALL i_read_velocities()
      END SELECT
    END DO
  END SUBROUTINE i_read_cards
  !

  SUBROUTINE i_post_read_cards(card_name)
    USE io_files, ONLY: stdout
    CHARACTER(LEN=*), INTENT(IN) :: card_name
    WRITE (stdout, *) '    Read Card: ', TRIM(card_name)
  END SUBROUTINE i_post_read_cards
  !
  SUBROUTINE i_read_velocities()
    USE i_utils, ONLY: is_empty_line
    INTEGER::nfield, idx
    INTEGER::iat, ipol
    REAL(DP)::vel_tmp(3)
    !
    IF (tionvel) THEN
      CALL errore(' card_ion_velocities ', ' two occurrences', 2)
    END IF
    idx = 0
    rd_vel = 0
    !
    DO
      CALL read_line(line, end_of_file=tend)
      IF (tend) EXIT
      IF (is_empty_line(line)) EXIT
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
        & ' wrong entries in ATOMIC_VELOCITIES: '//line, 1)
      END IF
    END DO
    !
    tionvel = .TRUE.
    CALL i_post_read_cards('ATOMIC_VELOCITIES')
  END SUBROUTINE i_read_velocities
END MODULE i_cards
