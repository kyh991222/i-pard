!> Ref. Modules/read_cards.f90
!> Need to totally copy.
!> Because we will use custom cards.
MODULE p_cards
  USE kinds, ONLY: DP
  USE parser, ONLY: read_line, field_count
  IMPLICIT NONE
  PRIVATE
  LOGICAL::tend
  CHARACTER(len=256)::line
  CHARACTER(len=80)::card
  PUBLIC::p_read_cards
CONTAINS
  SUBROUTINE p_read_cards()
    USE kinds, ONLY: DP
    USE parser, ONLY: parse_unit
    USE io_global, ONLY: qestdin, stdout
    USE i_utils, ONLY: capitalize, is_empty_line
    USE i_occ, ONLY: i_occ_read_card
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
        CALL p_read_velocities()
      CASE ('OCCUPATIONS')
        CALL i_occ_read_card()
        CALL p_post_read_cards('OCCUPATIONS')
      CASE default
        WRITE (stdout, '(A, A)') 'Warning: Unrecognized card: ', TRIM(line)
      END SELECT
    END DO
  END SUBROUTINE p_read_cards
  !

  SUBROUTINE p_post_read_cards(card_name)
    USE io_files, ONLY: stdout
    CHARACTER(LEN=*), INTENT(IN) :: card_name
    WRITE (stdout, *) '    Read Card: ', TRIM(card_name)
  END SUBROUTINE p_post_read_cards
  !
  SUBROUTINE p_read_velocities()
    USE i_utils, ONLY: is_empty_line
    USE e_motion, ONLY: tionvel, rd_vel
    INTEGER::nfield, idx
    INTEGER::iat, ipol
    REAL(DP)::vel_tmp(3)
    !
    IF (tionvel) THEN
      CALL errore(' card_ion_velocities ', ' two occurrences', 2)
    END IF
    idx = 0
    IF (.NOT. ALLOCATED(rd_vel)) ALLOCATE (rd_vel(3, 1000))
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
        IF (iat <= 0 .OR. iat > SIZE(rd_vel, 2)) THEN
          CALL errore(' p_read_velocities ', ' atomic index out of bounds: '// &
                      TRIM(line), SIZE(rd_vel, 2))
        END IF
        rd_vel(:, iat) = vel_tmp(:)
      ELSE IF (nfield == 3) THEN !> iat, ipol, vel_cpol
        READ (line, *) iat, ipol, vel_tmp(1)
        IF (iat <= 0 .OR. iat > SIZE(rd_vel, 2)) THEN
          CALL errore(' p_read_velocities ', ' atomic index out of bounds: '// &
                      TRIM(line), SIZE(rd_vel, 2))
        END IF
        rd_vel(ipol, iat) = vel_tmp(1)
      ELSE
        CALL errore(' p_read_velocities ', &
        & ' wrong entries in ATOMIC_VELOCITIES: '//line, 1)
      END IF
    END DO
    !
    tionvel = .TRUE.
    CALL p_post_read_cards('ATOMIC_VELOCITIES')
  END SUBROUTINE p_read_velocities
END MODULE p_cards
