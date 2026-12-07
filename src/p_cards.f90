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
        CALL p_read_occupations(line)
      CASE ('ATOMIC_ORBITALS')
        CALL p_read_atomic_orbitals()
      CASE default
        WRITE (stdout, '(A, A)') 'Warning: Unrecognized card: ', TRIM(line)
      END SELECT
    END DO
  END SUBROUTINE p_read_cards
  !
  SUBROUTINE p_read_occupations(line)
    USE klist, ONLY: nkstot
    USE i_occ, ONLY: i_occ_read_card, weighted_occ
    CHARACTER(len=*), INTENT(in) :: line
    IF (INDEX(line, 'NORM') > 0) THEN
      weighted_occ = .FALSE.
    ELSE IF (INDEX(line, 'WEIGHT') > 0) THEN
      weighted_occ = .TRUE.
    ELSE
      CALL errore('p_read_occupations', 'invalid occupation card: '//TRIM(line), 1)
    END IF
    CALL i_occ_read_card()
    CALL p_post_read_cards('OCCUPATIONS')
  END SUBROUTINE p_read_occupations
  !
  SUBROUTINE p_read_atomic_orbitals()
    USE io_global, ONLY: stdout
    USE basis, ONLY: natomwfc
    USE ions_base, ONLY: ityp
    USE noncollin_module, ONLY: noncolin
    USE upf_ions, ONLY: n_atom_wfc
    USE i_atomic, ONLY: i_atomic_set_orbital_lc
    INTEGER::nrow, irow, ios, iatom, ialpha, iatom_wfc, nfield
    INTEGER::istart, iend, jat, jrow
    INTEGER, ALLOCATABLE::atoms(:), alphas(:)
    COMPLEX(DP), ALLOCATABLE::coefficients(:, :)
    LOGICAL::legacy_alpha

    CALL read_line(line, end_of_file=tend)
    READ (line, *) nrow
    ALLOCATE (atoms(nrow))
    ALLOCATE (alphas(nrow))
    ALLOCATE (coefficients(natomwfc, nrow))
    coefficients = (0.0_DP, 0.0_DP)
    legacy_alpha = .FALSE.

    DO irow = 1, nrow
      CALL read_line(line, end_of_file=tend)
      READ (line, *, IOSTAT=ios) iatom
      IF (ios == 0) THEN
        IF (iatom < 1 .OR. iatom > SIZE(ityp)) THEN
          CALL errore('p_read_atomic_orbitals', &
                      'invalid atom index in row: '//TRIM(line), irow)
        END IF
        atoms(irow) = iatom
        istart = 1
        DO jat = 1, iatom - 1
          istart = istart + n_atom_wfc(1, ityp(jat:jat), noncolin)
        END DO
        iatom_wfc = n_atom_wfc(1, ityp(iatom:iatom), noncolin)
        iend = istart + iatom_wfc - 1
        CALL field_count(nfield, line)
        IF (nfield == iatom_wfc + 2) THEN
          READ (line, *, IOSTAT=ios) iatom, ialpha, &
                                      coefficients(istart:iend, irow)
          alphas(irow) = ialpha
        ELSE IF (nfield == iatom_wfc + 1) THEN
          ! Legacy form: atom coefficients... . Keep its old occurrence-order
          ! labels, but new spinor-safe inputs should provide atom and alpha.
          READ (line, *, IOSTAT=ios) iatom, coefficients(istart:iend, irow)
          alphas(irow) = 1
          DO jrow = 1, irow - 1
            IF (atoms(jrow) == iatom) alphas(irow) = alphas(irow) + 1
          END DO
          legacy_alpha = .TRUE.
        ELSE
          ios = 1
        END IF
      END IF
      IF (ios /= 0) THEN
        CALL errore('p_read_atomic_orbitals', &
                    'cannot read atomic orbital row: '//TRIM(line), irow)
      END IF
    END DO

    IF (legacy_alpha) THEN
      WRITE (stdout, '(5X,A)') &
        'WARNING: legacy ATOMIC_ORBITALS rows assign distinct alpha labels;'
      WRITE (stdout, '(5X,A)') &
        'use: atom alpha coefficients... to pair spinor components.'
    END IF
    CALL i_atomic_set_orbital_lc(atoms, coefficients, alphas)
    DEALLOCATE (atoms, alphas, coefficients)
    CALL p_post_read_cards('ATOMIC_ORBITALS')
  END SUBROUTINE p_read_atomic_orbitals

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
