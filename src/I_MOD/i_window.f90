MODULE i_window
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  SAVE
  ! window fix enforce
  ! if .TRUE., then enforce window even if wg != 0.0_DP
  LOGICAL::win_min_enforce = .TRUE.
  LOGICAL::win_max_enforce = .FALSE.

  ! window by band
  INTEGER::win_min_bnd = 1 !< minimum band index for window
  INTEGER::win_max_bnd = 10000 !< maximum band index for window

  ! window by energy
  REAL(DP), ALLOCATABLE::i_eigen(:, :) !< initial eigen energy for window
  REAL(DP)::win_min_e = -1.0E+30_DP !< minimum energy for window
  REAL(DP)::win_max_e = 1.0E+30_DP !< maximum energy for window
CONTAINS
  SUBROUTINE i_alloc_win()
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nks
    ALLOCATE (i_eigen(nbnd, nks))
    i_eigen = 0.0_DP
  END SUBROUTINE i_alloc_win
  SUBROUTINE i_dealloc_win()
    DEALLOCATE (i_eigen)
  END SUBROUTINE i_dealloc_win
  SUBROUTINE i_win_init()
    USE io_files, ONLY: stdout
    USE wvfct, ONLY: eigen => et
    CALL i_alloc_win()
    i_eigen = eigen
    WRITE (stdout, *) '    i_win_init:'
    WRITE (stdout, '(8x,"enforce      = ",L15,  ",", L15)') win_min_enforce, win_max_enforce
    WRITE (stdout, '(8x,"band range   = ",I15,  ",", I15)') win_min_bnd, win_max_bnd
    WRITE (stdout, '(8x,"energy range = ",E15.8,",", E15.8)') win_min_e, win_max_e
  END SUBROUTINE i_win_init
  ! ==================================================
  LOGICAL FUNCTION i_is_out_win_range(ibnd)
    USE wvfct, ONLY: wg, current_k
    INTEGER, INTENT(in) :: ibnd !< band index
    i_is_out_win_range = .FALSE.

    IF (ibnd < win_min_bnd) THEN
      !... Smaller than window (bnd)
      IF (win_min_enforce) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      ELSE IF (wg(ibnd, current_k) == 0.0_DP) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      END IF

    ELSE IF (ibnd > win_max_bnd) THEN
      !... Larger than window (bnd)
      IF (win_max_enforce) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      ELSE IF (wg(ibnd, current_k) == 0.0_DP) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      END IF

    ELSE IF (i_eigen(ibnd, current_k) < win_min_e) THEN
      !... Smaller than window (energy)
      IF (win_min_enforce) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      ELSE IF (wg(ibnd, current_k) == 0.0_DP) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      END IF

    ELSE IF (i_eigen(ibnd, current_k) > win_max_e) THEN
      !... Larger than window (energy)
      IF (win_max_enforce) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      ELSE IF (wg(ibnd, current_k) == 0.0_DP) THEN
        i_is_out_win_range = .TRUE.
        RETURN
      END IF
    END IF
  END FUNCTION i_is_out_win_range
END MODULE i_window
