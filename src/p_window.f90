MODULE p_window
  USE kinds, ONLY: DP
  IMPLICIT NONE
  PUBLIC
  SAVE
  ! use Full window
  LOGICAL::win_enable = .FALSE.
  !< .TRUE. for Full window, .FALSE. for Occupied only
  LOGICAL::win_preview = .FALSE.
  LOGICAL, ALLOCATABLE::window(:, :)
  !< save window data.
  ! custom window will be re-developed in the future
CONTAINS
  SUBROUTINE p_alloc_win()
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nks
    ALLOCATE (window(nbnd, nks))
  END SUBROUTINE p_alloc_win
  SUBROUTINE p_dealloc_win()
    DEALLOCATE (window)
  END SUBROUTINE p_dealloc_win
  SUBROUTINE p_win_setup()
    USE io_files, ONLY: stdout, ionode
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nks, nkstot
    USE p_io_param, ONLY: iunwin
    INTEGER::iks, ibnd
    LOGICAL::window_total(nbnd, nkstot)
    CALL p_alloc_win()
    DO iks = 1, nks
      DO ibnd = 1, nbnd
        window(ibnd, iks) = i_is_out_win_range(ibnd, iks)
      END DO
    END DO
    WRITE (stdout, *) '    i_win_setup:'
    WRITE (stdout, '(7x, "- window_enable = ",L)') win_enable
    !
    CALL poolcollect(nbnd, nks, window, nkstot, window_total)
    WRITE (stdout, '(7x, "- # of WFCs (Total) : ", I7)') nkstot*nbnd
    WRITE (stdout, '(7x, "- # of WFCs (Window): ", I7)') COUNT(.NOT. window_total)
    ! write window data
    IF (win_preview .AND. ionode) THEN
      OPEN (iunwin, FILE='window.dat')
      WRITE (iunwin, *) "# band index, ", "k_1, k_2, ..."
      DO ibnd = 1, nbnd
        WRITE (iunwin, '(I4,9999(1X,L1))') ibnd, window_total(ibnd, :)
      END DO
      CLOSE (iunwin)
    END IF
  END SUBROUTINE p_win_setup
  ! ==================================================
  LOGICAL FUNCTION i_is_out_win_range(ibnd, iks)
    USE wvfct, ONLY: wg
    INTEGER, INTENT(IN) :: ibnd !< band index
    INTEGER, INTENT(IN) :: iks !< k-point index
    !... Full
    i_is_out_win_range = .FALSE.
    !... Occupied Only
    IF (.NOT. win_enable) THEN
      IF (wg(ibnd, iks) == 0.0_DP) THEN
        i_is_out_win_range = .TRUE.
      END IF
    END IF
  END FUNCTION i_is_out_win_range
END MODULE p_window
