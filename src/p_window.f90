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
  LOGICAL, ALLOCATABLE::window_k(:)
  !< save window data.
  ! custom window will be re-developed in the future
CONTAINS
  SUBROUTINE p_alloc_win()
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nks
    ALLOCATE (window(nbnd, nks))
    ALLOCATE (window_k(nks))
  END SUBROUTINE p_alloc_win
  SUBROUTINE p_dealloc_win()
    DEALLOCATE (window)
    DEALLOCATE (window_k)
  END SUBROUTINE p_dealloc_win
  SUBROUTINE p_win_setup()
    USE io_files, ONLY: stdout, ionode
    USE wvfct, ONLY: nbnd
    USE klist, ONLY: nks, nkstot
    USE p_io_param, ONLY: iunwin
    INTEGER::iks, ibnd
    REAL(DP)::win_real(nbnd, nks)
    REAL(DP)::tot_real(nbnd, nkstot)
    LOGICAL::tot_logical(nbnd, nkstot)
    CALL p_alloc_win()
    DO iks = 1, nks
      DO ibnd = 1, nbnd
        window(ibnd, iks) = i_is_out_win_range(ibnd, iks)
        IF (window(ibnd, iks)) THEN
          win_real(ibnd, iks) = 1.0_DP
        ELSE
          win_real(ibnd, iks) = 0.0_DP
        END IF
      END DO
      window_k(iks) = ALL(window(:, iks))
    END DO
    WRITE (stdout, *) '    i_win_setup:'
    WRITE (stdout, '(7x, "- window_enable = ",L)') win_enable
    WRITE (stdout, '(7x, "- # of WFCs (Total) : ", I7)') nkstot*nbnd
    !
    CALL poolcollect(nbnd, nks, win_real, nkstot, tot_real)
    DO iks = 1, nkstot
      DO ibnd = 1, nbnd
        IF (tot_real(ibnd, iks) > 0.5_DP) THEN
          tot_logical(ibnd, iks) = .TRUE.
        ELSE
          tot_logical(ibnd, iks) = .FALSE.
        END IF
      END DO
    END DO
    WRITE (stdout, '(7x, "- # of WFCs (Window): ", I7)') COUNT(.NOT. tot_logical)

    ! write window data
    IF (.NOT. win_preview) RETURN
    OPEN (iunwin, FILE='window.dat')
    WRITE (iunwin, '("# band index, fixed (k_1, k_2, ...)")')
    DO ibnd = 1, nbnd
      WRITE (iunwin, '(I4,9999(1X,L1))') ibnd, tot_logical(ibnd, :)
    END DO
    CLOSE (iunwin)
  END SUBROUTINE p_win_setup
  ! ==================================================
  LOGICAL FUNCTION i_is_out_win_range(ibnd, iks)
    USE i_var, ONLY: eps_wg
    USE wvfct, ONLY: wg
    INTEGER, INTENT(IN) :: ibnd !< band index
    INTEGER, INTENT(IN) :: iks !< k-point index
    !... Full
    i_is_out_win_range = .FALSE.
    !... Occupied Only
    IF (.NOT. win_enable) THEN
      IF (wg(ibnd, iks) < eps_wg) THEN
        i_is_out_win_range = .TRUE.
      END IF
    END IF
  END FUNCTION i_is_out_win_range
END MODULE p_window
