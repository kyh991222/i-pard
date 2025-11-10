SUBROUTINE p_etot()
  USE kinds, ONLY: DP
  USE i_gauge_vel, ONLY: lEext
  IMPLICIT NONE
  IF (lEext) THEN
    CALL p_Eext_calc(0.0_DP)
  END IF
  CALL e_etot()
END SUBROUTINE p_etot
