SUBROUTINE p_g2kin(vkb, shift)
  ! shift = -1.0_DP for current time
  ! shift =  0.0_DP for next time
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, iks => current_k
  USE uspp, ONLY: nkb
  USE i_gauge_vel, ONLY: lEext, i_Eext_g2kin, i_Eext_gauge
  IMPLICIT NONE
  COMPLEX(DP), INTENT(INOUT)::vkb(npwx, nkb)
  REAL(DP), INTENT(IN):: shift

  IF (lEext) THEN
    CALL p_Eext_calc(shift)
    ! FIXME: not req. feature
    !> TODO: should only run for each (shift == -1.0_DP) case. (once per time step)
    ! CALL p_Eext_print(shift)
  END IF
  CALL i_g2kin(vkb)
END SUBROUTINE p_g2kin
