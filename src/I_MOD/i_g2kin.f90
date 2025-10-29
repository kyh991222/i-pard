SUBROUTINE i_g2kin(vkb, shift)
  ! shift = -1.0_DP for current time
  ! shift =  0.0_DP for next time
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, iks => current_k
  USE uspp, ONLY: nkb
  USE i_ext, ONLY: lext, i_calc_ext, i_g2kin_ext, i_gauge_ext
  IMPLICIT NONE
  COMPLEX(DP), INTENT(INOUT)::vkb(npwx, nkb)
  REAL(DP), INTENT(IN):: shift

  IF (lext) THEN
    CALL i_calc_ext(shift)
    CALL i_g2kin_ext()
    CALL i_gauge_ext(vkb)
  ELSE
    CALL g2_kin(iks)
  END IF
END SUBROUTINE i_g2kin
