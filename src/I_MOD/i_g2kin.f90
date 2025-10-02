SUBROUTINE i_g2kin(current_k, vkb)
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx
  USE uspp, ONLY: nkb
  USE i_ext, ONLY: lext, i_g2kin_ext, i_gauge_ext
  IMPLICIT NONE
  INTEGER, INTENT(IN)::current_k
  COMPLEX(DP), INTENT(INOUT)::vkb(npwx, nkb)

  IF (lext) THEN
    CALL i_g2kin_ext(current_k)
    CALL i_gauge_ext(vkb)
  ELSE
    CALL g2_kin(current_k)
  END IF
END SUBROUTINE i_g2kin
