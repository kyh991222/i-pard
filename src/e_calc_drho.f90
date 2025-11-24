SUBROUTINE e_calc_drho(drho)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm, me_bgrp
  USE fft_base, ONLY: dfftp
  USE cell_base, ONLY: omega
  USE p_wvfct, ONLY: p_old_rho, p_new_rho
  USE e_scf, ONLY: e_charge
  IMPLICIT NONE
  INTEGER:: ix, iy, iz, iqq, jj
  INTEGER:: nr3_start
  REAL(DP), INTENT(OUT)::drho
  REAL(DP):: drho_tmp(dfftp%nr1, dfftp%nr2, dfftp%nr3)
  REAL(DP):: rho_r_tmp(dfftp%nnr)
  !
  ! ... Difference of charge density
  rho_r_tmp(:) = p_old_rho%of_r(:, 1) - p_new_rho%of_r(:, 1)
  !
  ! Parallelize the calculation
  nr3_start = 1
  DO jj = 1, me_bgrp
    nr3_start = nr3_start + dfftp%nr3p(jj)
  END DO

  ! Map 3D to (x,y,z)
  drho_tmp = 0.0_DP
  DO iz = 1, dfftp%nr3p(me_bgrp + 1)
    DO iy = 1, dfftp%nr2
      DO ix = 1, dfftp%nr1
        iqq = (iz - 1)*(dfftp%nr1x*dfftp%nr2x) + (iy - 1)*dfftp%nr1 + ix
        drho_tmp(ix, iy, iz + nr3_start - 1) = drho_tmp(ix, iy, iz + nr3_start - 1) + rho_r_tmp(iqq)
      END DO
    END DO
  END DO
  CALL mp_sum(drho_tmp, intra_bgrp_comm)

  ! Total difference of charge density
  drho = SUM(ABS(drho_tmp))

  ! Normalize the charge density difference in each electron
  drho = drho/(dfftp%nr1*dfftp%nr2*dfftp%nr3)*omega
  drho = ABS(drho)/e_charge
END SUBROUTINE e_calc_drho
