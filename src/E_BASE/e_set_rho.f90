!> Update rho (in qe) using e_rho_r and e_rho_g.
SUBROUTINE e_set_rho(e_rho_r, e_rho_g)
  USE kinds, ONLY: DP
  USE fft_base, ONLY: dfftp
  USE gvect, ONLY: ngm
  USE scf, ONLY: rho
  USE lsda_mod, ONLY: nspin, lsda
  IMPLICIT NONE
  REAL(DP), INTENT(IN) :: e_rho_r(dfftp%nnr, nspin)
  COMPLEX(DP), INTENT(IN) :: e_rho_g(ngm, nspin)
  !
  rho%of_r(:, :) = 0._DP
  rho%of_g(:, :) = 0._DP
  IF (.NOT. lsda) THEN
    rho%of_r(:, :) = e_rho_r(:, :)
    rho%of_g(:, :) = e_rho_g(:, :)
  ELSE
    ! rho > 1=tot / 2=mag
    ! e_rho > 1=spin up / 2=spin down
    rho%of_r(:, 1) = e_rho_r(:, 1) + e_rho_r(:, 2)
    rho%of_g(:, 1) = e_rho_g(:, 1) + e_rho_g(:, 2)
    rho%of_r(:, 2) = e_rho_r(:, 1) - e_rho_r(:, 2)
    rho%of_g(:, 2) = e_rho_g(:, 1) - e_rho_g(:, 2)
  END IF

END SUBROUTINE e_set_rho
