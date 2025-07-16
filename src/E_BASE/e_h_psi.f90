SUBROUTINE e_h_psi(m, psi, hpsi)
  USE kinds, ONLY: DP
  USE control_flags, ONLY: gamma_only
  USE wvfct, ONLY: npw, npwx
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  INTEGER, INTENT(IN):: m
  COMPLEX(DP), INTENT(IN):: psi(npwx*npol, m)
  COMPLEX(DP), INTENT(OUT):: hpsi(npwx*npol, m)
  !
  CALL start_clock('e_h_psi')
  !
  gamma_only = .FALSE.
  CALL h_psi(npwx, npw, m, psi, hpsi)
  ! CALL e_vp(npwx, npw, m, psi, hpsi)
  !
  CALL stop_clock('e_h_psi')
END SUBROUTINE e_h_psi
