!> observ_mn += \sum_G <apsi_mG | bpsi_nG>
SUBROUTINE i_observ_G(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npwx, nbnd
  USE noncollin_module, ONLY: npol
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT) :: observ(nbnd, nbnd)
  !
  CALL zgemm('C', 'N', nbnd, nbnd, npwx*npol, (1.D0, 0.D0), &
             apsi(1, 1), SIZE(apsi, 1), &
             bpsi(1, 1), SIZE(bpsi, 1), (1.D0, 0.D0), &
             observ(1, 1), nbnd)
  CALL mp_sum(observ, intra_bgrp_comm)
END SUBROUTINE i_observ_G
SUBROUTINE i_observ_G_diag(apsi, bpsi, observ)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: intra_bgrp_comm
  USE wvfct, ONLY: npw, npwx, nbnd
  USE noncollin_module, ONLY: npol, noncolin
  IMPLICIT NONE
  COMPLEX(DP), INTENT(IN)  :: apsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(IN)  :: bpsi(npwx*npol, nbnd)
  COMPLEX(DP), INTENT(OUT) :: observ(nbnd)
  INTEGER::ibnd, ipw
  !
  observ = 0.0_DP
  DO ibnd = 1, nbnd
    DO ipw = 1, npw
      observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw, ibnd))*bpsi(ipw, ibnd)
      IF (noncolin) THEN
        observ(ibnd) = observ(ibnd) + CONJG(apsi(ipw + npwx, ibnd))*bpsi(ipw + npwx, ibnd)
      END IF
    END DO
  END DO
  CALL mp_sum(observ, intra_bgrp_comm)
END SUBROUTINE i_observ_G_diag
