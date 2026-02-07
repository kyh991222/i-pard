!... Ref1. PW/src/update_pot.f90
!... Ref2. TDDFPT/src/lr_normalise.f90
SUBROUTINE p_normalize()
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: my_bgrp_id, nbgrp, intra_bgrp_comm
  !
  USE wvfct, ONLY: nbnd, npw, npwx, iks => current_k
  USE klist, ONLY: nks, ngk, igk_k, xk, wk
  USE uspp, ONLY: nkb, vkb, okvan
  USE uspp_init, ONLY: init_us_2
  USE becmod, ONLY: becp, calbec, &
                    allocate_bec_type, deallocate_bec_type
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE p_wvfct, ONLY: p_next_evc
  IMPLICIT NONE
  INTEGER:: ibnd, ipw
  REAL(DP)::norm(nbnd, nks)
  COMPLEX(DP)::S_evc(npwx*npol, nbnd)
  !
  !...norm of wavefunctions
  DO iks = 1, nks
    npw = ngk(iks)
    IF (nkb > 0 .AND. okvan) THEN
      CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
      CALL calbec(npw, vkb, p_next_evc(:, :, iks), becp)
    END IF
    CALL s_psi(npwx, npw, nbnd, p_next_evc(1:npwx*npol, 1:nbnd, iks), S_evc(1:npwx*npol, 1:nbnd))
    DO ibnd = 1 + my_bgrp_id, nbnd, nbgrp
      norm(ibnd, iks) = 0.0_DP
      DO ipw = 1, npw
        norm(ibnd, iks) = norm(ibnd, iks) + DBLE(S_evc(ipw, ibnd)*CONJG(p_next_evc(ipw, ibnd, iks)))
        IF (noncolin) THEN
          norm(ibnd, iks) = norm(ibnd, iks) &
                            + DBLE(S_evc(npwx + ipw, ibnd)*CONJG(p_next_evc(npwx + ipw, ibnd, iks)))
        END IF
      END DO
    END DO
  END DO
  CALL mp_sum(norm, intra_bgrp_comm)

  ! ... normalize wavefunctions
  DO iks = 1, nks
    npw = ngk(iks)
    DO ibnd = 1 + my_bgrp_id, nbnd, nbgrp
      p_next_evc(1:npw, ibnd, iks) = p_next_evc(1:npw, ibnd, iks)/DSQRT(norm(ibnd, iks))
      IF (noncolin) THEN
        p_next_evc(npwx + 1:npwx + npw, ibnd, iks) = &
          p_next_evc(npwx + 1:npwx + npw, ibnd, iks)/DSQRT(norm(ibnd, iks))
      END IF
    END DO
  END DO
  RETURN
END SUBROUTINE p_normalize
