SUBROUTINE i_normalize(i_evc)
  USE kinds, ONLY: DP
  USE mp, ONLY: mp_sum
  USE mp_global, ONLY: my_bgrp_id, nbgrp, intra_bgrp_comm
  !
  USE wvfct, ONLY: nbnd, npw, npwx, current_k
  USE klist, ONLY: nks, ngk, igk_k, xk
  USE uspp, ONLY: okvan, nkb, vkb
  USE uspp_init, ONLY: init_us_2
  USE becmod, ONLY: becp, calbec, allocate_bec_type, deallocate_bec_type
  USE lsda_mod, ONLY: lsda, isk, current_spin
  USE noncollin_module, ONLY: npol, noncolin
  !
  USE i_const, ONLY: ZERO_DCMPLX
  IMPLICIT NONE
  !
  COMPLEX(DP), INTENT(INOUT)::i_evc(npwx*npol, nbnd, nks)
  INTEGER::idx_ks, ibnd
  REAL(DP)::norm(nbnd, nks)
  ! COMPLEX(DP)::S_evc(npwx*npol, nbnd)
  ! !
  ! ... norm of wavefunctions
  ! IF (okvan) THEN
  !   !> Ref) TDDFPT/src/lr_read_wf.f90 - virt_read
  !   CALL allocate_bec_type(nkb, nbnd, becp, intra_bgrp_comm)
  !   DO idx_ks = 1, nks
  !     npw = ngk(idx_ks)
  !     ! ... Recalulate becsum
  !     CALL init_us_2(npw, igk_k(1, idx_ks), xk(:, idx_ks), vkb)
  !     CALL calbec(npw, vkb, i_evc(:, :, idx_ks), becp)
  !     CALL s_psi(npwx, npw, nbnd, i_evc(1:npwx*npol, 1:nbnd, idx_ks), S_evc(1:npwx*npol, 1:nbnd))
  !     DO ibnd = 1 + my_bgrp_id, nbnd, nbgrp
  !       norm = SUM(DBLE(S_evc(1:npw, ibnd)*CONJG(i_evc(1:npw, ibnd, idx_ks))))
  !       IF (noncolin) THEN
  !         norm = norm &
  !                + SUM(DBLE(S_evc(npwx + 1:npwx + npw, ibnd) &
  !                           *CONJG(i_evc(npwx + 1:npwx + npw, ibnd, idx_ks))))
  !       END IF
  !     END DO
  !   END DO
  !   CALL deallocate_bec_type(becp)
  ! ELSE
  DO idx_ks = 1, nks
    npw = ngk(idx_ks)
    DO ibnd = 1 + my_bgrp_id, nbnd, nbgrp
      norm(ibnd, idx_ks) = SUM(DBLE(i_evc(1:npw, ibnd, idx_ks)*CONJG(i_evc(1:npw, ibnd, idx_ks))))
      IF (noncolin) THEN
        norm(ibnd, idx_ks) = norm(ibnd, idx_ks) &
                             + SUM(DBLE(i_evc(npwx + 1:npwx + npw, ibnd, idx_ks) &
                                        *CONJG(i_evc(npwx + 1:npwx + npw, ibnd, idx_ks))))
      END IF
    END DO
  END DO
  ! END IF
  CALL mp_sum(norm, intra_bgrp_comm)

  ! ... normalize wavefunctions
  DO idx_ks = 1, nks
    DO ibnd = 1 + my_bgrp_id, nbnd, nbgrp
      i_evc(:, ibnd, idx_ks) = i_evc(:, ibnd, idx_ks)/DSQRT(norm(ibnd, idx_ks))
    END DO
  END DO
  RETURN
END SUBROUTINE i_normalize
