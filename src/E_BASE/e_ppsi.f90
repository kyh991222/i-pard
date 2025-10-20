MODULE e_ppsi
  USE kinds, ONLY: DP
  USE wvfct, ONLY: npwx, nbnd, npw, iks => current_k
  USE noncollin_module, ONLY: npol
  USE becmod, ONLY: bec_type
  IMPLICIT NONE
  PUBLIC
  !... pi = (k+G) + (im/hbar)[V_nl, r] (+correction) + (e/c)A
  LOGICAL::lMomentum = .TRUE. !< (k+G) term
  LOGICAL::lNonlocal = .TRUE. !< non-local potential term
  TYPE(bec_type)::becp1 !< becp for [V_NL, r]
  TYPE(bec_type)::becp2 !< becp for [V_NL, r]

  PRIVATE::e_ppsi_US !< deprecated (NCPP is not US)
CONTAINS
  SUBROUTINE e_ppsi_bcast()
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode_id
    CALL mp_bcast(lMomentum, ionode_id, intra_image_comm)
    CALL mp_bcast(lNonlocal, ionode_id, intra_image_comm)
  END SUBROUTINE e_ppsi_bcast
  !
  SUBROUTINE e_ppsi_init()
    USE io_files, ONLY: stdout
    CHARACTER(LEN=100)::msg
    IF (.NOT. (lMomentum .OR. lNonlocal)) &
      CALL errore('i_berry_init', &
                  "At least one of lMomentum, lNonlocal, lUS must be .TRUE.", &
                  1)
    WRITE (msg, '(A)') 'momentum pi:'
    IF (lMomentum) msg = TRIM(msg)//' p'
    IF (lNonlocal) msg = TRIM(msg)//' V_NL'
    WRITE (stdout, '(6X,A)') TRIM(msg)
  END SUBROUTINE e_ppsi_init
  ! ================================================== !
  SUBROUTINE e_compute_ppsi(psi_, p_psi, ipol)
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    !
    p_psi = (0.0_DP, 0.0_DP)
    IF (lMomentum) THEN
      CALL e_ppsi_kGA(psi_, p_psi, ipol)
    END IF
    IF (lNonlocal) THEN
      CALL e_ppsi_becp_init()
      CALL e_ppsi_NL(psi_, p_psi, ipol)
      CALL e_ppsi_becp_fin()
    END IF
    !
  END SUBROUTINE e_compute_ppsi
  SUBROUTINE e_pmat(psi_, p_mat)
    USE noncollin_module, ONLY: noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_mat(nbnd, nbnd, 3)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd)
    INTEGER::ibnd, jbnd, ipw, ipol
    !
    p_mat = (0.0_DP, 0.0_DP)
    DO ipol = 1, 3
      CALL e_compute_ppsi(psi_, p_psi, ipol)
      DO ibnd = 1, nbnd
        DO jbnd = 1, nbnd
          DO ipw = 1, npwx
            p_mat(ibnd, jbnd, ipol) = p_mat(ibnd, jbnd, ipol) + &
                                      CONJG(psi_(ipw, ibnd))* &
                                      p_psi(ipw, jbnd)
            IF (noncolin) THEN
              p_mat(ibnd, jbnd, ipol) = p_mat(ibnd, jbnd, ipol) + &
                                        CONJG(psi_(ipw + npwx, ibnd))* &
                                        p_psi(ipw + npwx, jbnd)
            END IF
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE e_pmat
  SUBROUTINE e_pmat_diag(psi_, p_mat_diag)
    USE noncollin_module, ONLY: noncolin
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(OUT)::p_mat_diag(nbnd, 3)
    COMPLEX(DP)::p_psi(npwx*npol, nbnd)
    INTEGER::ibnd, ipw, ipol
    !
    DO ipol = 1, 3
      CALL e_compute_ppsi(psi_, p_psi, ipol)
      CALL i_observ_G_diag(psi_, p_psi, p_mat_diag(:, ipol))
    END DO
  END SUBROUTINE e_pmat_diag
  ! ================================================== !
  !> p_psi <- p_psi + (k+G) psi_
  SUBROUTINE e_ppsi_kGA(psi_, p_psi, ipol)
    USE klist, ONLY: xk, igk_k
    USE gvect, ONLY: g
    USE cell_base, ONLY: tpiba
    USE noncollin_module, ONLY: noncolin
    USE constants, ONLY: sqrt2
    USE i_const, ONLY: alpha
    USE i_ext, ONLY: vec_pot
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(INOUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    REAL(DP)::A_fact, kA_val
    INTEGER:: ibnd, ipw

    A_fact = alpha/sqrt2/tpiba
    kA_val = xk(ipol, iks) + vec_pot(ipol)*A_fact

    DO ibnd = 1, nbnd
      DO ipw = 1, npw
        p_psi(ipw, ibnd) = (kA_val + g(ipol, igk_k(ipw, iks)))*tpiba* &
                           psi_(ipw, ibnd)
        IF (noncolin) THEN
          p_psi(ipw + npwx, ibnd) = (kA_val + g(ipol, igk_k(ipw, iks)))*tpiba* &
                                    psi_(ipw + npwx, ibnd)
        END IF
      END DO
    END DO
  END SUBROUTINE e_ppsi_kGA
  ! ================================================== !
  SUBROUTINE e_ppsi_becp_init()
    USE klist, ONLY: igk_k, xk
    USE uspp, ONLY: nkb
    USE uspp, ONLY: vkb
    USE uspp_init, ONLY: init_us_2
    USE becmod, ONLY: allocate_bec_type
    USE i_ext, ONLY: i_gauge_ext
    CALL allocate_bec_type(nkb, nbnd, becp1)
    CALL allocate_bec_type(nkb, nbnd, becp2)
    CALL init_us_2(npw, igk_k(1, iks), xk(1, iks), vkb)
    CALL i_gauge_ext(vkb)
  END SUBROUTINE e_ppsi_becp_init
  !
  SUBROUTINE e_ppsi_becp_fin()
    USE becmod, ONLY: deallocate_bec_type
    CALL deallocate_bec_type(becp1)
    CALL deallocate_bec_type(becp2)
  END SUBROUTINE e_ppsi_becp_fin
  !> p_psi <- p_psi + (i*m/hbar)[V_NL, r] psi_
  !> Ref. PP/src/compute_ppsi.f90
  SUBROUTINE e_ppsi_NL(psi_, p_psi, ipol)
    USE uspp, ONLY: vkb
    USE becmod, ONLY: calbec
    COMPLEX(DP), INTENT(IN)::psi_(npwx*npol, nbnd)
    COMPLEX(DP), INTENT(INOUT)::p_psi(npwx*npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    REAL(DP)::vpol(3)
    COMPLEX(DP)::dpsi(npwx*npol, nbnd)
    !
    CALL calbec(npw, vkb, psi_, becp1, nbnd)

    vpol = 0.D0
    vpol(ipol) = 1.D0
    CALL e_commutator_Hx_psi(iks, nbnd, vpol, becp1, becp2, dpsi, psi_)
    !> Multiply by i*m
    dpsi = dpsi*(0.0_DP, 0.5_DP)
    p_psi = p_psi + dpsi
  END SUBROUTINE e_ppsi_NL
  ! ================================================== !
  !> p_psi_us = US correction
  !> Ref. PP/src/compute_ppsi.f90
  SUBROUTINE e_ppsi_US(psi_, p_psi_us, ipol)
    USE ions_base, ONLY: nat, ityp, ntyp => nsp
    USE lsda_mod, ONLY: nspin
    USE noncollin_module, ONLY: noncolin, lspinorb
    USE uspp, ONLY: okvan, vkb, nkb, qq_so, qq_nt
    USE uspp_param, ONLY: nh, nhm
    COMPLEX(DP), INTENT(IN)::psi_(npwx, npol, nbnd)
    COMPLEX(DP), INTENT(INOUT)::p_psi_us(npwx, npol, nbnd)
    INTEGER, INTENT(IN)::ipol
    INTEGER :: iat, ibnd, ikb, jkb, nt, ih, jh, ip, ijkb0
    COMPLEX(DP), ALLOCATABLE :: ps_nc(:, :), dpqq_so(:, :, :, :, :)
    REAL(DP), ALLOCATABLE :: dpqq(:, :, :, :)
    !
    IF (.NOT. okvan) RETURN
    p_psi_us = (0.D0, 0.D0)
    ALLOCATE (dpqq(nhm, nhm, 3, ntyp))
    CALL compute_qdipol(dpqq)
    ALLOCATE (ps_nc(nbnd, npol))
    IF (noncolin) THEN
      IF (lspinorb) THEN
        ALLOCATE (dpqq_so(nhm, nhm, nspin, 3, ntyp))
        CALL compute_qdipol_so(dpqq, dpqq_so)
      END IF
    END IF
    ijkb0 = 0
    DO nt = 1, ntyp
      DO iat = 1, nat
        IF (ityp(iat) /= nt) CYCLE
        DO ih = 1, nh(nt)
          ikb = ijkb0 + ih
          ps_nc = (0.D0, 0.D0)
          DO jh = 1, nh(nt)
            jkb = ijkb0 + jh
            DO ibnd = 1, nbnd
              IF (noncolin) THEN
                DO ip = 1, npol
                  IF (lspinorb) THEN
                    ps_nc(ibnd, ip) = ps_nc(ibnd, ip) + &
                                      (0.D0, 1.D0)*(becp2%nc(jkb, 1, ibnd)* &
                                                    qq_so(ih, jh, 1 + (ip - 1)*2, nt) + &
                                                    becp2%nc(jkb, 2, ibnd)* &
                                                    qq_so(ih, jh, 2 + (ip - 1)*2, nt)) &
                                      + becp1%nc(jkb, 1, ibnd)* &
                                      dpqq_so(ih, jh, 1 + (ip - 1)*2, ipol, nt) &
                                      + becp1%nc(jkb, 2, ibnd)* &
                                      dpqq_so(ih, jh, 2 + (ip - 1)*2, ipol, nt)
                  ELSE
                    ps_nc(ibnd, ip) = ps_nc(ibnd, ip) + &
                                      becp2%nc(jkb, ip, ibnd)*(0.D0, 1.D0)* &
                                      qq_nt(ih, jh, nt) + becp1%nc(jkb, ip, ibnd) &
                                      *dpqq(ih, jh, ipol, nt)
                  END IF
                END DO
              ELSE
                ps_nc(ibnd, 1) = ps_nc(ibnd, 1) + &
                                 becp2%k(jkb, ibnd)*(0.D0, 1.D0)* &
                                 qq_nt(ih, jh, nt) + becp1%k(jkb, ibnd) &
                                 *dpqq(ih, jh, ipol, nt)
              END IF
            END DO
          END DO
          DO ibnd = 1, nbnd
            DO ip = 1, npol
              CALL zaxpy(npw, ps_nc(ibnd, ip), vkb(1, ikb), 1, &
                         p_psi_us(1, ip, ibnd), 1)
            END DO
          END DO
        END DO
        ijkb0 = ijkb0 + nh(nt)
      END DO
    END DO
    !
    IF (jkb /= nkb) CALL errore('compute_ppsi', 'unexpected error', 1)
    !
    DEALLOCATE (dpqq)
    DEALLOCATE (ps_nc)
    IF (noncolin) THEN
      IF (lspinorb) DEALLOCATE (dpqq_so)
    END IF
  END SUBROUTINE e_ppsi_US
END MODULE e_ppsi
