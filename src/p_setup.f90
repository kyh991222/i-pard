!> subroutine for i_input
SUBROUTINE p_setup()
  IMPLICIT NONE
  CALL p_setup_pw()
  CALL p_setup_ipard()
CONTAINS
  ! ==================================================
  SUBROUTINE p_setup_pw()
    USE mp_pools, ONLY: npool
    USE mp_bands, ONLY: nbgrp
    USE fft_base, ONLY: dfftp
    USE control_flags, ONLY: noinv, gamma_only
    USE klist, ONLY: nkstot
    USE symm_base, ONLY: nosym
    USE scf, ONLY: v, vrs, vltot, kedtau
    USE wvfct, ONLY: wg, nbnd
    USE gvecs, ONLY: doublegrid
    USE fixed_occ, ONLY: tfixed_occ, f_inp
    USE ions_base, ONLY: if_pos, nat
    USE lsda_mod, ONLY: nspin
    USE noncollin_module, ONLY: noncolin
    !
    IF (npool > nkstot) CALL errore('p_setup_pw', '"-nk" > k points', 1)
    IF (nbgrp > 1) CALL errore('p_setup_pw', 'band parallelization not implemented', 1)
    IF (gamma_only) CALL errore('p_setup_pw', 'gamma_only not implemented', 1)
    ! set symmetry flags
    nosym = .TRUE.
    noinv = .TRUE.
    ! compute total local potential (external+scf)
    CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, &
                 nspin, doublegrid)
    ! Occupations
    IF (tfixed_occ) THEN
      IF (noncolin) THEN
        ALLOCATE (f_inp(nbnd, 1))
      ELSE
        ALLOCATE (f_inp(nbnd, nspin))
      END IF
      f_inp = wg
    END IF
    ALLOCATE (if_pos(3, nat))
    if_pos = 1
  END SUBROUTINE p_setup_pw
  ! ==================================================
  SUBROUTINE p_setup_ipard()
    USE i_ppsi, ONLY: i_ppsi_setup
    USE i_propa, ONLY: i_propa_setup
    USE p_wvfct, ONLY: p_rho_init
    USE p_window, ONLY: p_win_init
    USE e_motion, ONLY: e_motion_init
    USE p_current, ONLY: p_current_setup
    CALL i_ppsi_setup()
    CALL i_propa_setup()

    CALL p_Eext_setup()
    CALL p_current_setup()

    CALL p_rho_init()
    CALL p_win_init()

    CALL e_motion_init()
  END SUBROUTINE p_setup_ipard
END SUBROUTINE p_setup
