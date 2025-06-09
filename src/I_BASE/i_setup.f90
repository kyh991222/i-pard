SUBROUTINE i_setup()
  USE fft_base, ONLY: dfftp, dffts
  USE klist, ONLY: ngk, nks, nkstot
  USE gvecs, ONLY: doublegrid
  USE wvfct, ONLY: npwx, nbnd, wg
  !
  USE scf, ONLY: v, vrs, vltot, kedtau
  USE fixed_occ, ONLY: tfixed_occ, f_inp
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: npol
  USE ions_base, ONLY: if_pos, nat
  USE dynamics_module, ONLY: thermostat
  !
  USE e_wfc, ONLY: e_cur_evc, e_next_evc
  !
  CALL i_setup_pw()
  CALL i_setup_ipad()
CONTAINS
  SUBROUTINE i_setup_pw()
    ! compute total local potential (external+scf)
    CALL set_vrs(vrs, vltot, v%of_r, kedtau, v%kin_r, dfftp%nnr, &
                 nspin, doublegrid)
    ! Occupations
    ! TODO: read occupations
    IF (tfixed_occ) THEN
      IF (nspin == 4) THEN
        ALLOCATE (f_inp(nbnd, 1))
      ELSE
        ALLOCATE (f_inp(nbnd, nspin))
      END IF
      f_inp = wg
    END IF
    ! Molecular Dynamics
    thermostat = 'non_controlled'
    ALLOCATE (if_pos(3, nat))
    if_pos = 1
  END SUBROUTINE i_setup_pw
  ! ==================================================
  SUBROUTINE i_setup_ipad()
    USE i_const, ONLY: ZERO_DCMPLX
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: diropn, iunwfc, nwordwfc, tmp_dir
    !
    USE klist, ONLY: nks
    USE gvect, ONLY: ngm
    USE wavefunctions, ONLY: evc
    USE e_scf, ONLY: e_rho_r, e_rho_g, e_vrs
    IMPLICIT NONE
    INTEGER, EXTERNAL:: find_free_unit
    INTEGER::ik
    LOGICAL::exst
    !
    ALLOCATE (e_cur_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_next_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_rho_r(dfftp%nnr, nspin, 2))
    ALLOCATE (e_rho_g(ngm, nspin, 2))
    ALLOCATE (e_vrs(dffts%nnr, nspin, 2))

    iunwfc = find_free_unit()
    CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
    e_cur_evc(:, :, :) = ZERO_DCMPLX
    e_next_evc(:, :, :) = ZERO_DCMPLX
    ! Calculated wavefunctions read from file
    ! Ref) PW/src/c_bands.f90
    DO ik = 1, nks
      CALL get_buffer(evc, nwordwfc, iunwfc, ik)
      e_cur_evc(:, :, ik) = evc(:, :)
    END DO

  END SUBROUTINE i_setup_ipad
END SUBROUTINE i_setup
