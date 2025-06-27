!> subroutine for i_input
SUBROUTINE i_setup()
  USE kinds, ONLY: DP
  !
  USE fft_base, ONLY: dfftp, dffts
  USE klist, ONLY: nks
  USE gvecs, ONLY: doublegrid
  USE gvect, ONLY: ngm
  !
  USE wvfct, ONLY: npwx, nbnd, wg
  USE lsda_mod, ONLY: nspin
  USE noncollin_module, ONLY: npol
  !
  IMPLICIT NONE
  CALL i_setup_pw()
  CALL i_setup_ipard()
CONTAINS
  ! ==================================================
  SUBROUTINE i_setup_pw()
    USE scf, ONLY: v, vrs, vltot, kedtau
    USE fixed_occ, ONLY: tfixed_occ, f_inp
    USE ions_base, ONLY: if_pos, nat
    !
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
    ALLOCATE (if_pos(3, nat))
    if_pos = 1
  END SUBROUTINE i_setup_pw
  ! ==================================================
  SUBROUTINE i_setup_ipard()
    USE kinds, ONLY: DP
    CALL i_rho_init()
    CALL i_amd_init()
  END SUBROUTINE i_setup_ipard
  !
  SUBROUTINE i_rho_init()
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: diropn, iunwfc, nwordwfc, tmp_dir
    !
    USE e_scf, ONLY: e_init_evc, e_prev_evc, e_curr_evc, e_next_evc, &
                     e_old_rho_r, e_new_rho_r, e_old_rho_g, e_new_rho_g, &
                     e_curr_vrs, e_next_vrs
    !
    INTEGER, EXTERNAL:: find_free_unit
    INTEGER::ik
    LOGICAL::exst
    !
    ALLOCATE (e_init_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_prev_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_next_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_curr_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_new_rho_r(dfftp%nnr, nspin))
    ALLOCATE (e_old_rho_r(dfftp%nnr, nspin))
    ALLOCATE (e_new_rho_g(ngm, nspin))
    ALLOCATE (e_old_rho_g(ngm, nspin))
    ALLOCATE (e_next_vrs(dffts%nnr, nspin))
    ALLOCATE (e_curr_vrs(dffts%nnr, nspin))
    !
    iunwfc = find_free_unit()
    CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
    ! Calculated wavefunctions read from file
    ! Ref) PW/src/c_bands.f90
    DO ik = 1, nks
      CALL get_buffer(e_init_evc(:, :, ik), nwordwfc, iunwfc, ik)
    END DO
    e_curr_evc = e_init_evc
    e_next_evc = e_init_evc
    !
    CALL e_update_rho()
    e_old_rho_r = e_new_rho_r
    e_old_rho_g = e_new_rho_g
  END SUBROUTINE i_rho_init
  ! ==================================================
  SUBROUTINE i_amd_init()
    USE constants, ONLY: amu_ry
    USE mp, ONLY: mp_bcast
    USE mp_images, ONLY: intra_image_comm
    USE io_files, ONLY: ionode, ionode_id
    USE control_flags, ONLY: lmd
    !
    USE cell_base, ONLY: alat
    USE ions_base, ONLY: nat, amass, ityp
    USE i_var, ONLY: force_old => force
    USE e_cards, ONLY: tionvel, rd_vel
    USE e_motion, ONLY: allocate_e_amd_vars, e_velo
    INTEGER::ipol, iat
    REAL(DP)::factor
    IF (.NOT. lmd) RETURN
    CALL allocate_e_amd_vars()
    IF (ionode) THEN
      IF (.NOT. tionvel) THEN
        e_velo = 0.0_DP
        WRITE (*, *) 'No initial velocities provided. Setting to zero.'
      ELSE
        WRITE (*, *) 'Initial velocities provided.'
        DO iat = 1, nat
          factor = DSQRT(2.0D0/amass(ityp(iat))/amu_ry)/alat
          DO ipol = 1, 3
            IF (rd_vel(ipol, iat) >= 0.0_DP) THEN
              e_velo(ipol, iat) = factor*DSQRT(rd_vel(ipol, iat))
            ELSE
              e_velo(ipol, iat) = factor*-DSQRT(-rd_vel(ipol, iat))
            END IF
          END DO
        END DO
        WRITE (*, *) e_velo
      END IF
    END IF
    WRITE (*, *) e_velo
    CALL mp_bcast(e_velo, ionode_id, intra_image_comm)
    WRITE (*, *) e_velo
    ALLOCATE (force_old(3, nat))
  END SUBROUTINE i_amd_init
END SUBROUTINE i_setup
