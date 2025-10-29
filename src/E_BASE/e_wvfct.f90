MODULE e_wvfct
  USE kinds, ONLY: DP
  USE scf, ONLY: scf_type
  USE scf, ONLY: e_new_rho => rho
  USE scf, ONLY: e_next_vrs => vrs
  IMPLICIT NONE
  SAVE
  ! ... wavefunctions
  COMPLEX(DP), ALLOCATABLE::e_init_evc(:, :, :)
  !< initial (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::e_prev_evc(:, :, :)
  !< previous (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::e_curr_evc(:, :, :)
  !< current (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::e_next_evc(:, :, :)
  !< next (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)

  ! ... charge density (next time step)
  REAL(DP)::e_charge
  TYPE(scf_type)::e_old_rho
  !< old (previous hamiltonian step) charge density
  PUBLIC::e_new_rho
  !< new (current hamiltonian step) charge density

  ! ... potential
  REAL(DP), ALLOCATABLE::e_curr_vrs(:, :)
  !< current (time step) tot. pot. in R-space. \
  !< size (dffts%nnr, nspin)
  PUBLIC::e_next_vrs
  !< next (time step) tot. pot. in R-space. \
  !< size (dffts%nnr, nspin)

  ! relative positions from atomic charge center
  REAL(DP), ALLOCATABLE::posi_d(:, :)
  REAL(DP), ALLOCATABLE::posi_s(:, :)

  PRIVATE::e_wvfct_allocate, e_posi_init
CONTAINS
  SUBROUTINE e_wvfct_allocate()
    USE fft_base, ONLY: dfftp, dffts
    USE klist, ONLY: nks
    USE gvect, ONLY: ngm
    USE wvfct, ONLY: npwx, nbnd
    USE lsda_mod, ONLY: nspin
    USE ions_base, ONLY: nat
    USE noncollin_module, ONLY: npol
    !
    ALLOCATE (posi_s(3, dffts%nnr))
    ALLOCATE (posi_d(3, dfftp%nnr))
    !
    ALLOCATE (e_init_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_prev_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_next_evc(npwx*npol, nbnd, nks))
    ALLOCATE (e_curr_evc(npwx*npol, nbnd, nks))
    !
    ALLOCATE (e_old_rho%of_r(dfftp%nnr, nspin))
    ALLOCATE (e_old_rho%of_g(ngm, nspin))
    !
    ALLOCATE (e_curr_vrs(dffts%nnr, nspin))
  END SUBROUTINE e_wvfct_allocate
  ! ==================================================
  !> Ref1) Modules/makov_payne.f90
  !> Ref2) Modules/compute_dipole.f90
  SUBROUTINE e_posi_init()
    USE io_global, ONLY: stdout
    USE fft_base, ONLY: dfftp, dffts
    USE fft_types, ONLY: fft_index_to_3d
    USE cell_base, ONLY: at
    USE ions_base, ONLY: nsp, nat, tau, ityp, zv
    IMPLICIT NONE
    INTEGER::iat, iir, nnr, ipol
    INTEGER::idx, jdx, kdx
    LOGICAL::offrange
    REAL(DP)::inv_nr1, inv_nr2, inv_nr3
    REAL(DP)::zv_tot, zv_center(3), position(3)
    !
    zv_tot = 0.0_DP
    DO iat = 1, nat
      zv_tot = zv_tot + zv(ityp(iat))
      zv_center(:) = zv_center(:) + tau(:, iat)*zv(ityp(iat))
    END DO
    WRITE (stdout, '(5x,"zv_center: ",3F12.7)') zv_center

    !... smooth grid
    inv_nr1 = 1.0_DP/DBLE(dffts%nr1)
    inv_nr2 = 1.0_DP/DBLE(dffts%nr2)
    inv_nr3 = 1.0_DP/DBLE(dffts%nr3)
    nnr = MIN(dffts%nnr, dffts%nr1x*dffts%my_nr2p*dffts%my_nr3p)
    DO iir = 1, nnr
      CALL fft_index_to_3d(iir, dfftp, idx, jdx, kdx, offrange)
      IF (offrange) CYCLE
      DO ipol = 1, 3
        position(ipol) = DBLE(idx)*inv_nr1*at(ipol, 1) + &
                         DBLE(jdx)*inv_nr2*at(ipol, 2) + &
                         DBLE(kdx)*inv_nr3*at(ipol, 3)
      END DO
      posi_s(1:3, iir) = position(1:3) - zv_center(1:3)
    END DO

    !... dense grid
    inv_nr1 = 1.0_DP/DBLE(dfftp%nr1)
    inv_nr2 = 1.0_DP/DBLE(dfftp%nr2)
    inv_nr3 = 1.0_DP/DBLE(dfftp%nr3)
    nnr = MIN(dfftp%nnr, dfftp%nr1x*dfftp%my_nr2p*dfftp%my_nr3p)
    DO iir = 1, nnr
      CALL fft_index_to_3d(iir, dfftp, idx, jdx, kdx, offrange)
      IF (offrange) CYCLE
      DO ipol = 1, 3
        position(ipol) = DBLE(idx)*inv_nr1*at(ipol, 1) + &
                         DBLE(jdx)*inv_nr2*at(ipol, 2) + &
                         DBLE(kdx)*inv_nr3*at(ipol, 3)
      END DO
      posi_d(1:3, iir) = position(1:3) - zv_center(1:3)
    END DO
  CONTAINS
    SUBROUTINE e_calc_posi(dfftx, posi_x)
      USE fft_types, ONLY: fft_type_descriptor
      TYPE(fft_type_descriptor), INTENT(IN) ::  dfftx
      REAL(DP), INTENT(IN) :: posi_x(3, dfftx%nnr)

    END SUBROUTINE e_calc_posi
  END SUBROUTINE e_posi_init
  ! ==================================================
  SUBROUTINE e_rho_init()
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: diropn, iunwfc, nwordwfc, tmp_dir
    USE klist, ONLY: nks
    INTEGER, EXTERNAL:: find_free_unit
    INTEGER::ik
    LOGICAL::exst
    !
    CALL e_wvfct_allocate()
    CALL e_posi_init()

    ! Calculated wavefunctions read from file
    ! Ref) PW/src/c_bands.f90
    iunwfc = find_free_unit()
    CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
    DO ik = 1, nks
      CALL get_buffer(e_init_evc(:, :, ik), nwordwfc, iunwfc, ik)
    END DO
    e_curr_evc = e_init_evc
    e_next_evc = e_init_evc
    !
    CALL e_update_rho()
    e_old_rho%of_r = e_new_rho%of_r
    e_old_rho%of_g = e_new_rho%of_g
  END SUBROUTINE e_rho_init
  SUBROUTINE e_read_wfc()
    USE io_files, ONLY: restart_dir, prefix_ => prefix
    USE pw_restart_new, ONLY: read_collected_wfc
    USE klist, ONLY: nks
    USE i_var, ONLY: idx_time
    INTEGER::iks
    CHARACTER(LEN=256)::prefix, step_char, dirname

    WRITE (step_char, '(I0)') idx_time
    prefix = prefix_
    prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
    dirname = restart_dir()
    prefix_ = prefix
    DO iks = 1, nks
      CALL read_collected_wfc(dirname, iks, e_next_evc(:, :, iks))
    END DO
  END SUBROUTINE e_read_wfc
END MODULE e_wvfct
