MODULE p_wvfct
  USE kinds, ONLY: DP
  USE scf, ONLY: scf_type
  USE e_scf, ONLY: p_new_rho => e_rho, &
                   p_next_vrs => e_vrs
  USE e_wvfct, ONLY: p_next_evc => e_evc
  IMPLICIT NONE
  SAVE
  ! ... wavefunctions
  COMPLEX(DP), ALLOCATABLE::p_init_evc(:, :, :)
  !< initial (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::p_prev_evc(:, :, :)
  !< previous (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::p_curr_evc(:, :, :)
  !< current (time step) wavefunctions. \
  !< size (npwx*npol, nbnd, nks)
  PUBLIC::p_next_evc

  ! ... charge density (next time step)
  TYPE(scf_type)::p_old_rho
  !< old (previous hamiltonian step) charge density
  PUBLIC::p_new_rho
  !< new (current hamiltonian step) charge density

  ! ... potential
  REAL(DP), ALLOCATABLE::p_curr_vrs(:, :)
  !< current (time step) tot. pot. in R-space. \
  !< size (dffts%nnr, nspin)
  PUBLIC::p_next_vrs
  !< next (time step) tot. pot. in R-space. \
  !< size (dffts%nnr, nspin)

  PRIVATE::p_wvfct_allocate
CONTAINS
  SUBROUTINE p_wvfct_allocate()
    USE fft_base, ONLY: dfftp, dffts
    USE klist, ONLY: nks
    USE gvect, ONLY: ngm
    USE wvfct, ONLY: npwx, nbnd
    USE lsda_mod, ONLY: nspin
    USE noncollin_module, ONLY: npol
    !
    IF (.NOT. ALLOCATED(p_init_evc)) ALLOCATE (p_init_evc(npwx*npol, nbnd, nks))
    IF (.NOT. ALLOCATED(p_prev_evc)) ALLOCATE (p_prev_evc(npwx*npol, nbnd, nks))
    IF (.NOT. ALLOCATED(p_next_evc)) ALLOCATE (p_next_evc(npwx*npol, nbnd, nks))
    IF (.NOT. ALLOCATED(p_curr_evc)) ALLOCATE (p_curr_evc(npwx*npol, nbnd, nks))
    !
    IF (.NOT. ALLOCATED(p_old_rho%of_r)) ALLOCATE (p_old_rho%of_r(dfftp%nnr, nspin))
    IF (.NOT. ALLOCATED(p_old_rho%of_g)) ALLOCATE (p_old_rho%of_g(ngm, nspin))
    !
    IF (.NOT. ALLOCATED(p_curr_vrs)) ALLOCATE (p_curr_vrs(dffts%nnr, nspin))
  END SUBROUTINE p_wvfct_allocate
  !
  SUBROUTINE p_wvfct_deallocate()
    DEALLOCATE (p_init_evc)
    DEALLOCATE (p_prev_evc)
    DEALLOCATE (p_next_evc)
    DEALLOCATE (p_curr_evc)
    DEALLOCATE (p_old_rho%of_r)
    DEALLOCATE (p_old_rho%of_g)
    DEALLOCATE (p_curr_vrs)
    DEALLOCATE (p_next_vrs)
  END SUBROUTINE p_wvfct_deallocate
  ! ==================================================
  SUBROUTINE p_rho_setup()
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: diropn, stdout
    USE p_var, ONLY: idx_time
    USE e_wvfct, ONLY: e_read_wfcs
    USE e_scf, ONLY: e_charge, e_update_vrs
    INTEGER, EXTERNAL:: find_free_unit
    !
    WRITE (stdout, '(5X,A)') "Initializing WFCs and charge density"
    CALL p_wvfct_allocate()

    WRITE (stdout, '(5X,A)') "- Reading WFCs..."
    CALL e_read_wfcs(idx_time)
    p_init_evc = p_next_evc
    p_curr_evc = p_next_evc
    !
    WRITE (stdout, '(5X,A)') "- Initializing charge density..."
    ! FIXME: no reason to call e_update_vrs here.
    ! read_file_new gets the charge density from file, so we do not need to call e_update_vrs here.
    ! CALL e_update_vrs()
    ! read_file_new save variables locally.
    ! call e_v_of_rho to calculate ehart, etxc, vtxc, etotefield, charge
    CALL e_v_of_rho(e_charge)
    p_old_rho%of_r = p_new_rho%of_r
    p_old_rho%of_g = p_new_rho%of_g
  END SUBROUTINE p_rho_setup
END MODULE p_wvfct
