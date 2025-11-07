MODULE e_wave
  USE kinds, ONLY: DP
  USE scf, ONLY: scf_type
  USE e_scf, ONLY: e_new_rho => e_rho, &
                   e_next_vrs => e_vrs
  USE e_wvfct, ONLY: e_next_evc => e_evc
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

  ! ... charge density (next time step)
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

  PRIVATE::e_wvfct_allocate
CONTAINS
  SUBROUTINE e_wvfct_allocate()
    USE fft_base, ONLY: dfftp, dffts
    USE klist, ONLY: nks
    USE gvect, ONLY: ngm
    USE wvfct, ONLY: npwx, nbnd
    USE lsda_mod, ONLY: nspin
    USE noncollin_module, ONLY: npol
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
  !
  SUBROUTINE e_wvfct_deallocate()
    DEALLOCATE (e_init_evc)
    DEALLOCATE (e_prev_evc)
    DEALLOCATE (e_next_evc)
    DEALLOCATE (e_curr_evc)
    DEALLOCATE (e_old_rho%of_r)
    DEALLOCATE (e_old_rho%of_g)
    DEALLOCATE (e_curr_vrs)
    DEALLOCATE (e_next_vrs)
  END SUBROUTINE e_wvfct_deallocate
  ! ==================================================
  SUBROUTINE e_rho_init()
    USE buffers, ONLY: get_buffer
    USE io_files, ONLY: diropn
    USE i_var, ONLY: idx_time
    USE e_wvfct, ONLY: e_read_wfcs
    USE e_scf, ONLY: e_update_vrs
    INTEGER, EXTERNAL:: find_free_unit
    !
    CALL e_wvfct_allocate()

    CALL e_read_wfcs(idx_time)
    e_init_evc = e_next_evc
    e_curr_evc = e_next_evc
    !
    CALL e_update_vrs()
    e_old_rho%of_r = e_new_rho%of_r
    e_old_rho%of_g = e_new_rho%of_g
  END SUBROUTINE e_rho_init
END MODULE e_wave
