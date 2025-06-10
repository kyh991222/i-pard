MODULE e_scf
  USE kinds, ONLY: DP
  IMPLICIT NONE
  ! ... wavefunctions
  COMPLEX(DP), ALLOCATABLE::e_old_evc(:, :, :)
  !< old (current time step) wavefunctions. \n
  !< size (npwx*npol, nbnd, nks)
  COMPLEX(DP), ALLOCATABLE::e_new_evc(:, :, :)
  !< new (next time step) wavefunctions. \n
  !< size (npwx*npol, nbnd, nks)

  ! ... charge density
  REAL(DP)::e_charge
  REAL(DP), ALLOCATABLE::e_old_rho_r(:, :)
  !< old (previous hamiltonian step) charge density in r-space. \n
  !< size (dfftp%nnr, nspin)
  REAL(DP), ALLOCATABLE::e_new_rho_r(:, :)
  !< new (current hamiltonian step) charge density in r-space. \n
  !< size (dfftp%nnr, nspin)
  COMPLEX(DP), ALLOCATABLE::e_old_rho_g(:, :)
  !< old (previous hamiltonian step) charge density in g-space. \n
  !< size (ngm, nspin)
  COMPLEX(DP), ALLOCATABLE::e_new_rho_g(:, :)
  !< new (current hamiltonian step) charge density in g-space. \n
  !< size (ngm, nspin)

  ! ... potential
  REAL(DP), ALLOCATABLE::e_old_vrs(:, :)
  !< old (current time step) tot. pot. in R-space. \n
  !< size (dffts%nnr, nspin)
  REAL(DP), ALLOCATABLE::e_new_vrs(:, :)
  !< new (next time step) tot. pot. in R-space. \n
  !< size (dffts%nnr, nspin)
END MODULE e_scf
