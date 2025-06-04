MODULE e_scf
  USE kinds, ONLY: DP
  IMPLICIT NONE
  ! ... charge density
  REAL(DP)::e_charge
  REAL(DP), ALLOCATABLE, TARGET::e_rho_r(:, :, :)
  !< charge density in r-space. \n
  !< size (dfftp%nnr, nspin, 2) \n
  !< 1: current time step. \n
  !< 2: next time step.
  COMPLEX(DP), ALLOCATABLE::e_rho_g(:, :, :)
  !< charge density in g-space. \n
  !< size (ngm, nspin, 2) \n
  !< 1: current time step. \n
  !< 2: next time step.

  ! ... potential
  REAL(DP), ALLOCATABLE::e_vrs(:, :, :)
  !< tot. pot. in R-space. \n
  !< size (dfftp%nnr, nspin, 2) \n
  !< 1: current time step. \n
  !< 2: next time step.
END MODULE e_scf
