MODULE e_wfc
  USE kinds, ONLY: DP
  IMPLICIT NONE
  COMPLEX(DP), ALLOCATABLE, TARGET :: e_evc(:, :, :, :)
  !< wavefunctions in the PW basis set. \n
  !< size (npwx*npol, nbnd, nks, 2) \n
  !< 1: current time step. \n
  !< 2: next time step.
END MODULE e_wfc
