MODULE e_wfc
  USE kinds, ONLY: DP
  IMPLICIT NONE
  COMPLEX(DP), ALLOCATABLE::e_cur_evc(:, :, :)
  !< current wavefunctions in the PW basis set. \n
  !< size (npwx*npol, nbnd, nks) \n
  COMPLEX(DP), ALLOCATABLE::e_next_evc(:, :, :)
  !< next wavefunctions in the PW basis set. \n
  !< size (npwx*npol, nbnd, nks) \n
END MODULE e_wfc
