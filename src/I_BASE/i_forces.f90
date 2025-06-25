SUBROUTINE i_force_int(force)
  !> Intended to compute the internal forces acting on ions.
  USE kinds, ONLY: DP
  USE ions_base, ONLY: nat
  IMPLICIT NONE
  REAL(DP), INTENT(INOUT) :: force(3, nat)
  !
  !> TODO
END SUBROUTINE i_force_int
! ==================================================
SUBROUTINE i_force_ext(force)
  !> Intended to compute the external forces acting on ions.
  USE kinds, ONLY: DP
  USE ions_base, ONLY: nat
  IMPLICIT NONE
  REAL(DP), INTENT(INOUT) :: force(3, nat)
  !
  !> TODO
END SUBROUTINE i_force_ext
