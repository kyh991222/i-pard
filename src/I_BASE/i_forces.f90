SUBROUTINE i_force_int(force)
  !> Intended to compute the internal forces acting on ions.
  !> Net internal forces will be 0 to preserve the system.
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
  USE i_vp, ONLY: i_force_vp
  IMPLICIT NONE
  REAL(DP), INTENT(INOUT) :: force(3, nat)
  !
  CALL i_force_vp(force)
END SUBROUTINE i_force_ext
