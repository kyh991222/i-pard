!@ brief constants for ipad program
!@ file i_const.f90
!@ author Younghun Kim & Jeongwoo Kim
!@ date 2025-05-20
MODULE i_const
  USE kinds, ONLY: DP
  IMPLICIT NONE
  ! ... constants
  COMPLEX(DP), PARAMETER::ZERO_DCMPLX = DCMPLX(0.0D0, 0.0D0)
  COMPLEX(DP), PARAMETER::ONE_DCMPLX = DCMPLX(1.0D0, 0.0D0)

  !
  REAL(DP), PARAMETER::SOL = 137.03599911D0
  REAL(DP), PARAMETER::ALPHA = 1.0D0/sol

  ! ... time
  REAL(DP), PARAMETER::RY2AS = 4.837768653D+1
  REAL(DP), PARAMETER::AS2RY = 1/RY2AS

END MODULE i_const
