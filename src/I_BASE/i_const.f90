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
  REAL(DP), PARAMETER::ALPHA = 1.0_DP/sol

  ! ... time
  REAL(DP), PARAMETER::RY2FS = 4.837768653D-2
  REAL(DP), PARAMETER::FS2RY = 1.0_DP/RY2FS

END MODULE i_const
