!@ brief constants for ipard program
!@ file i_const.f90
!@ author Younghun Kim & Jeongwoo Kim
!@ date 2025-05-20
MODULE i_const
  USE kinds, ONLY: DP
  IMPLICIT NONE
  ! ... constants
  COMPLEX(DP), PARAMETER::ZERO_DCMPLX = DCMPLX(0.0_DP, 0.0_DP)
  COMPLEX(DP), PARAMETER::ONE_DCMPLX = DCMPLX(1.0_DP, 0.0_DP)

  !
  REAL(DP), PARAMETER::SOL = 137.03599911_DP
  REAL(DP), PARAMETER::ALPHA = 1.0_DP/sol

  ! ... time
  REAL(DP), PARAMETER::RY2FS = 4.837768653E-2_DP
  REAL(DP), PARAMETER::FS2RY = 1.0_DP/RY2FS

END MODULE i_const
