!@ brief constants for ipard program
!@ file i_const.f90
!@ author Younghun Kim & Jeongwoo Kim
!@ date 2025-05-20
MODULE i_const
  USE kinds, ONLY: DP
  USE constants, ONLY: ELECTRON_SI, RYDBERG_SI, BOHR_RADIUS_ANGS
  IMPLICIT NONE
  ! ... constants
  COMPLEX(DP), PARAMETER::ZERO_DCMPLX = DCMPLX(0.0_DP, 0.0_DP)
  COMPLEX(DP), PARAMETER::ONE_DCMPLX = DCMPLX(1.0_DP, 0.0_DP)
  COMPLEX(DP), PARAMETER::zi = DCMPLX(0.0_DP, 1.0_DP)

  !
  REAL(DP), PARAMETER::e1 = SQRT(2.0_DP)
  REAL(DP), PARAMETER::m_inv = 2.0_DP
  !< inverse mass of electron in Rydberg atomic unit
  REAL(DP), PARAMETER::m_e = 1.0_DP/m_inv
  !< mass of electron in Rydberg atomic unit
  !
  REAL(DP), PARAMETER::SOL = 137.035999177_DP
  !< c/2 (in Ryd. unit)
  REAL(DP), PARAMETER::ALPHA = 1.0_DP/SOL
  !< fine-structure constant
  !< alpha = e^2/(hbar*c) = 1/137.035 999 177(21) （codata 2022）

  ! ... time
  REAL(DP), PARAMETER::RY2FS = 4.837768653E-2_DP
  REAL(DP), PARAMETER::FS2RY = 1.0_DP/RY2FS

  REAL(DP)::E_ry2si = RYDBERG_SI & ! energy
             /(ELECTRON_SI/e1) & ! charge
             /BOHR_RADIUS_ANGS ! length
END MODULE i_const
