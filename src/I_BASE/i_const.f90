!@ brief constants for ipard program
!@ file i_const.f90
!@ author Younghun Kim & Jeongwoo Kim
!@ date 2025-05-20
MODULE i_const
  USE kinds, ONLY: DP
  USE constants, ONLY: H_PLANCK_SI, tpi, RYDBERG_SI, C_SI, &
                       BOHR_RADIUS_SI, BOHR_RADIUS_ANGS, &
                       ELECTRON_SI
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
  ! ... time
  REAL(DP), PARAMETER::RY_SEC = H_PLANCK_SI/tpi/RYDBERG_SI
  REAL(DP), PARAMETER::RY_FS = RY_SEC*1.0E+15_DP
  REAL(DP), PARAMETER::FS_RY = 1.0_DP/RY_FS

  ! speed of light
  REAL(DP), PARAMETER::C_RY = C_SI/BOHR_RADIUS_SI*RY_SEC

  ! E-field
  REAL(DP)::E_ry2si = RYDBERG_SI & ! energy
             /(ELECTRON_SI/e1) & ! charge
             /BOHR_RADIUS_ANGS ! length
END MODULE i_const
