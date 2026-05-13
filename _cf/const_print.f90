PROGRAM const_print
  USE constants
  IMPLICIT NONE
  WRITE (*, *) '# Mathematical constants:'
  CALL datas('tpi:', tpi)
  CALL datas('fpi:', fpi)
  CALL datas('sqrtpm1:', sqrtpm1)

  WRITE (*, *) '# Physical constants (SI):'
  CALL datas('RYDBERG_SI:', RYDBERG_SI)
  CALL datas('MONOUGHT_SI:', MUNOUGHT_SI)
  CALL datas('EPSNOUGHT_SI:', EPSNOUGHT_SI)

  WRITE (*, *) '# Physical constants (atomic units):'
  CALL datas('K_BOLTZMANN_AU:', K_BOLTZMANN_AU)
  CALL datas('K_BOLTZMANN_RY:', K_BOLTZMANN_RY)

  WRITE (*, *) '# Unit conversion factors:'
  WRITE (*, *) '## Unit conversion factors: energy and masses:'
  CALL datas('AUTOEV:', AUTOEV)
  CALL datas('RYTOEV:', RYTOEV)
  CALL datas('AMU_AU:', AMU_AU)
  CALL datas('AMU_RY:', AMU_RY)
  WRITE (*, *) '## Unit conversion factors: atomic unit of time:'
  CALL datas('AU_SEC:', AU_SEC)
  CALL datas('AU_PS:', AU_PS)
  WRITE (*, *) '## Unit conversion factors: pressure:'
  CALL datas('AU_GPA:', AU_GPA)
  CALL datas('RY_KBAR:', RY_KBAR)
  WRITE (*, *) '## Unit conversion factors:'
  CALL datas('DEBYE_SI:', DEBYE_SI)
  CALL datas('AU_DEBYE:', AU_DEBYE)
  CALL datas('eV_to_kelvin:', eV_to_kelvin)
  CALL datas('ry_to_kelvin:', ry_to_kelvin)
  WRITE (*, *) '## Unit conversion factors: Energy to wavelength:'
  CALL datas('EVTONM:', EVTONM)
  CALL datas('RYTONM:', RYTONM)

  WRITE (*, *) '# Speed of light in atomic units:'
  CALL datas('C_AU:', C_AU)

  WRITE (*, *) '# COMPATIBILITY:'
  CALL datas('ANGSTROM_AU:', ANGSTROM_AU)
  CALL datas('RY_TO_THZ:', RY_TO_THZ)
  CALL datas('RY_TO_CMM1:', RY_TO_CMM1)
CONTAINS
  SUBROUTINE datas(msg, val)
    USE kinds, ONLY: DP
    CHARACTER(LEN=*), INTENT(IN)::msg
    REAL(DP), INTENT(IN)::val
    WRITE (*, 100) msg, val
100 FORMAT('-', A18, G24.17)
  END SUBROUTINE datas
END PROGRAM const_print
