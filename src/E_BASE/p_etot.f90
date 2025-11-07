SUBROUTINE e_write_ener_info()
  USE constants, ONLY: RYtoEV
  USE io_files, ONLY: ionode, stdout
  USE ldau, ONLY: eth
  USE i_io_param, ONLY: iunetot, iuneigen
  USE i_var, ONLY: curtime
  CALL e_etot()
  !
  ! CALL i_write_eigen()
  IF (.NOT. ionode) RETURN
211 FORMAT(7X, A12, ":", F18.10, ' ', A2)
  WRITE (stdout, 211) "charge      ", e_charge
  WRITE (stdout, 211) "Total energy", etot, "Ry"
2592 FORMAT(F14.6, 9999(1X, F18.10))
  WRITE (iunetot, 2592) curtime, etot*RYtoEV, ehart*RYtoEV, etxc*RYtoEV, &
    ewld*RYtoEV, (eband + deband)*RYtoEV, eth*RYtoEV, epaw*RYtoEV
END SUBROUTINE e_write_ener_info
