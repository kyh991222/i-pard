MODULE p_io
  USE io_files, ONLY: ionode
  USE p_io_param
  IMPLICIT NONE
  PRIVATE
  !
  PUBLIC::p_io_open, p_io_close
  PUBLIC::p_write_energy, p_write_ekin, p_write_wfc
CONTAINS
  !> TODO: IO files.
  SUBROUTINE p_io_open()
    USE e_motion, ONLY: lmotion
    IF (.NOT. ionode) RETURN
    !
    OPEN (iunetot, file=file_etot)
    WRITE (iunetot, 42914) 'etot(eV)', 'hartree', 'XC', 'ewald', 'eigen sum', '[hubbard]', '[paw]'
    ! OPEN (iuneigen, file=file_eigen)
    ! WRITE (iuneigen, 42915) 'eigenvalues(eV)'
    IF (lmotion) THEN
      OPEN (iunesum, file=file_esum)
      WRITE (iunesum, 42914) 'etot+ekin(eV)', 'etot', 'ekin', 'temper.(K)'
      OPEN (iunpos, file=file_pos)
      WRITE (iunpos, 42915) 'XYZs(Angstrom)'
    END IF
42914 FORMAT('#    time(fs)', 99(1X, A18))
42915 FORMAT('#    time(fs)', 3X, A)
  END SUBROUTINE p_io_open
  !
  SUBROUTINE p_io_close()
    USE e_motion, ONLY: lmotion
    USE p_current, ONLY: lcurrent
    USE p_angular, ONLY: p_angular_close
    IF (.NOT. ionode) RETURN
    !
    CLOSE (iunetot)
    ! CLOSE (iuneigen)
    IF (lmotion) THEN
      CLOSE (iunesum)
      CLOSE (iunpos)
    END IF
    IF (lcurrent) THEN
      CLOSE (iuncurrent)
    END IF
    CALL p_angular_close()
  END SUBROUTINE p_io_close
  ! ==============================
  SUBROUTINE p_write_energy()
    USE constants, ONLY: RYtoEV
    USE io_files, ONLY: ionode, stdout
    USE ldau, ONLY: eth
    USE p_io_param, ONLY: iunetot
    USE p_var, ONLY: idx_time, curtime
    USE e_scf, ONLY: e_charge
    USE ener, ONLY: etot, ehart, etxc, ewld, eband, deband, epaw
    ! tmp
    USE e_io_input, ONLY: e_set_prefix
    USE io_files, ONLY: prefix_ => prefix
    !
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    CALL p_etot()
    !tmp
    CALL e_set_prefix(idx_time)
    IF (lwrite_eigen) &
      CALL i_write_eigen(iuneigen, "eigen_"//TRIM(prefix_)//".dat")
    !
    IF (.NOT. ionode) RETURN
211 FORMAT(5X, A14, ":", F18.10, ' ', A2)
    WRITE (stdout, 211) "- charge      ", e_charge
    WRITE (stdout, 211) "- Total energy", etot, "Ry"
2592 FORMAT(F14.6, 9999(1X, F18.10))
    WRITE (iunetot, 2592) curtime, etot*RYtoEV, ehart*RYtoEV, etxc*RYtoEV, &
      ewld*RYtoEV, (eband + deband)*RYtoEV, eth*RYtoEV, epaw*RYtoEV
  END SUBROUTINE p_write_energy
  ! ================================================== !
  SUBROUTINE p_write_ekin()
    USE kinds, ONLY: DP
    USE constants, ONLY: RYtoEV, ry_to_kelvin, BOHR_RADIUS_ANGS
    USE io_files, ONLY: ionode
    USE ions_base, ONLY: nat, tau
    USE cell_base, ONLY: alat
    USE ener, ONLY: etot
    USE e_motion, ONLY: lmotion, mass, e_velo
    USE p_io_param, ONLY: energy_step, iunesum, iunpos
    USE p_var, ONLY: idx_time, curtime
    INTEGER::iat
    REAL(DP)::ekin, tau_tmp(3, nat), temp_new
    IF (.NOT. lmotion) RETURN
    IF (MOD(idx_time, energy_step) /= 0) RETURN
    ekin = 0.5_DP*SUM(mass(1:nat)*SUM(e_velo(:, 1:nat)**2, dim=1)) &
           *alat**2 ! 0.5 m v^2
    temp_new = ekin*ry_to_kelvin
    tau_tmp = tau*alat*BOHR_RADIUS_ANGS
    IF (ionode) THEN
      WRITE (iunesum, 2592) curtime, &
        (ekin + etot)*RYtoEV, etot*RYtoEV, ekin*RYtoEV, temp_new
      WRITE (iunpos, 2593) curtime, (tau_tmp(:, iat), iat=1, nat)
    END IF

2592 FORMAT(F14.6, 99(1X, F18.10))
2593 FORMAT(F14.6, 9999(F18.10, 1X))
  END SUBROUTINE p_write_ekin
  ! ================================================== !
  SUBROUTINE p_write_wfc()
    USE buffers, ONLY: save_buffer
    USE io_files, ONLY: prefix_ => prefix
    USE input_parameters, ONLY: prefix
    !
    USE e_io_input, ONLY: e_set_prefix
    USE p_var, ONLY: idx_time
    CHARACTER(LEN=256)::step_char
    IF (MOD(idx_time, wfc_step) /= 0) RETURN
    CALL start_clock('i_write_wfc')
    !
    ! new dir
    CALL e_set_prefix(idx_time)
    ! save wfc
    CALL e_punch("all")

    CALL p_io_save()
    CALL stop_clock('i_write_wfc')
  END SUBROUTINE p_write_wfc
  !> TODO: save restart info. to xml
  SUBROUTINE p_io_save()
  END SUBROUTINE p_io_save
END MODULE p_io
