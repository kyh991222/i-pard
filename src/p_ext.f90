SUBROUTINE p_Eext_setup()
  USE kinds, ONLY: DP
  USE io_files, ONLY: ionode
  USE i_const, ONLY: E_ry2si, BOHR_RADIUS_ANGS
  USE p_var, ONLY: idx_time, nstart, nmax, dt
  USE p_io_param, ONLY: iunefield2 => iunEfield
  USE e_posi, ONLY: e_posi_init
  USE i_gauge_vel, ONLY: lEext, field_type, E_amp, E_current, vec_pot, &
                         i_Eext_setup
  IMPLICIT NONE
  INTEGER::iunEfield1
  INTEGER, EXTERNAL::find_free_unit
  CALL i_Eext_setup()
  IF (ionode .AND. lEext) THEN
    E_amp = E_amp*E_ry2si

    iunEfield1 = find_free_unit()
    OPEN (unit=iunEfield1, file='Efield.dat')
    WRITE (iunEfield1, '(A)') '# Time(fs)   E_x,y,z(V/Angstrom), A_x,y,z(V)'
    ! FIXME: not req. feature
    ! OPEN (unit=iunefield2, file='Efield2.dat')
    ! WRITE (iunEfield2, '(A)') '# Time(fs)   E_x,y,z(V/Angstrom), A_x,y,z(V)'

    DO idx_time = nstart, nmax
      CALL p_Eext_calc(0.0_DP)
      WRITE (iunEfield1, '(F10.4,6F15.6)') idx_time*dt, E_current, &
        vec_pot*BOHR_RADIUS_ANGS !< c*t from ry to angstrom
    END DO

    idx_time = nstart
    E_current = 0.0_DP
    vec_pot = 0.0_DP

    CLOSE (iunEfield1)
    E_amp = E_amp/E_ry2si
    !
  END IF
  IF (lEext) CALL e_posi_init()
END SUBROUTINE p_Eext_setup

SUBROUTINE p_Eext_calc(shift)
  USE kinds, ONLY: DP
  USE p_var, ONLY: idx_time, dt_ry
  USE i_gauge_vel, ONLY: i_Eext_calc
  IMPLICIT NONE
  REAL(DP), INTENT(IN)::shift
  REAL(DP)::cur_time_ry
  cur_time_ry = (idx_time + shift)*dt_ry
  CALL i_Eext_calc(cur_time_ry)
END SUBROUTINE p_Eext_calc

SUBROUTINE p_Eext_print(shift)
  USE kinds, ONLY: DP
  USE constants, ONLY: BOHR_RADIUS_ANGS
  USE io_files, ONLY: ionode
  USE i_const, ONLY: E_ry2si, RY_FS
  USE p_var, ONLY: idx_time, dt_ry
  USE p_io_param, ONLY: iunEfield
  USE i_gauge_vel, ONLY: E_current, vec_pot
  IMPLICIT NONE
  REAL(DP), INTENT(IN)::shift
  REAL(DP)::cur_time_ry
  IF (.NOT. ionode) RETURN
  cur_time_ry = (idx_time + shift)*dt_ry
  WRITE (iunEfield, '(F10.4,6F15.6)') cur_time_ry*RY_FS, &
    E_current*E_ry2si, vec_pot*E_ry2si*BOHR_RADIUS_ANGS
END SUBROUTINE p_Eext_print
