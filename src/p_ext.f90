SUBROUTINE p_Eext_setup()
  USE kinds, ONLY: DP
  USE io_files, ONLY: ionode
  USE i_const, ONLY: E_ry2si, BOHR_RADIUS_ANGS
  USE p_var, ONLY: idx_time, nstart, nmax, dt
  USE e_posi, ONLY: e_posi_init
  USE i_gauge_vel, ONLY: lEext, field_type, E_amp, E_current, vec_pot, &
                         i_Eext_setup, i_Eext_calc
  IMPLICIT NONE
  INTEGER::iunEfield
  INTEGER, EXTERNAL::find_free_unit
  CALL i_Eext_setup()
  IF (ionode .AND. (field_type /= 0)) THEN
    E_amp = E_amp*E_ry2si

    iunEfield = find_free_unit()
    OPEN (unit=iunEfield, file='Efield.dat')
    WRITE (iunEfield, '(A)') '# Time(fs)   E_x,y,z(V/Angstrom), A_x,y,z(V)'

    DO idx_time = nstart, nmax
      CALL i_Eext_calc(0.0_DP)
      WRITE (iunEfield, '(F10.4,6F15.6)') idx_time*dt, E_current, &
        vec_pot*BOHR_RADIUS_ANGS !< c*t from ry to angstrom
    END DO

    idx_time = nstart
    E_current = 0.0_DP
    vec_pot = 0.0_DP

    CLOSE (iunEfield)
    E_amp = E_amp/E_ry2si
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

