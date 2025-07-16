SUBROUTINE i_iter_start()
  USE control_flags, ONLY: lmd
  USE io_files, ONLY: stdout
  USE i_var, ONLY: dt, idx_time, curtime
  USE e_wvfct, ONLY: e_prev_evc, e_curr_evc, e_next_evc, &
                     e_curr_vrs, e_next_vrs
  USE e_motion, ONLY: e_move_ions
  IMPLICIT NONE
  WRITE (stdout, *) '=================================================='
  WRITE (stdout, '(5X, "Time step   :",I8)') idx_time
  curtime = dt*idx_time
  e_prev_evc = e_curr_evc
  e_curr_evc = e_next_evc
  e_curr_vrs = e_next_vrs
  IF (lmd) THEN
    CALL e_move_ions()
    CALL e_update_rho()
  END IF
END SUBROUTINE i_iter_start
! ==================================================
SUBROUTINE i_iter_end()
  USE constants, ONLY: DP
  USE io_global, ONLY: stdout
  USE control_flags, ONLY: lmd
  USE i_io, ONLY: i_write_energy, i_write_wfc
  USE e_motion, ONLY: e_write_ekin
  IMPLICIT NONE
  REAL(DP), EXTERNAL::get_clock
  CALL start_clock('i_iter_end')
  WRITE (stdout, *)

  CALL i_write_energy()
  CALL i_write_wfc()
  IF (lmd) CALL e_write_ekin()

  WRITE (stdout, 212) 'elapsed time', get_clock('ipard'), 'secs'
  CALL stop_clock('i_iter_end')
  CALL i_check_if_stop()
212 FORMAT(5X, A12, ":", F18.2, ' ', A4)
END SUBROUTINE i_iter_end
