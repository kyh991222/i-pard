SUBROUTINE i_iter_start()
  USE control_flags, ONLY: lmd
  USE i_var, ONLY: dt, idx_time, curtime
  USE e_scf, ONLY: e_prev_evc, e_curr_evc, e_next_evc, &
                   e_curr_vrs, e_next_vrs
  USE e_motion, ONLY: e_move_ions
  IMPLICIT NONE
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
  USE i_var, ONLY: curtime
  USE e_motion, ONLY: e_write_ekin, velocity
  IMPLICIT NONE
  REAL(DP), EXTERNAL::get_clock
  CALL start_clock('i_iter_end')
  WRITE (stdout, *)

  CALL i_write_energy()
  CALL i_write_wfc()
  IF (lmd) CALL e_write_ekin()

  WRITE (stdout, 211) 'current time', curtime, 'fs'
  WRITE (stdout, 212) 'elapsed time', get_clock('ipard'), 'secs'
  WRITE (stdout, *) '=================================================='
  CALL stop_clock('i_iter_end')
  CALL i_check_if_stop()
211 FORMAT(5X, A12, ":", F18.10, ' ', A2)
212 FORMAT(5X, A12, ":", F18.2, ' ', A4)
END SUBROUTINE i_iter_end
