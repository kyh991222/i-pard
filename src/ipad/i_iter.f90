SUBROUTINE i_iter_start()
  USE i_var, ONLY: dt, idx_time, curtime
  USE e_scf, ONLY: e_prev_evc, e_curr_evc, e_next_evc, &
                   e_curr_vrs, e_next_vrs
  IMPLICIT NONE
  curtime = dt*idx_time
  e_prev_evc = e_curr_evc
  e_curr_evc = e_next_evc
  e_curr_vrs = e_next_vrs
END SUBROUTINE i_iter_start
! ==================================================
SUBROUTINE i_iter_end()
  USE i_io, ONLY: i_write_energy, i_write_wfc
  IMPLICIT NONE
  CALL i_write_energy()
  CALL i_write_wfc()
  CALL i_check_if_stop()
END SUBROUTINE i_iter_end
