SUBROUTINE i_init_run()
  USE i_io, ONLY: i_write_energy
  USE force_mod, ONLY: force_new => force
  USE i_var, ONLY: dt_ry, force_old => force
  USE e_motion, ONLY: lmotion, e_write_ekin
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_write_energy()

  IF (lmotion) THEN
    CALL e_forces()
    force_old = force_new
    CALL e_write_ekin()
  END IF
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
