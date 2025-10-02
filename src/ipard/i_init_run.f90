SUBROUTINE i_init_run()
  USE force_mod, ONLY: force_new => force
  USE i_io, ONLY: i_write_energy
  USE e_motion, ONLY: lmotion, e_write_ekin
  USE i_var, ONLY: force_old => force
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_write_energy()
  IF (lmotion) THEN
    CALL e_write_ekin()
    CALL e_forces()
    force_old(:, :) = force_new(:, :)
  END IF
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
