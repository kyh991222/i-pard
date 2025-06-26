SUBROUTINE i_init_run()
  USE control_flags, ONLY: lmd
  USE force_mod, ONLY: force_new => force
  USE i_io, ONLY: i_write_energy
  USE i_var, ONLY: force_old => force
  USE e_md, ONLY: e_md_init
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_write_energy()
  IF (lmd) THEN
    CALL e_forces()
    force_old(:, :) = force_new(:, :)
    CALL e_md_init()
  END IF
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
