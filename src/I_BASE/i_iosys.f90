!> subroutine for i_input
SUBROUTINE i_iosys()
  IMPLICIT NONE
  CALL i_iosys_pw()
  CALL i_iosys_ipard()
CONTAINS
  !> Ref. PW/src/input.f90
  SUBROUTINE i_iosys_pw()
    USE kinds, ONLY: DP
    USE i_input, ONLY: i_read_err
    !... control_iosys
    USE input_parameters, ONLY: tprnfor, ion_dynamics
    USE control_flags, ONLY: lmd, lforce => tprnfor
    USE io_files, ONLY: tmp_dir, prefix
    USE cellmd, ONLY: calc
    USE symm_base, ONLY: invsym, nosym
    USE e_md, ONLY: allocate_md_vars
    !... tmpdir_iosys
    USE input_parameters, ONLY: prefix_ => prefix, outdir
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    !... pseudo_iosys
    !... magnetization_iosys
    !
    ! ... control_iosys
    lforce = tprnfor
    IF (lmd) THEN
      CALL allocate_md_vars()
      lforce = .TRUE.
      invsym = .FALSE.
      nosym = .TRUE.
      SELECT CASE (TRIM(ion_dynamics))
      CASE ('simple')
        calc = 'sp'
      CASE ('verlet')
        calc = 'vd'
      CASE ('velocity-verlet')
        calc = 'wd'
      CASE ('langevin')
        calc = 'ld'
      CASE ('langevin-smc', 'langevin+smc')
        calc = 'ls'
      CASE DEFAULT
        CALL i_read_err('io_dynamics not supported:', TRIM(ion_dynamics), .TRUE.)
      END SELECT
    END IF
    ! ... tmpdir_iosys
    tmp_dir = trimcheck(outdir)
    prefix = TRIM(prefix_)
    ! ... pseudo_iosys
    ! ... magnetization_iosys
  END SUBROUTINE i_iosys_pw

  ! ==================================================

  SUBROUTINE i_iosys_ipard()
    USE kinds, ONLY: DP
    USE i_const, ONLY: FS2RY
    USE i_input, ONLY: i_read_err
    USE i_io, ONLY: energy_step, wfc_step
    USE i_var, ONLY: dt, dt_ry, nmax
    !
    dt_ry = dt*FS2RY
    CALL i_read_err('Time step (dt) is not positive:', dt, dt <= 0.0_DP)
    CALL i_read_err('nmax must be positive:', nmax, nmax <= 0)
    CALL i_read_err('energy_step must be positive:', energy_step, energy_step <= 0.0_DP)
    CALL i_read_err('wfc_step must be positive:', wfc_step, wfc_step <= 0.0_DP)
  END SUBROUTINE i_iosys_ipard

END SUBROUTINE i_iosys
