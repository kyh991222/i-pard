!> subroutine for i_input
SUBROUTINE i_iosys()
  IMPLICIT NONE
  CALL i_iosys_pw()
  CALL i_iosys_ipard()
CONTAINS
  !> Ref. PW/src/input.f90
  SUBROUTINE i_iosys_pw()
    USE kinds, ONLY: DP
    !... control_iosys
    USE input_parameters, ONLY: tprnfor, ion_dynamics
    USE control_flags, ONLY: lforce => tprnfor
    USE e_motion, ONLY: lmotion, calc
    USE io_files, ONLY: tmp_dir, prefix
    USE symm_base, ONLY: invsym, nosym
    !... tmpdir_iosys
    USE input_parameters, ONLY: prefix_ => prefix, outdir
    !... pseudo_iosys
    !... magnetization_iosys
    !
    CHARACTER(LEN=256), EXTERNAL :: trimcheck
    ! ... control_iosys
    lforce = tprnfor
    IF (lmotion) THEN
      lforce = .TRUE.
      invsym = .FALSE.
      nosym = .TRUE.
      SELECT CASE (TRIM(ion_dynamics))
      CASE ('simple')
        calc = 'sp'
      CASE ('verlet')
        calc = 'vd'
        CALL errore('i_iosys', 'ion_dynamics verlet is not implmented', 1)
      CASE ('velocity-verlet')
        calc = 'wd'
        CALL errore('i_iosys', 'ion_dynamics velocity-verlet is not implmented', 1)
      CASE ('langevin')
        calc = 'ld'
        CALL errore('i_iosys', 'ion_dynamics langevin is not implmented', 1)
      CASE ('langevin-smc', 'langevin+smc')
        calc = 'ls'
        CALL errore('i_iosys', 'ion_dynamics langevin-smc is not implmented', 1)
      CASE DEFAULT
        CALL errore('i_iosys', 'ion_dynamics not supported:'//TRIM(ion_dynamics), 1)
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
    USE input_parameters, ONLY: nstep, dt_in => dt
    USE i_const, ONLY: FS2RY
    USE i_var, ONLY: dt, dt_ry, nmax
    use i_propa, only: i_propa_iosys
    !
    dt = dt_in
    dt_ry = dt*FS2RY
    nmax = nstep
    call i_propa_iosys()
  END SUBROUTINE i_iosys_ipard

END SUBROUTINE i_iosys
