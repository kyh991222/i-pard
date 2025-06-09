MODULE i_input
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode, stdout
  !
  USE io_files, ONLY: prefix
  USE i_io, ONLY: energy_step, wfc_step
  USE i_var, ONLY: dt, nmax
  IMPLICIT NONE
  PRIVATE

  INTERFACE i_read_err
    MODULE PROCEDURE i_read_err_int
    MODULE PROCEDURE i_read_err_real
    MODULE PROCEDURE i_read_err_char
    MODULE PROCEDURE i_read_err_logical
  END INTERFACE i_read_err

  PUBLIC::i_read_input

  !... Namelist &CONTROL
  CHARACTER(LEN=256) :: outdir
  NAMELIST /CONTROL/ prefix, outdir, dt, nmax, energy_step, wfc_step

  ! ... Namelist &IPAD

  !... Error handling
  LOGICAL::ierr

CONTAINS
  !> @brief Read input data.
  !! See Quantum Espresso files for more details.
  ! Modules/read_input.f90
  ! Moduels/read_namelists.f90 (default)
  ! PW/src/input.f90 (iosys)
  SUBROUTINE i_read_input()
    IF (ionode) THEN
      CALL i_pw_default()
      CALL i_td_default()
      CALL i_read_variables()
    END IF
    CALL i_mp_bcast_err(ierr)
    IF (ionode) CALL i_iosys()
    CALL i_mp_bcast_err(ierr)
    CALL i_mp_bcast_variables()
    !
    CALL read_file() !< read pw xml file
    !
    CALL i_setup()
    CALL i_mp_bcast_err(ierr)
    CALL i_mp_bcast_setup()
  END SUBROUTINE i_read_input

  ! ==================================================

  SUBROUTINE i_pw_default()
    USE control_flags, ONLY: lscf
    CALL GET_ENVIRONMENT_VARIABLE('ESPRESSO_TMPDIR', outdir)
    IF (TRIM(outdir) == ' ') outdir = './'
    prefix = 'ipad'
    lscf = .TRUE.
  END SUBROUTINE i_pw_default
  !> TODO
  SUBROUTINE i_td_default()
  END SUBROUTINE i_td_default

  ! ==================================================

  SUBROUTINE i_read_variables()
    USE io_global, ONLY: qestdin
    USE read_namelists_module, ONLY: check_namelist_read
    USE open_close_input_file, ONLY: open_input_file, close_input_file
    !
    INTEGER::ios = 0
    CHARACTER(LEN=256)::first_line
    !
    ios = open_input_file()
    WRITE (stdout, *)

    !... Read Namelists
    READ (qestdin, CONTROL, IOSTAT=ios)
    CALL i_check_namelist_read(ios, qestdin, 'CONTROL')

    !... Read Cards
    ios = close_input_file()
  END SUBROUTINE i_read_variables

  ! ==================================================

  SUBROUTINE i_iosys()
    USE io_files, ONLY: tmp_dir
    USE i_const, ONLY: FS2RY
    USE i_var, ONLY: dt_ry
    CHARACTER(LEN=256) :: trimcheck
    !
    tmp_dir = trimcheck(outdir)
    CALL i_read_err('Time step (dt) is not positive:', dt, dt <= 0.0_DP)
    dt = dt/1000 ! convert as to fs
    dt_ry = dt*FS2RY
    CALL i_read_err('nmax must be positive:', nmax, nmax <= 0)
    CALL i_read_err('energy_step must be positive:', energy_step, energy_step <= 0.0_DP)
    CALL i_read_err('wfc_step must be positive:', wfc_step, wfc_step <= 0.0_DP)
  END SUBROUTINE i_iosys

  ! ==================================================
  !> @brief Check if namelist read was successful.
  !! Ref) Modules/read_namelists.f90
  SUBROUTINE i_check_namelist_read(ios, unit_loc, nl_name)
    INTEGER, INTENT(IN) :: ios
    INTEGER, INTENT(IN) :: unit_loc
    CHARACTER(LEN=*), INTENT(IN) :: nl_name
    !
    INTEGER:: ios2
    CHARACTER(len=512) :: line
    !
    IF (ios == 0) THEN
      WRITE (stdout, *) 'Namelist &', TRIM(nl_name), ' read successfully'
      RETURN
    END IF

    ios2 = 0
    ierr = .TRUE.
    BACKSPACE (unit_loc)
    READ (unit_loc, '(A512)', iostat=ios2) line

    IF (ios2 /= 0) THEN
      WRITE (stdout, *) 'Error in i_read_input: could not find namelist &', TRIM(nl_name)
    ELSE
      WRITE (stdout, *) 'Error in i_read_input: bad line in namelist &', TRIM(nl_name), ':', TRIM(line)
    END IF
    RETURN
  END SUBROUTINE i_check_namelist_read
  ! ==================================================
  ! interface for error handling
  ! ==================================================
  SUBROUTINE i_read_err_int(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    INTEGER, INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    WRITE (stdout, *) 'Error: ', msg, var
    ierr = .TRUE.
  END SUBROUTINE i_read_err_int
  SUBROUTINE i_read_err_real(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    REAL(DP), INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    WRITE (stdout, *) 'Error: ', msg, var
    ierr = .TRUE.
  END SUBROUTINE i_read_err_real
  SUBROUTINE i_read_err_char(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    CHARACTER(len=*), INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    WRITE (stdout, *) 'Error: ', msg, TRIM(var)
    ierr = .TRUE.
  END SUBROUTINE i_read_err_char
  SUBROUTINE i_read_err_logical(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    LOGICAL, INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    WRITE (stdout, *) 'Error: ', msg, var
    ierr = .TRUE.
  END SUBROUTINE i_read_err_logical
END MODULE i_input
