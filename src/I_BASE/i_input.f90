!> @brief TODO
MODULE i_input
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode, stdout
  !
  USE io_files, ONLY: prefix
  USE i_io, ONLY: energy_step, wfc_step
  USE i_var, ONLY: nmax
  IMPLICIT NONE

  !... CONTROL variables
  CHARACTER(LEN=256) :: outdir
  REAL(DP)::dt
  PRIVATE
  PUBLIC::i_read_input

  !... Error handling
  LOGICAL::ierr
  INTERFACE i_read_err
    MODULE PROCEDURE i_read_err_int
    MODULE PROCEDURE i_read_err_real
    MODULE PROCEDURE i_read_err_char
    MODULE PROCEDURE i_read_err_logical
  END INTERFACE i_read_err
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
    END IF
    CALL i_read_variables()
    CALL i_iosys()
    CALL i_mp_bcast_variables(ierr)
    !
    CALL read_file() !< read pw xml file
    !
    CALL i_setup()
    CALL i_mp_bcast_setup(ierr)
  END SUBROUTINE i_read_input

  ! ==================================================

  SUBROUTINE i_pw_default()
    CALL GET_ENVIRONMENT_VARIABLE('ESPRESSO_TMPDIR', outdir)
    IF (TRIM(outdir) == ' ') outdir = './'
    prefix = 'ipad'
  END SUBROUTINE i_pw_default
  !> @brief TODO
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
    IF (ionode) ios = open_input_file()
    !... Namelist for input variables
    NAMELIST /CONTROL/ prefix, outdir, dt, nmax, energy_step, wfc_step
    ! NAMELIST /IPAD/

    !... Read namelist variables
    IF (ionode) READ (qestdin, CONTROL, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'CONTROL')

    !... Read Cards from input file
    IF (ionode) ios = close_input_file()
  END SUBROUTINE i_read_variables

  ! ==================================================

  SUBROUTINE i_iosys()
    USE io_files, ONLY: tmp_dir
    CHARACTER(LEN=256) :: trimcheck
    !
    IF (ionode) tmp_dir = trimcheck(outdir)
    CALL i_read_err('Time step (dt) is not positive:', dt, dt <= 0.0_DP)
    CALL i_read_err('nmax must be positive:', nmax, nmax <= 0)
    CALL i_read_err('energy_step must be positive:', energy_step, energy_step <= 0.0_DP)
    CALL i_read_err('wfc_step must be positive:', wfc_step, wfc_step <= 0.0_DP)
  END SUBROUTINE i_iosys

  ! ==================================================

  SUBROUTINE i_setup()
    WRITE (stdout, *) ''
  END SUBROUTINE i_setup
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
    IF (ionode) THEN
      WRITE (stdout, *) 'Error: ', msg, var
    END IF
    ierr = .TRUE.
  END SUBROUTINE i_read_err_int
  SUBROUTINE i_read_err_real(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    REAL(DP), INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    IF (ionode) THEN
      WRITE (stdout, *) 'Error: ', msg, var
    END IF
    ierr = .TRUE.
  END SUBROUTINE i_read_err_real
  SUBROUTINE i_read_err_char(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    CHARACTER(len=*), INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    IF (ionode) THEN
      WRITE (stdout, *) 'Error: ', msg, TRIM(var)
    END IF
    ierr = .TRUE.
  END SUBROUTINE i_read_err_char
  SUBROUTINE i_read_err_logical(msg, var, cond)
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: msg
    LOGICAL, INTENT(IN) :: var
    LOGICAL, INTENT(IN):: cond
    !
    IF (.NOT. cond) RETURN
    IF (ionode) THEN
      WRITE (stdout, *) 'Error: ', msg, var
    END IF
    ierr = .TRUE.
  END SUBROUTINE i_read_err_logical
END MODULE i_input
