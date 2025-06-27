MODULE i_input
  USE kinds, ONLY: DP
  USE io_global, ONLY: ionode, stdout
  !
  USE input_parameters, ONLY: prefix, outdir, &
                              tprnfor, ion_dynamics
  USE control_flags, ONLY: lmd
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

  PUBLIC::i_read_err, i_read_input

  !... Namelist QE
  NAMELIST /CONTROL/ prefix, outdir, dt, nmax, lmd, tprnfor, energy_step, wfc_step
  NAMELIST /IONS/ ion_dynamics

  ! ... Namelist IPARD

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
    CALL i_mp_bcast_err()
    IF (ionode) CALL i_iosys()
    CALL i_mp_bcast_err()
    CALL i_mp_bcast_variables()
    !
    CALL read_file() !< read pw xml file
    !
    CALL i_setup()
  END SUBROUTINE i_read_input

  ! ==================================================

  SUBROUTINE i_pw_default()
    USE control_flags, ONLY: lscf
    CALL GET_ENVIRONMENT_VARIABLE('ESPRESSO_TMPDIR', outdir)
    IF (TRIM(outdir) == ' ') outdir = './'
    prefix = 'ipard'
    lscf = .TRUE.
  END SUBROUTINE i_pw_default
  !> TODO: update features
  SUBROUTINE i_td_default()
  END SUBROUTINE i_td_default

  ! ==================================================

  SUBROUTINE i_read_variables()
    USE io_global, ONLY: qestdin
    USE open_close_input_file, ONLY: open_input_file, close_input_file
    USE read_namelists_module, ONLY: check_namelist_read
    USE e_cards, ONLY: e_read_cards
    !
    INTEGER::ios = 0
    !
    ios = open_input_file()
    WRITE (stdout, *)

    !... Read Namelists
    READ (qestdin, CONTROL, IOSTAT=ios)
    CALL i_check_namelist_read(ios, qestdin, 'CONTROL')
    READ (qestdin, IONS, IOSTAT=ios)
    CALL i_check_namelist_read(ios, qestdin, 'IONS')
    !... Read Cards
    CALL e_read_cards()
    ios = close_input_file()
  END SUBROUTINE i_read_variables

  ! ==================================================

  SUBROUTINE i_mp_bcast_variables()
    USE mp, ONLY: mp_bcast
    USE mp_world, ONLY: world_comm
    USE io_files, ONLY: ionode_id
    !... control_variables
    USE control_flags, ONLY: lscf, lforce => tprnfor, lmd
    USE cellmd, ONLY: calc
    USE symm_base, ONLY: invsym, nosym
    !... tmpdir_variables
    USE io_files, ONLY: prefix, tmp_dir
    USE i_io, ONLY: energy_step, wfc_step
    !... ipard_td_variables
    USE i_var, ONLY: dt, dt_ry, nmax
    IMPLICIT NONE
    !... control_variables
    CALL mp_bcast(lscf, ionode_id, world_comm)
    CALL mp_bcast(lforce, ionode_id, world_comm)
    CALL mp_bcast(lmd, ionode_id, world_comm)
    CALL mp_bcast(invsym, ionode_id, world_comm)
    CALL mp_bcast(nosym, ionode_id, world_comm)
    CALL mp_bcast(calc, ionode_id, world_comm)
    !... tmpdir_variables
    CALL mp_bcast(tmp_dir, ionode_id, world_comm)
    CALL mp_bcast(prefix, ionode_id, world_comm)
    !
    !... ipard_td_variables
    CALL mp_bcast(dt, ionode_id, world_comm)
    CALL mp_bcast(dt_ry, ionode_id, world_comm)
    CALL mp_bcast(nmax, ionode_id, world_comm)
    !... ipard_io_variables
    CALL mp_bcast(energy_step, ionode_id, world_comm)
    CALL mp_bcast(wfc_step, ionode_id, world_comm)

  END SUBROUTINE i_mp_bcast_variables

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
  !> @brief Broadcast error flag.
  SUBROUTINE i_mp_bcast_err()
    USE mp, ONLY: mp_bcast, mp_abort
    USE mp_world, ONLY: world_comm
    USE parallel_include, ONLY: MPI_COMM_WORLD
    USE io_global, ONLY: stdout
    USE io_files, ONLY: ionode_id
    !
    CALL mp_bcast(ierr, ionode_id, world_comm)
    IF (ierr) THEN
      WRITE (stdout, *) ''
      WRITE (stdout, *) 'Stop: Error in reading input file.'
      WRITE (stdout, *) 'Please check the input file.'
      FLUSH (stdout)
      CALL mp_abort(1, MPI_COMM_WORLD)
      STOP 1
      RETURN
    END IF
  END SUBROUTINE i_mp_bcast_err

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
