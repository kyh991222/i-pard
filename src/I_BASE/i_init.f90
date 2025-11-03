SUBROUTINE i_initialize()
  USE i_io, ONLY: i_io_open
  IMPLICIT NONE
  CALL i_read_input()
  !
  ! print QE & PW informations
  CALL e_init("IPARD")
  !
  CALL i_io_open()
END SUBROUTINE i_initialize

!> @brief Read input data.
!! See Quantum Espresso files for more details.
! Modules/read_input.f90
SUBROUTINE i_read_input()
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode, stdout, prefix_ => prefix
  USE io_global, ONLY: ionode_id
  USE open_close_input_file, ONLY: open_input_file, close_input_file
  USE input_parameters, ONLY: reset_input_checks
  USE check_stop, ONLY: check_stop_init
  USE e_io_input, ONLY: e_read_qe
  USE i_namelists, ONLY: i_read_namelists
  USE i_cards, ONLY: i_read_cards
  USE i_var, ONLY: nstart
  IMPLICIT NONE
  INTEGER::ierr
  CHARACTER(LEN=256)::prefix, step_char
  !
  IF (ionode) ierr = open_input_file()
  CALL mp_bcast(ierr, ionode_id, intra_image_comm)
  IF (ierr > 0) CALL errore('i_read_input', 'Error opening input file', ierr)

  WRITE (stdout, *)
  WRITE (stdout, *) '    Reading input data...'
  CALL i_read_namelists()
  CALL i_read_cards()
  IF (ionode) ierr = close_input_file()
  !
  WRITE (stdout, *)
  WRITE (stdout, *) '    Resetting input checks...'
  CALL i_iosys()
  !
  WRITE (step_char, '(I0)') nstart
  prefix = prefix_
  IF (nstart > 0) THEN
    prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
  END IF

  CALL e_read_qe()

  WRITE (stdout, *)
  WRITE (stdout, *) '    Setting up input data...'
  CALL i_setup()

  CALL check_stop_init()
  CALL setup()
  prefix_ = prefix
END SUBROUTINE i_read_input
