!> @brief Read input data.
!! See Quantum Espresso files for more details.
! Modules/read_input.f90
SUBROUTINE i_read_input()
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode, stdout
  USE io_global, ONLY: ionode_id
  USE open_close_input_file, ONLY: open_input_file, close_input_file
  USE input_parameters, ONLY: reset_input_checks
  USE i_namelists, ONLY: i_read_namelists
  USE i_cards, ONLY: i_read_cards
  INTEGER::ierr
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

  CALL read_file() !< read pw xml file

  WRITE (stdout, *)
  WRITE (stdout, *) '    Setting up input data...'
  CALL i_setup()
END SUBROUTINE i_read_input
