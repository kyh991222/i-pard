SUBROUTINE p_initialize()
  USE p_io, ONLY: p_io_open
  IMPLICIT NONE
  CALL p_read_input()
  !
  ! print QE & PW informations
  CALL e_init("IPARD")
  !
  CALL p_io_open()
END SUBROUTINE p_initialize

!> @brief Read input data.
!! See Quantum Espresso files for more details.
! Modules/read_input.f90
SUBROUTINE p_read_input()
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode, stdout, prefix_ => prefix
  USE io_global, ONLY: ionode_id
  USE open_close_input_file, ONLY: open_input_file, close_input_file
  USE input_parameters, ONLY: reset_input_checks
  USE check_stop, ONLY: check_stop_init
  USE e_io_input, ONLY: e_open_input, e_close_input, e_read_qe
  USE p_namelists, ONLY: p_read_namelists
  USE p_cards, ONLY: p_read_cards
  USE p_var, ONLY: nstart
  IMPLICIT NONE
  INTEGER::ierr
  CHARACTER(LEN=256)::prefix, step_char
  !
  CALL e_open_input()

  WRITE (stdout, *)
  WRITE (stdout, *) '    Reading input data...'
  CALL p_read_namelists()
  CALL p_read_cards()
  CALL e_close_input()
  !
  WRITE (stdout, *)
  WRITE (stdout, *) '    Resetting input checks...'
  CALL p_iosys()
  !
  WRITE (step_char, '(I0)') nstart
  prefix = prefix_
  IF (nstart > 0) THEN
    prefix_ = TRIM(prefix)//'_td'//TRIM(step_char)
  END IF

  CALL e_read_qe()

  WRITE (stdout, *)
  WRITE (stdout, *) '    Setting up input data...'
  CALL p_setup()
  prefix_ = prefix
END SUBROUTINE p_read_input
