MODULE i_io
  IMPLICIT NONE
  PRIVATE
  !
  INTEGER, PUBLIC:: energy_step
  INTEGER, PUBLIC:: wfc_step
  !
  PUBLIC::i_io_open, i_io_close
  PUBLIC::i_write_energy, i_write_wfc
CONTAINS
  !> @brief TODO
  SUBROUTINE i_io_open()
  END SUBROUTINE i_io_open
  !> @brief TODO
  SUBROUTINE i_io_close()
  END SUBROUTINE i_io_close
  ! ==============================
  !> @brief TODO
  SUBROUTINE i_write_energy()
  END SUBROUTINE i_write_energy
  !> @brief TODO
  SUBROUTINE i_write_wfc()
  END SUBROUTINE i_write_wfc
END MODULE i_io
