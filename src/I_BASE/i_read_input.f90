!> @brief TODO
SUBROUTINE i_read_input()
  USE io_global, ONLY: ionode
  IMPLICIT NONE
  IF (ionode) THEN
    CALL i_pw_default()
    CALL i_td_default()
    CALL i_read_variables()
  END IF
  CALL i_mp_bcast_default()
  !
  CALL read_file() !< read pw xml file
  !
  CALL i_pw_setup()
  CALL i_td_setup()
  CALL i_mp_bcast_setup()
END SUBROUTINE i_read_input
!
!> @brief TODO
SUBROUTINE i_pw_default()
  IMPLICIT NONE
END SUBROUTINE i_pw_default
!> @brief TODO
SUBROUTINE i_td_default()
  IMPLICIT NONE
END SUBROUTINE i_td_default
!> @brief TODO
SUBROUTINE i_read_variables()
  IMPLICIT NONE
END SUBROUTINE i_read_variables
!> @brief TODO
SUBROUTINE i_pw_setup()
  IMPLICIT NONE
END SUBROUTINE i_pw_setup
!> @brief TODO
SUBROUTINE i_td_setup()
  IMPLICIT NONE
END SUBROUTINE i_td_setup
