!> @brief TODO
SUBROUTINE i_init_run()
  IMPLICIT NONE
  !
  CALL start_clock("i_init_run")
  CALL i_evc_init()
  CALL i_rho_init()
  CALL stop_clock("i_init_run")
END SUBROUTINE i_init_run
!
SUBROUTINE i_evc_init()
  USE kinds, ONLY: DP
  USE i_const, ONLY: ZERO_DCMPLX
  USE buffers, ONLY: get_buffer
  USE io_files, ONLY: diropn, iunwfc, nwordwfc, tmp_dir
  !
  USE klist, ONLY: nks
  USE wavefunctions, ONLY: evc
  ! USE e_wfc, ONLY: e_evc
  IMPLICIT NONE
  INTEGER, EXTERNAL:: find_free_unit
  INTEGER::ik
  LOGICAL::exst
  !
  iunwfc = find_free_unit()
  CALL diropn(iunwfc, 'wfc', 2*nwordwfc, exst, tmp_dir)
  evc(:, :) = ZERO_DCMPLX
  ! e_evc(:, :, :, :) = ZERO_DCMPLX
  ! DO ik = 1, nks
  !   ! bring previos calcaluted wave functions
  !   CALL get_buffer(evc, nwordwfc, iunwfc, ik)
  !   e_evc(:, :, ik, 1) = evc(:, :)
  ! END DO
END SUBROUTINE i_evc_init
!
SUBROUTINE i_rho_init()
  USE kinds, ONLY: DP
  ! USE e_wfc, ONLY: e_evc
  ! USE e_scf, ONLY: e_rho_r, e_rho_g
  IMPLICIT NONE
  ! CALL e_rho(e_evc(:, :, :, 1), e_rho_r(:, :, 3), e_rho_g(:, :, 3))
END SUBROUTINE i_rho_init
