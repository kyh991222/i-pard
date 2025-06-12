SUBROUTINE i_mp_bcast_variables()
  USE mp, ONLY: mp_bcast
  USE mp_world, ONLY: world_comm
  USE io_global, ONLY: stdout
  USE io_files, ONLY: ionode, ionode_id
  !
  USE io_files, ONLY: prefix, tmp_dir
  USE i_io, ONLY: energy_step, wfc_step
  !
  USE control_flags, ONLY: lscf
  USE i_var, ONLY: dt, dt_ry, nmax
  IMPLICIT NONE
  !
  CALL mp_bcast(tmp_dir, ionode_id, world_comm)
  CALL mp_bcast(prefix, ionode_id, world_comm)
  CALL mp_bcast(lscf, ionode_id, world_comm)
  !
  CALL mp_bcast(dt, ionode_id, world_comm)
  CALL mp_bcast(dt_ry, ionode_id, world_comm)
  CALL mp_bcast(nmax, ionode_id, world_comm)
  !
  CALL mp_bcast(energy_step, ionode_id, world_comm)
  CALL mp_bcast(wfc_step, ionode_id, world_comm)
END SUBROUTINE i_mp_bcast_variables
! ===================================================
SUBROUTINE i_mp_bcast_setup()
  USE mp, ONLY: mp_bcast
  USE mp_world, ONLY: world_comm
  USE io_global, ONLY: stdout
  USE io_files, ONLY: ionode, ionode_id
  !
  IMPLICIT NONE
  !
END SUBROUTINE i_mp_bcast_setup
! ===================================================
SUBROUTINE i_mp_bcast_err(ierr)
  USE mp, ONLY: mp_bcast, mp_abort
  USE mp_world, ONLY: world_comm
  USE parallel_include, ONLY: MPI_COMM_WORLD
  USE io_global, ONLY: stdout
  USE io_files, ONLY: ionode, ionode_id
  !
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: ierr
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
