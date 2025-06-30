!> Ref. Modules/read_namelists.f90
MODULE i_namelists
  !... &Control
  USE input_parameters, ONLY: prefix, outdir, dt, nstep, &
                              tprnfor
  USE control_flags, ONLY: lmd
  USE i_io, ONLY: energy_step, wfc_step
  !... &Ions
  USE input_parameters, ONLY: ion_dynamics
  !
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode_id
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: i_read_namelists

  !... Namelist QE
  NAMELIST /CONTROL/ prefix, outdir, dt, nstep, lmd, tprnfor, energy_step, wfc_step
  NAMELIST /IONS/ ion_dynamics

  ! ... Namelist IPARD
CONTAINS
  SUBROUTINE i_read_namelists()
    USE read_namelists_module, ONLY: check_namelist_read
    USE io_files, ONLY: ionode, stdout
    USE io_global, ONLY: qestdin
    INTEGER::ios
    !
    ios = 0
    CALL i_control_defaults()
    CALL i_ions_defaults()
    !... &Control
    IF (ionode) READ (qestdin, CONTROL, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'CONTROL')
    CALL i_control_bcast()
    CALL i_control_checkin()
    WRITE (stdout, 1221) 'CONTROL'
    !... &Ions
    IF (ionode) READ (qestdin, IONS, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'IONS')
    CALL i_ions_bcast()
    CALL i_ions_checkin()
    WRITE (stdout, 1221) 'IONS'
1221 FORMAT(5X, 'Read Namelist: &', A)
  END SUBROUTINE i_read_namelists
  ! ==================================================
  SUBROUTINE i_control_defaults()
    USE control_flags, ONLY: lscf
    CALL GET_ENVIRONMENT_VARIABLE('ESPRESSO_TMPDIR', outdir)
    IF (TRIM(outdir) == ' ') outdir = './'
    prefix = 'ipard'
    lscf = .TRUE.
  END SUBROUTINE i_control_defaults
  !
  SUBROUTINE i_control_bcast()
    CALL mp_bcast(prefix, ionode_id, intra_image_comm)
    CALL mp_bcast(outdir, ionode_id, intra_image_comm)
    CALL mp_bcast(dt, ionode_id, intra_image_comm)
    CALL mp_bcast(nstep, ionode_id, intra_image_comm)
    CALL mp_bcast(lmd, ionode_id, intra_image_comm)
    CALL mp_bcast(tprnfor, ionode_id, intra_image_comm)
    CALL mp_bcast(energy_step, ionode_id, intra_image_comm)
    CALL mp_bcast(wfc_step, ionode_id, intra_image_comm)
  END SUBROUTINE i_control_bcast
  !
  SUBROUTINE i_control_checkin()
    USE kinds, ONLY: DP
    IF (dt <= 0.0_DP) CALL errore('i_control_checkin', 'dt must be positive', 1)
    IF (nstep <= 0) CALL errore('i_control_checkin', 'nstep must be positive', 1)
    IF (energy_step <= 0) CALL errore('i_control_checkin', 'energy_step must be positive', 1)
    IF (wfc_step <= 0) CALL errore('i_control_checkin', 'wfc_step must be positive', 1)
  END SUBROUTINE i_control_checkin
  ! ==================================================
  SUBROUTINE i_ions_defaults()
    ion_dynamics = 'simple'
  END SUBROUTINE i_ions_defaults
  !
  SUBROUTINE i_ions_bcast()
    CALL mp_bcast(ion_dynamics, ionode_id, intra_image_comm)
  END SUBROUTINE i_ions_bcast
  !
  SUBROUTINE i_ions_checkin()
  END SUBROUTINE i_ions_checkin
  ! ==================================================
END MODULE i_namelists
