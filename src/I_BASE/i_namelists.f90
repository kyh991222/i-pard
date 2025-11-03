!> Ref. Modules/read_namelists.f90
MODULE i_namelists
  !... &Control
  USE input_parameters, ONLY: prefix, outdir, dt, nstep, &
                              tprnfor
  USE e_motion, ONLY: lmotion
  USE i_io_param, ONLY: energy_step, wfc_step
  USE i_var, ONLY: nstart
  !... &Ions
  USE input_parameters, ONLY: ion_dynamics
  !... &Ipard
  USE i_gauge_vel, ONLY: use_tot_fint, field_type, E_amp
  USE i_window, ONLY: win_enable, win_preview, window
  USE e_ppsi, ONLY: lMomentum, lNonlocal
  USE i_propa, ONLY: propagator
  USE i_current, ONLY: lcurrent, dim
  !
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode_id
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: i_read_namelists

  !... Namelist QE
  NAMELIST /CONTROL/ prefix, outdir, dt, nstep, nstart, &
    lmotion, tprnfor, energy_step, wfc_step
  NAMELIST /IONS/ ion_dynamics

  ! ... Namelist IPARD
  NAMELIST /IPARD/ &
    use_tot_fint, &!< internal forces
    field_type, E_amp, & ! external forces
    win_enable, win_preview, & ! window
    lMomentum, lNonlocal, & ! e_ppsi
    propagator, lcurrent, dim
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
    CALL i_ipard_defaults()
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
    !... &Ipard
    IF (ionode) READ (qestdin, IPARD, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'IPARD')
    CALL i_ipard_bcast()
    CALL i_ipard_checkin()
    WRITE (stdout, 1221) 'IPARD'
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
    CALL mp_bcast(nstart, ionode_id, intra_image_comm)
    CALL mp_bcast(lmotion, ionode_id, intra_image_comm)
    CALL mp_bcast(tprnfor, ionode_id, intra_image_comm)
    CALL mp_bcast(energy_step, ionode_id, intra_image_comm)
    CALL mp_bcast(wfc_step, ionode_id, intra_image_comm)
  END SUBROUTINE i_control_bcast
  !
  SUBROUTINE i_control_checkin()
    USE kinds, ONLY: DP
    IF (dt <= 0.0_DP) &
      CALL errore('i_control_checkin', 'dt must be positive', 1)
    IF (nstep <= 0) &
      CALL errore('i_control_checkin', 'nstep must be positive', 1)
    IF (energy_step <= 0) &
      CALL errore('i_control_checkin', 'energy_step must be positive', 1)
    IF (wfc_step <= 0) &
      CALL errore('i_control_checkin', 'wfc_step must be positive', 1)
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
  SUBROUTINE i_ipard_defaults()
  END SUBROUTINE i_ipard_defaults
  !
  SUBROUTINE i_ipard_bcast()
    USE i_gauge_vel, ONLY: i_Eext_bcast
    USE i_propa, ONLY: i_propa_bcast
    USE i_current, ONLY: i_current_bcast
    USE e_ppsi, ONLY: e_ppsi_bcast
    CALL i_Eext_bcast()
    ! window
    CALL mp_bcast(win_enable, ionode_id, intra_image_comm)
    CALL i_propa_bcast()
    CALL i_current_bcast()
    CALL e_ppsi_bcast()
  END SUBROUTINE i_ipard_bcast
  !
  SUBROUTINE i_ipard_checkin()
    USE i_gauge_vel, ONLY: i_Eext_checkin
    USE i_propa, ONLY: i_propa_checkin
    USE e_ppsi, ONLY: e_ppsi_init
    CALL i_Eext_checkin()
    CALL i_propa_checkin()
    CALL e_ppsi_init()
  END SUBROUTINE i_ipard_checkin
  ! ==================================================
END MODULE i_namelists
