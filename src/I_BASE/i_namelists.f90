!> Ref. Modules/read_namelists.f90
MODULE i_namelists
  !... &Control
  USE input_parameters, ONLY: prefix, outdir, dt, nstep, &
                              tprnfor
  USE e_motion, ONLY: lmotion
  USE i_io, ONLY: energy_step, wfc_step
  !... &Ions
  USE input_parameters, ONLY: ion_dynamics
  !... &Ipard
  USE i_vp, ONLY: lvp, vp_type, vp_amp
  USE i_window, ONLY: win_enable, win_preview, window
  !
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode_id
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: i_read_namelists

  !... Namelist QE
  NAMELIST /CONTROL/ prefix, outdir, dt, nstep, lmotion, tprnfor, energy_step, wfc_step
  NAMELIST /IONS/ ion_dynamics

  ! ... Namelist IPARD
  NAMELIST /IPARD/ lvp, vp_type, vp_amp, &
    win_enable, win_preview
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
    ! vector potential
    CALL mp_bcast(lvp, ionode_id, intra_image_comm)
    CALL mp_bcast(vp_type, ionode_id, intra_image_comm)
    CALL mp_bcast(vp_amp, ionode_id, intra_image_comm)
    ! window
    CALL mp_bcast(win_enable, ionode_id, intra_image_comm)
  END SUBROUTINE i_ipard_bcast
  !
  SUBROUTINE i_ipard_checkin()
    ! vector potential
    IF (lvp) THEN
      IF (vp_type < 0 .OR. vp_type > 2) &
        CALL errore('i_ipard_checkin', 'vp_type must be between 0 and 2', 1)
      IF (ALL(vp_amp == 0)) &
        CALL errore('i_ipard_checkin', 'lvp given but vp_amp are all zero', 1)
    END IF
  END SUBROUTINE i_ipard_checkin
  ! ==================================================
END MODULE i_namelists
