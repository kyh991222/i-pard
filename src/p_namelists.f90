!> Ref. Modules/read_namelists.f90
MODULE p_namelists
  !... &Control
  USE input_parameters, ONLY: tprnfor
  USE e_io_input, ONLY: prefix, outdir
  USE e_mag, ONLY: report_mag
  USE e_motion, ONLY: lmotion
  USE p_io_param, ONLY: energy_step, wfc_step, lwrite_eigen
  USE p_var, ONLY: dt, nstep => nmax, nstart
  !... &Ions
  USE input_parameters, ONLY: ion_dynamics
  !... &Ipard
  USE i_var, ONLY: eps_wg, eps_et, eps_drho
  USE i_gauge_vel, ONLY: use_tot_fint, field_type, E_amp, &
                         AC_freq, AC_phase, t_on, t_fwhm
  USE i_ppsi, ONLY: lMomentum, lNonlocal, lUS
  USE i_propa, ONLY: propagator, m_max, m_thr
  USE i_solver, ONLY: l_max, l_thr
  USE p_window, ONLY: win_enable, win_preview, window
  USE p_current, ONLY: lcurrent, dim, lj_mat
  USE p_angular, ONLY: lSAM, lOAM, lrxp, lSLI
  USE p_prjwfc, ONLY: lcdos, lcband, lprj_occ, lOAM_gs, k_shift, bcdos_k, prj_nbnd, prj_prefix, prj_dir, &
                      cdos_Emin, cdos_Emax, cdos_dE, cdos_degauss
  USE i_atomic, ONLY: latomic_oam_nk, latomic_oam_site, latomic_rxp_nk, &
                      latomic_mod_oam_nk, latomic_mod_oam_site, &
                      latomic_sym_mod_oam_nk, latomic_sym_mod_oam_site, &
                      latomic_oam_tot, latomic_delta_lq, &
                      lwrite_atomic, atomic_oam_basis
  !
  USE mp, ONLY: mp_bcast
  USE mp_images, ONLY: intra_image_comm
  USE io_files, ONLY: ionode_id
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: p_read_namelists

  !... Namelist QE
  NAMELIST /CONTROL/ prefix, outdir, dt, nstep, nstart, &
    lmotion, tprnfor, &
    report_mag, & ! &SYSTEM
    energy_step, wfc_step, lwrite_eigen  ! p_io_param
  NAMELIST /IONS/ ion_dynamics

  ! ... Namelist IPARD
  NAMELIST /IPARD/ &
    eps_wg, eps_et, eps_drho, & ! i_var
    use_tot_fint, field_type, E_amp, &  ! velocity gauge
    AC_freq, AC_phase, t_on, t_fwhm, & ! velocity gauge
    win_enable, win_preview, & ! window
    lMomentum, lNonlocal, lUS, & ! ppsi
    lcurrent, dim, lj_mat, & ! current
    lSAM, lOAM, lrxp, lSLI, & ! angular momentum
    lcdos, lcband, lprj_occ, lOAM_gs, k_shift, bcdos_k, prj_nbnd, prj_prefix, prj_dir, & ! wfc projection
    latomic_oam_nk, latomic_oam_site, latomic_oam_tot, latomic_delta_lq, latomic_rxp_nk, &
    latomic_mod_oam_nk, latomic_mod_oam_site, &
    latomic_sym_mod_oam_nk, latomic_sym_mod_oam_site, &
    lwrite_atomic, atomic_oam_basis, & ! atomic orbital projection
    cdos_Emin, cdos_Emax, cdos_dE, cdos_degauss, & ! prjwfc cdos
    propagator, m_max, m_thr, & ! propagator
    l_max, l_thr ! solver
CONTAINS
  SUBROUTINE p_read_namelists()
    USE read_namelists_module, ONLY: check_namelist_read
    USE io_files, ONLY: ionode, stdout
    USE io_global, ONLY: qestdin
    INTEGER::ios
    !
    ios = 0
    CALL p_control_defaults()
    CALL p_ions_defaults()
    CALL p_ipard_defaults()
    !... &Control
    IF (ionode) READ (qestdin, CONTROL, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'CONTROL')
    CALL p_control_bcast()
    CALL p_control_checkin()
    WRITE (stdout, 1221) 'CONTROL'
    !... &Ions
    IF (lmotion) THEN
      IF (ionode) READ (qestdin, IONS, IOSTAT=ios)
      CALL check_namelist_read(ios, qestdin, 'IONS')
      CALL p_ions_bcast()
      CALL p_ions_checkin()
      WRITE (stdout, 1221) 'IONS'
    END IF
    !... &Ipard
    IF (ionode) READ (qestdin, IPARD, IOSTAT=ios)
    CALL check_namelist_read(ios, qestdin, 'IPARD')
    CALL p_ipard_bcast()
    WRITE (stdout, 1221) 'IPARD'
1221 FORMAT(5X, 'Read Namelist: &', A)
  END SUBROUTINE p_read_namelists
  ! ==================================================
  SUBROUTINE p_control_defaults()
    CALL GET_ENVIRONMENT_VARIABLE('ESPRESSO_TMPDIR', outdir)
    IF (TRIM(outdir) == ' ') outdir = './'
    prefix = 'ipard'
  END SUBROUTINE p_control_defaults
  !
  SUBROUTINE p_control_bcast()
    USE e_io_input, ONLY: e_io_bcast
    USE e_mag, ONLY: e_mag_bcast
    USE p_io_param, ONLY: p_io_param_bcast
    USE p_var, ONLY: p_var_bcast
    USE e_motion, ONLY: e_motion_bcast
    CALL e_io_bcast(intra_image_comm)
    CALL e_mag_bcast()
    CALL p_var_bcast(intra_image_comm)
    CALL mp_bcast(tprnfor, ionode_id, intra_image_comm)
    CALL e_motion_bcast(intra_image_comm)
    CALL p_io_param_bcast(intra_image_comm)
  END SUBROUTINE p_control_bcast
  !
  SUBROUTINE p_control_checkin()
    USE p_var, ONLY: p_var_checkin
    USE p_io_param, ONLY: p_io_param_checkin
    CALL p_var_checkin()
    CALL p_io_param_checkin()
  END SUBROUTINE p_control_checkin
  ! ==================================================
  SUBROUTINE p_ions_defaults()
    ion_dynamics = 'simple'
  END SUBROUTINE p_ions_defaults
  !
  SUBROUTINE p_ions_bcast()
    CALL mp_bcast(ion_dynamics, ionode_id, intra_image_comm)
  END SUBROUTINE p_ions_bcast
  !
  SUBROUTINE p_ions_checkin()
    USE e_motion, ONLY: e_motion_checkin
    CALL e_motion_checkin()
  END SUBROUTINE p_ions_checkin
  ! ==================================================
  SUBROUTINE p_ipard_defaults()
  END SUBROUTINE p_ipard_defaults
  !
  SUBROUTINE p_ipard_bcast()
    USE i_var, ONLY: i_var_bcast
    USE i_gauge_vel, ONLY: i_Eext_bcast
    USE i_propa, ONLY: i_propa_bcast
    USE i_solver, ONLY: i_solver_bcast
    USE p_current, ONLY: p_current_bcast
    USE i_ppsi, ONLY: i_ppsi_bcast
    USE p_angular, ONLY: p_angular_bcast
    USE p_prjwfc, ONLY: p_prjwfc_bcast
    CALL i_var_bcast(intra_image_comm)
    CALL i_Eext_bcast()
    ! window
    CALL mp_bcast(win_enable, ionode_id, intra_image_comm)
    CALL i_propa_bcast()
    CALL i_solver_bcast()
    !
    CALL p_current_bcast()
    CALL i_ppsi_bcast()
    CALL p_angular_bcast()
    CALL p_prjwfc_bcast()
    !
  END SUBROUTINE p_ipard_bcast
  ! ==================================================
END MODULE p_namelists
