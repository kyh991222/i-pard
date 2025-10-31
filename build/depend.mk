e_commputator_Hx_psi.o : i_ext.o i_const.o 
e_etot.o : i_var.o i_io_param.o e_wvfct.o i_const.o 
e_force_hub.o : e_wvfct.o 
e_forces.o : i_ext.o 
e_force_us.o : e_wvfct.o 
e_hs_1psi.o : 
e_ppsi.o : i_ext.o i_const.o 
e_punch.o : 
e_update_rho.o : e_wvfct.o 
e_v_of_rho.o : 
e_write_collected_wfc.o : e_wvfct.o 
e_wvfct.o : i_var.o 
e_motion.o : i_io_param.o i_cards.o i_var.o 
i_cards.o : i_utils.o 
i_const.o : 
i_input.o : i_var.o i_cards.o i_namelists.o 
i_io.o : e_wvfct.o i_const.o i_var.o e_motion.o i_io_param.o 
i_iosys.o : i_var.o i_const.o e_motion.o 
i_namelists.o : i_current.o i_propa.o e_ppsi.o i_window.o i_ext.o i_var.o i_io_param.o e_motion.o 
i_normalize.o : i_const.o 
i_ops.o : 
i_setup.o : i_current.o e_motion.o i_window.o i_ext.o e_wvfct.o 
i_start.o : i_io.o 
i_stop.o : e_wvfct.o e_motion.o i_io.o 
i_utils.o : 
i_var.o : 
i_current.o : i_ext.o e_ppsi.o e_wvfct.o i_var.o i_io_param.o i_const.o 
i_ext.o : e_wvfct.o i_io_param.o i_var.o i_const.o 
i_g2kin.o : i_ext.o 
i_window.o : i_io_param.o 
ipard.o : i_current.o e_motion.o i_io.o i_propa.o e_wvfct.o i_io_param.o i_var.o 
i_propa.o : e_motion.o i_io_param.o 
i_propagator_CN.o : i_solver.o i_window.o e_wvfct.o i_var.o i_const.o 
i_propagator_imCN.o : i_solver.o i_window.o i_propa.o e_wvfct.o i_var.o i_const.o 
i_propagator_RK4.o : i_solver.o i_window.o e_wvfct.o i_var.o i_const.o 
i_solver_cgs.o : i_solver.o i_propa.o i_var.o i_const.o 
i_solver.o : i_propa.o 
enum_calc.o : 
