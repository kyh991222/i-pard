e_etot.o : i_var.o i_io_param.o i_ext.o e_scf.o i_const.o 
e_force_hub.o : e_scf.o 
e_forces.o : i_ext.o 
e_force_us.o : e_scf.o 
e_h_psi.o : 
e_scf.o : 
e_update_rho.o : i_ext.o e_scf.o i_const.o 
e_v_of_rho.o : 
e_motion.o : i_io_param.o i_cards.o i_var.o 
i_cards.o : i_utils.o 
i_const.o : 
i_input.o : i_cards.o i_namelists.o 
i_io.o : i_const.o e_scf.o i_var.o e_motion.o i_io_param.o 
i_iosys.o : i_var.o i_const.o e_motion.o 
i_namelists.o : i_window.o i_ext.o i_io_param.o e_motion.o 
i_normalize.o : i_const.o 
i_setup.o : i_window.o i_ext.o e_motion.o e_scf.o 
i_start.o : i_io.o 
i_stop.o : e_scf.o e_motion.o i_io.o 
i_utils.o : 
i_var.o : 
i_ext.o : i_var.o e_scf.o i_const.o 
i_window.o : i_io_param.o 
i_init_run.o : e_motion.o i_var.o i_io.o 
i_iter.o : i_io.o e_motion.o e_scf.o i_var.o 
ipard.o : i_var.o 
i_propagation.o : e_scf.o 
i_propagator_CN.o : i_ext.o e_scf.o i_var.o i_const.o 
i_solver_cgs.o : i_window.o i_var.o i_const.o 
i_solver.o : 
enum_calc.o : 
