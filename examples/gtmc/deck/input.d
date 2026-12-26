C Zero-time LES. Both archive reads and writes are disabled.
C load balancing, grid and output paths
false
/Decomp/
/Restart/
/Restart/
C formatted layout, read/write flow
true
false false
false
C steps, checkpoint and plot intervals
1
100
1
C subgrid stress
vreman
false
0.12
C statistics
false false 0
false
C outer iterations and time control
2
1.0
1000000
0.2 0.3 0.25
0
C reference density, viscosity, pressure
1.18 0.663 1.0E-5 1.0e+05
C iterations and tolerances
50 1.0e-04
50 1.0e-04
50 1.0e-04
500 1.0e-04
20 1.0e-03
20 1.0e-04
C fuel and mechanism
methane
jl4
0 0
true true vode
C PDF, fields and read/write PDF
true
4
false false
true
10 1.0e-04
mass_fraction
C thermal and unsteady options
false
false
false
false false
400 0
false
0.28 0.005266
TCR manual 2.0 thesis
tcr_chemistry_progress_cap_model off
tcr_chemistry_progress_cap_strength 1.0
tcr_pasr_tau_c_mode progress_delta
tcr_pasr_tau_m_mode scalar_raman_pitsch
tcr_chemistry_progress_cap_lambda_min 0.20
tcr_pasr_lambda_min 0.20
tcr_pasr_lambda_max 1.0
tcr_chemistry_progress_cap_report_frequency 1
&output_control
rank_info = .true.
parallel_info = .false.
log_dir = '.'
info_dir = 'Info'
screen_file = 'screen'
/
&time_control
time_step_cap_enabled = .true.
time_step_max = 4.0e-7
time_step_growth_limit = 1.20
/
&flow_control
mach_velocity_limit_enabled = .false.
mach_velocity_limit = 0.95
high_mach_tvd_threshold = 0.0
/
&debug_control
debug_mode = .true.
debug_hooks = .false.
debug_io = .false.
debug_boundary = .false.
debug_ibm = .false.
debug_spray = .false.
/
chemistry_acceleration off
performance_monitor on
chemistry_integrator dvode
chemistry_rhs_backend coast_legacy
chemistry_jacobian_backend internal_finite_difference
chemistry_dvode_mf 22
chemistry_dvode_fallback_mf22 true
chemistry_ode_detail_report_frequency 25
chemistry_cache_size 32768
chemistry_cache_tolerance 40.0
chemistry_cache_species_tolerance 5.0e-5
chemistry_cache_density_tolerance 5.0e-2
chemistry_cache_dt_tolerance 2.0e-9
chemistry_cache_min_temperature 900.0
chemistry_cache_low_activity_bypass false
chemistry_cache_low_activity_temperature 850.0
chemistry_cache_mass_tolerance 5.0e-3
chemistry_cache_negative_tolerance 1.0e-12
chemistry_cache_max_delta 0.20
chemistry_cache_report_frequency 25
chemistry_vode_initial_step_fraction 0.0
chemistry_vode_max_internal_steps 0
chemistry_initial_guess_enabled false
chemistry_initial_guess_mode warm_start
chemistry_initial_guess_vode_step_fraction 0.35
chemistry_initial_guess_temperature_delta_limit 40.0
chemistry_initial_guess_species_delta_limit 5.0e-4
chemistry_initial_guess_mass_tolerance 5.0e-3
chemistry_initial_guess_negative_tolerance 1.0e-12
chemistry_initial_guess_fallback_to_detail_on_reject true
chemistry_initial_guess_report_frequency 25
pressure_solver_backend hypre_ij_boomeramg
pressure_solver_fallback none
pressure_multigrid_kind geometric_struct
pressure_hypre_struct_solver pfmg
pressure_hypre_cache_enabled false
pressure_solver_report_frequency 25
tcr_root_transport validated
tcr_root_scientific_gate true
tcr_root_source_control false
chemistry_spatial_gate off
tcr_root_spatial_transport false
tcr_root_restart_readback_check true
tcr_root_operator_budget off
tcr_root_z_value 1.96
