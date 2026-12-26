C Zero-time LES. Both archive reads and writes are disabled.
C load balancing, grid and output paths
false
/Decomp/
/Restart/
/Restart/
C formatted layout, read/write flow
true
false false
C steps, checkpoint and plot intervals
1
100
1
C subgrid stress
dyn_stress_lilly
false
0.09
C statistics
false false
false
C outer iterations and time control
12
1.0
1000000
0.30 0.40 0.35
0
C reference density, viscosity, pressure
1.1965 1.8173 1.0E-5 101325.0
C iterations and tolerances
50 1.0e-04
50 1.0e-04
50 1.0e-04
750 1.0e-04
0 1.0e-03
0 1.0e-03
C fuel and mechanism
hydrogen
h2o2
0.0 1.0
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
true
0.28 0.096
legacy_pdf_compatibility true
false
IEM manual 2.0
tcr_root_transport off
tcr_root_scientific_gate false
tcr_root_source_control false
tcr_root_spatial_transport false
tcr_root_restart_readback_check false
tcr_root_operator_budget off
tcr_wiener_counter_seed 20260926
pdf_wiener_model schmidt
pdf_wiener_sct 0.70
pdf_wiener_sc_mol 0.70
tcr_pdf_restart_respread false
pressure_solver_backend legacy_iccg
