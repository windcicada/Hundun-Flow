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
vreman
false
0.12
C statistics
false false
false
C outer iterations and time control
2
1.0
1000000
0.30 0.40 0.35
0
C reference density, viscosity, pressure
1.257 1.257 1.0E-5 101325.0
C iterations and tolerances
50 1.0e-04
50 1.0e-04
50 1.0e-04
500 1.0e-04
0 1.0e-03
0 1.0e-03
C fuel and mechanism
propane
gri30
0.0 0.0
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
0.28 0.005266
IEM manual 2.0
tcr_root_transport off
tcr_root_source_control false
tcr_root_scientific_gate false
tcr_wiener_counter_seed 20261021
legacy_pdf_compatibility true
pressure_solver_backend legacy_iccg
pressure_solver_fallback none
pressure_solver_report_frequency 1
