&mesh_control
 enabled = .false.
/
&mesh_regrid
 enabled = .false.
/
&mesh5_auto_refine
 enabled = .false.
/
&mesh_runtime
 mesh_source = 'runtime_conformal'
 allow_run_from_decomp = .false.
 export_decomp = .false.
 validate_decomp_export = .false.
 require_mesh_manifest_match = .false.
/
&ibm_control
 enabled = .true.
 normal_mode = 1
 read_mesh_cache = .false.
 write_mesh_cache = .false.
 solid_model = .false.
 spray_mesh = .false.
 orthogonality = .true.
 fix_holes = .false.
 wall_damping = .false.
 wall_target_cfl = 0.0
 wall_max_multiplier = 1.0
 geometry = 'runtime_mesh/axes.dat'
/
