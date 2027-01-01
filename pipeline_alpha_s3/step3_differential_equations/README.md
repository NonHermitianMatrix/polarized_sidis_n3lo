# Step 3: differential equations

This folder contains the scripts that bring the differential equation of each family (in the variable s23) into a form that can be solved: the part that carries the discontinuity is selected, a better basis is chosen where needed, and a rational change of basis (the 'frame') makes the equation Fuchsian at the threshold s23 = 0.

| File | What it does |
|---|---|
| `canonical_frame_per_family.wls` | Builds the rational frame (change of basis) of one family that brings it to Fuchsian form. |
| `choose_numerator_basis.wls` | Chooses numerator masters in place of dotted masters that have moving singular points. |
| `diagonal_blocks_per_family.wls` | Finds the diagonal blocks of the differential equation of a family. |
| `discontinuity_subsystem.wls` | Selects the part of the differential equation that carries the discontinuity in s23. |
| `discontinuity_system_in_numerator_basis.wls` | Writes the discontinuity system in the numerator basis. |
| `eps_form_library.m` | Library used by the eps-form script. |
| `eps_form_per_block.wls` | Finds an eps-form for each diagonal block of the system. |
| `export_blocks_for_region_census.wls` | Writes the block data as text for the census of regions. |
| `finish_fuchsian_form_at_threshold.wls` | Finishes the Fuchsian form at s23 = 0 for frames where the local step timed out. |
| `frame_for_failed_block.wls` | Builds a frame for a block that has no flag frame. |
| `needed_eps_order_per_family.wls` | Works out how deep in eps the boundary constants must go for each family. |
| `read_derivative_matrices.wls` | Reads the derivative matrices back into Mathematica. |
| `remove_apparent_singularities_gauge.wls` | Rational change of basis that removes apparent singular points of the transport frame. |
| `remove_constant_eps_denominators.wls` | Rescales the masters so that the system has no constant eps denominators. |
| `restrict_connection_to_threshold.wls` | Restricts the differential equation to the threshold s23 = 0 and finds the solution space there. |
| `run_canonical_frame.sh` | Runs the frame construction for one family. |
| `run_derivative_matrices.sh` | Computes the derivative matrices of one family in t and s23. |
| `run_numerator_basis.sh` | Reduces candidate numerator masters and picks a new basis. |
| `run_numerator_basis_blocks.sh` | Runs the block chain on the numerator basis. |
| `run_numerator_basis_frame.sh` | Builds the frame of the numerator basis. |
| `run_threshold_data_per_family.sh` | Runs the threshold analysis for one family in one job. |
| `singular_points_per_family.wls` | Finds the singular points (letters) of the differential equation of a family. |
| `write_derivative_equations.wls` | Writes d/d(variable) of every master of a family as equations for Ratracer. |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `canonical_frame_per_family_v1.wls` | Earlier version of the same. |
| `run_canonical_frame_late_families.sh` | Runs the frame construction for families that were added late. |
| `run_canonical_frame_v1.sh` | Runs the earlier frame construction, then starts the boundary step. |
| `run_census_gluon_only_families.sh` | Runs blocks, letters and export for the gluon-only families. |
| `run_frame_gluon_only_families.sh` | Builds the frame and the needed eps depth for a gluon-only family. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
