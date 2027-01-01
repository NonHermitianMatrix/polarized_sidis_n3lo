# Step 9: any point, polarized partons, azimuthal terms, Z and W

Here the result is evaluated at a chosen point (s, t, s23) with s23 > 0.

## Commands

Work in the folder `detector_test/nnlo/` made by `tools/setup_workdir.sh` (see the main README). Run the commands in this order; s, t, s23 are fractions in units of Q^2.

| Command | Result |
|---|---|
| `evaluate_unpolarized.sh s t s23 [digits]` | master integrals at the point; unpolarized F1, F2 of qq, q qbar, qg, gq, gg |
| `evaluate_polarized.sh s t s23` | the same for polarized partons: transversity, helicity, linearly polarized gluons, T-odd terms |
| `evaluate_flavour_change.sh s t s23` | q -> q' and q -> qbar' (another flavour) |
| `evaluate_scale_dependence.sh s t s23` | dependence on muF and muR; helicity in the standard MSbar scheme |
| `evaluate_structure_functions.sh s t s23` | structure functions: cos(phi), cos(2 phi), polarized lepton |
| `evaluate_structure_functions.sh show s t s23 muF2 muR2 [sin2thetaW]` | photon, Z and W exchange |

Example: `bash evaluate_unpolarized.sh 61/20 -13/25 3/10`. `evaluate_polarized_more_digits.sh` repeats the polarized part with other starting values.

## How it works

1. The integrals of all families are known at the base point s = 3, t = -1/2, s23 = 1/3 (step 5). Folder `d` computes them again with 100 digits.
2. The differential equations are solved from the base point to (s, t, s23) (folder `e`).
3. The integrals are multiplied with the coefficients of the amplitude at this point (folder `c`) and summed over the families (folder `i`). The subtraction terms (folder `h`) are added, the poles in eps must cancel, and F1 and F2 are written.
4. Other spin states use the same integrals with other coefficients.

## What must exist before the commands can run

| For | Run first |
|---|---|
| everything | steps 1 to 8, the five rounds of folder `d`, and `make_trace_unpolarized.sh` of folder `c` |
| polarized partons | the integrands (folder `a`), their sums per family (folder `b`), the reductions (`reduce_*`, `make_trace_polarized.sh` in folder `c`), and the one-loop functions (folder `g`) |
| T-odd terms | also folder `f` |
| q -> q', q -> qbar' | `sum_flavour_change*.wls` (folder `b`), `make_trace_flavour_change*.sh` (folder `c`), `one_loop_*_flavour_change*.wls` (folder `g`) |
| azimuthal terms, Z and W | the scripts with `azimuthal` and `closed_loop_axial` in folders `a`, `b` and `g` |

`run_commands.txt` gives the exact commands for each script, with the options, memory and time that were used. In each folder the files `run_*.sh` and `job_*.sh` start the `.wls` scripts.

## Files

### Commands (this folder)

| File | What it does |
|---|---|
| `evaluate_flavour_change.sh` | F1, F2 of q -> q' and q -> qbar' (another flavour), unpolarized and helicity. |
| `evaluate_polarized.sh` | The same for polarized partons: helicity, transversity, linearly polarized gluons, T-odd terms. |
| `evaluate_polarized_more_digits.sh` | The polarized results again with the integrals of a run with more digits (tag hz100). |
| `evaluate_scale_dependence.sh` | Dependence on muF and muR, and helicity in the standard MSbar scheme. |
| `evaluate_structure_functions.sh` | All structure functions: cos(phi), cos(2 phi), polarized lepton, photon, Z and W exchange. |
| `evaluate_unpolarized.sh` | F1, F2 of qq, q qbar, qg, gq, gg without polarization, at a point s, t, s23. Run this first. |

### `a_integrands_other_spin_states/`: Integrands for polarized partons, a polarized lepton and the azimuthal terms

The same as step 1, for the other spin states.

| File | What it does |
|---|---|
| `born_integrand_helicity.wls` | Born integrand for longitudinally polarized partons. |
| `born_integrand_linear_gluon.wls` | Born integrand with one linearly polarized gluon. |
| `integrand_azimuthal_and_lepton_spin.wls` | Integrands for the other components of the photon tensor: cos(phi), cos(2 phi), polarized lepton. |
| `integrand_closed_loop_axial_coupling.wls` | Integrands with one vector and one axial coupling on a closed quark loop (Z exchange). |
| `one_loop_integrand_helicity.wls` | One-loop integrand for longitudinally polarized partons. |
| `one_loop_integrand_linear_gluon.wls` | One-loop integrand with one linearly polarized gluon. |
| `one_loop_integrand_todd.wls` | One-loop integrand with the helicity insertion that is used for the T-odd terms. |
| `one_loop_integrand_transversity.wls` | The same for the one-loop diagrams. |
| `one_loop_integrand_two_linear_gluons.wls` | One-loop integrand of gg with two linearly polarized gluons. |
| `orientation_sign_of_closed_loops.py` | Orientation sign of the closed quark loops, per diagram. |
| `photon_couplings_per_diagram.wls` | Marks for every two-loop diagram which quark lines the two photons couple to. |
| `run_integrands_azimuthal.sh` | Runs the next script for a list of channels and spin states. |
| `run_integrands_closed_loop_axial.sh` | Runs the next script. |
| `run_lower_order_integrands_helicity.sh` | Runs the next two scripts. |
| `run_lower_order_integrands_linear_gluon.sh` | Runs the next two scripts. |
| `run_one_loop_integrands_todd.sh` | One-loop integrands of gq and qg for the T-odd terms, and their reduction. |
| `run_one_loop_integrands_two_linear_gluons.sh` | Runs the next script. |
| `run_two_loop_integrands_any_spin.sh` | Runs a two-loop integrand script (default: helicity) as one of many jobs on a channel. |
| `run_two_loop_integrands_linear_gluon.sh` | Runs the next script for one channel (several jobs can share a channel). |
| `two_loop_integrand_helicity.wls` | Two-loop integrand per diagram for longitudinally polarized partons. |
| `two_loop_integrand_linear_gluon.wls` | Two-loop integrand per diagram with one linearly polarized gluon. |
| `two_loop_integrand_transversity.wls` | Two-loop integrand per diagram for two transversely polarized quarks. |
| `two_loop_integrand_two_linear_gluons.wls` | Two-loop integrand of gg with two linearly polarized gluons. |

### `b_sums_per_integral_family/`: Integrands added up per integral family

| File | What it does |
|---|---|
| `map_large_diagrams_in_parts.wls` | The same map for very large diagrams, split into parts. |
| `map_to_families.wls` | Maps the diagrams of one set to the integral families. |
| `map_to_families_azimuthal.wls` | The same map for the azimuthal, lepton-spin and Z, W sets. |
| `merge_azimuthal.wls` | Joins the parts of these sums, family by family. |
| `merge_large_sets.wls` | Joins the parts of a large set, family by family. |
| `run_map_azimuthal.sh` | Runs the next script for a list of sets. |
| `run_map_large_diagrams.sh` | Runs the next script for a list of diagrams, in parts. |
| `run_map_to_families.sh` | Runs the next script for all diagrams of one set. |
| `run_merge_azimuthal.sh` | Runs the next script. |
| `run_merge_large_sets.sh` | Runs the next script. |
| `run_split_todd.sh` | Runs the next script. |
| `run_sum_azimuthal.sh` | Runs the next two scripts (waits for the maps, sums in parts, joins). |
| `run_sum_closed_loop_axial.sh` | Runs the next script. |
| `run_sum_large_sets.sh` | Runs the next script. |
| `run_sum_linear_gluon_helicity.sh` | Runs the next script. |
| `run_sum_todd.sh` | Runs the next script. |
| `run_sum_transversity.sh` | Runs the next script. |
| `split_todd_by_cut_pairs.wls` | Splits the T-odd sums by the pairs of cut lines. |
| `sum_azimuthal.wls` | Integrand of each family, azimuthal, lepton-spin and Z, W sets. |
| `sum_by_quark_line_class.wls` | The same for the flavour classes of quark-quark scattering (needed for Z and W). |
| `sum_closed_loop_axial.wls` | The same for the closed loops with an axial coupling. |
| `sum_flavour_change.wls` | Integrand of each family, q -> q' and q -> qbar'. |
| `sum_flavour_change_helicity.wls` | The same with longitudinal polarization. |
| `sum_large_sets.wls` | The same for large sets: integrals without a cut are dropped when the files are read. |
| `sum_linear_gluon_helicity.wls` | Integrand of each family, linearly polarized gluon and helicity. |
| `sum_todd.wls` | Integrand of each family, T-odd terms. |
| `sum_transversity.wls` | Integrand of each family, transversity. |

### `c_coefficients_of_integrals/`: Coefficients of the master integrals

Kira and Ratracer, as in step 2. `make_trace_*` prepares the solution once; `coefficients_at_point*` evaluates it at a point.

| File | What it does |
|---|---|
| `build_ratracer_short_series.sh` | Builds Ratracer with a shorter series window (used by the scripts above). |
| `coefficients_at_point.sh` | From the stored trace: differential equations on the path to the point, and coefficients at the point. |
| `coefficients_at_point_flavour_change.sh` | Coefficients of q -> q', q -> qbar' at a point. |
| `coefficients_at_point_on_line.sh` | The same with an expansion along a line through the point. |
| `coefficients_at_point_polarized.sh` | Coefficients of all polarized sets at a point from the stored traces. |
| `coefficients_at_point_with_series.sh` | The same coefficients, also at points where a pivot of the trace is zero. |
| `coefficients_solved_at_point.sh` | Solves the reduction equations directly at the point (last resort). |
| `drop_integrals_without_cut.awk` | Removes integrals without a cut from a list of equations. |
| `find_missing_equations.py` | Finds which integrals the equations of step 2 do not cover. |
| `make_trace_flavour_change.sh` | Trace and coefficients of q -> q', q -> qbar'. |
| `make_trace_flavour_change_helicity.sh` | The same with longitudinal polarization. |
| `make_trace_polarized.sh` | Trace and coefficients of one polarized set of a family. |
| `make_trace_unpolarized.sh` | Solves the reduction equations of one unpolarized set for general s, t, s23 and stores the steps ("trace"). |
| `reduce_polarized_set.sh` | Kira reduction of the integrals of one polarized set, then the trace. |
| `reduce_polarized_set_reuse_equations.sh` | The same, but reuses the equations of step 2; only missing ones are made. |
| `reduce_todd_extra_masters.sh` | Expresses the extra master integrals of this reduction by the stored ones. |
| `reduce_todd_with_one_pair_cut.sh` | Reduction with one pair of lines cut (T-odd terms). |
| `rename_series_output.py` | Helper of the two scripts above. |
| `run_several_families_per_job.sh` | Runs one of these scripts for several families in one job. |
| `write_amplitude_equations.wls` | The same for all other sets. |
| `write_amplitude_equations_transversity.wls` | Writes the amplitude of a family as equations for Ratracer (transversity, flavour change). |
| `write_kira_job.py` | Writes the Kira job for the script above. |

### `d_starting_values_100_digits/`: Master integrals at the base point with 100 digits

Run the rounds in order; each one removes a loss of digits found in the round before.

| File | What it does |
|---|---|
| `round1_transport_coefficients.sh` | Round 1, one family. |
| `round2_exact_constants.sh` | Round 2, one family. |
| `round2_exact_constants.wls` | Evaluates the constants at s23 = 0 again from their exact form and solves the equation to s23 = 1/3. |
| `round2_exact_constants_insert_first.sh` | Round 2 for families where the exact constants must be inserted first. |
| `round2_exact_constants_insert_first.wls` | The program of the line above. |
| `round2_exact_constants_looser_test.sh` | Round 2 for families whose stored comparison values have only 10 digits. |
| `round2_exact_constants_looser_test.wls` | The program of the line above. |
| `round3_soft_times_hard_constants.wls` | Round 3: exact constants of the regions with one soft and one hard loop. |
| `round3_transport.sh` | Round 3, one family. |
| `round3_transport.wls` | Solves the equation with these constants. |
| `round4_transport.sh` | Round 4, one family. |
| `round4_transport.wls` | Solves the equation with these constants. |
| `round4_two_soft_loops_constants.wls` | Round 4: exact constants of the regions with two soft loops. |
| `round5_final_transport.sh` | Round 5, all families: the solution at full working precision (tag hz100). |
| `round5_final_transport.wls` | The program of the two lines above. |
| `round5_final_transport_one_interval.sh` | Round 5 for F34, F37, F38, F77, F106. |
| `transport_coefficients_100_digits.wls` | Transport coefficients of step 4 with 100 digits. |
| `write_starting_values.wls` | Writes results/alpha_s3/starting_values/. |

### `e_solve_to_the_point/`: Solution of the differential equations from the base point to (s, t, s23)

| File | What it does |
|---|---|
| `run_solve_family.sh` | Equations on the path and integrals at the point, one family per job. |
| `run_unpolarized_chain.sh` | Submits all jobs of evaluate_unpolarized.sh: integrals, coefficients, subtraction terms, sums. |
| `solve_family_to_point.wls` | Solves the differential equation of a family from the base point to the point. |

### `f_extra_function_todd/`: The one extra function of the T-odd terms

| File | What it does |
|---|---|
| `derivative_of_extra_function.sh` | Derivative of the extra function in terms of the integrals of F12. |
| `extra_function_at_base_point.wls` | The extra function at the base point, by integration over s23. |
| `extra_function_at_point.wls` | The extra function at the point, by integration along the path. |
| `extra_function_at_point_more_digits.wls` | The extra function at the point, for a run with more digits. |
| `integrals_f12_at_nodes.wls` | Integrals of family F12 at values of s23 between 0 and 1/3. |
| `integrals_f12_on_path.sh` | Integrals of F12 on the path to the point. |
| `job_extra_function_more_digits.sh` | The same as a job; takes the settings from the file of the integrals. |
| `run_extra_function.sh` | Runs these programs in order. |
| `run_extra_function_more_digits.sh` | Runs the two programs above. |
| `run_integrals_f12_at_nodes.sh` | Runs the next script for a list of values of s23. |
| `solve_f12_on_path_more_digits.wls` | Integrals of F12 on the path, for a run with more digits. |

### `g_one_loop_inputs/`: Lowest-order and one-loop functions that enter the subtraction terms

| File | What it does |
|---|---|
| `born_azimuthal.wls` | Born functions of the azimuthal, lepton-spin and Z, W sets. |
| `born_helicity.wls` | Born functions, longitudinal polarization. |
| `born_linear_gluon.wls` | Born functions, linearly polarized gluon. |
| `born_transversity.wls` | Born functions, transversity. |
| `check_transversity_qqbar.wls` | A check of this set at O(alpha_s^2), called by the chain. |
| `one_loop_coefficients_flavour_change.wls` | One-loop coefficients of q -> q', q -> qbar'. |
| `one_loop_coefficients_helicity_flavour_sums.wls` | One-loop coefficients of these sums. |
| `one_loop_coefficients_linear_gluon.wls` | One-loop coefficients of these sets. |
| `one_loop_coefficients_transversity_qq.wls` | One-loop coefficients of this set. |
| `one_loop_coefficients_transversity_qqbar.wls` | One-loop coefficients of this set. |
| `one_loop_integrals_any_set.wls` | One-loop integrals of these sets. |
| `one_loop_integrals_azimuthal.wls` | One-loop integrals of these sets. |
| `one_loop_integrals_flavour_change.wls` | One-loop integrals of q -> q', q -> qbar'. |
| `one_loop_integrals_flavour_change_helicity.wls` | The integrals with longitudinal polarization. |
| `one_loop_integrals_helicity_flavour_sums.wls` | One-loop integrals of these sums. |
| `one_loop_integrals_linear_gluon.wls` | One-loop integrals of these sets. |
| `one_loop_integrals_transversity_qq.wls` | One-loop integrals of this set. |
| `one_loop_integrals_transversity_qqbar.wls` | One-loop integrals of this set. |
| `run_one_loop_any_set.sh` | Map and reduction of any one-loop set (used for helicity). |
| `run_one_loop_azimuthal.sh` | One-loop functions of the azimuthal, lepton-spin and Z, W sets. |
| `run_one_loop_helicity_flavour_sums.sh` | Flavour sums of the one-loop functions, helicity. |
| `run_one_loop_linear_gluon.sh` | One-loop functions with one linearly polarized gluon. |
| `run_one_loop_linear_gluon_gg.sh` | The same for gg. |
| `run_one_loop_transversity_qq.sh` | One-loop functions of qq, transversity: map and reduction. |
| `run_one_loop_transversity_qq_reduction.sh` | The reduction part of the script above, with the corrected name of the invariant Q^2. |
| `run_one_loop_transversity_qqbar.sh` | The same chain for q qbar. |
| `run_one_loop_two_linear_gluons.sh` | One-loop functions of gg with two linearly polarized gluons. |

### `h_subtraction_terms/`: Subtraction terms of every set of spin states

| File | What it does |
|---|---|
| `azimuthal_list_of_lines.sh` | List of the line integrals of a set. |
| `azimuthal_one_loop_at_point.wls` | One-loop functions at the point and on the lines. |
| `azimuthal_run_subtraction.sh` | Azimuthal, lepton-spin and Z, W sets: submits all jobs of the subtraction. |
| `azimuthal_subtraction_double_poles.wls` | Terms with two splittings. |
| `azimuthal_subtraction_line.wls` | One line integral. |
| `azimuthal_subtraction_terms.wls` | Sum. |
| `flavour_change_helicity_one_loop.wls` | The same with longitudinal polarization: one-loop functions. |
| `flavour_change_helicity_run_lines.sh` | Runs one line integral. |
| `flavour_change_helicity_subtraction_double_poles.wls` | Terms with two splittings. |
| `flavour_change_helicity_subtraction_line.wls` | One line integral. |
| `flavour_change_helicity_subtraction_terms.wls` | Sum. |
| `flavour_change_run_lines.sh` | q -> q', q -> qbar': runs one line integral. |
| `flavour_change_subtraction_double_poles.wls` | q -> q', q -> qbar': terms with two splittings. |
| `flavour_change_subtraction_line.wls` | q -> q', q -> qbar': one line integral. |
| `flavour_change_subtraction_terms.wls` | q -> q', q -> qbar': sum. |
| `helicity_one_loop_at_point.wls` | Helicity: one-loop functions at the point and on the lines. |
| `helicity_one_loop_gg.wls` | Helicity: one-loop gg function. |
| `helicity_subtraction_double_poles.wls` | Helicity: terms with two splittings. |
| `helicity_subtraction_line.wls` | Helicity: one line integral. |
| `helicity_subtraction_terms.wls` | Helicity: sum. |
| `linear_gluon_one_loop_gg.wls` | One linear gluon: one-loop gg function. |
| `linear_gluon_subtraction_double_poles.wls` | One linear gluon: terms with two splittings. |
| `linear_gluon_subtraction_line.wls` | One or two linear gluons: one line integral. |
| `linear_gluon_subtraction_terms.wls` | One linear gluon: sum. |
| `one_loop_gg_at_point.wls` | One-loop gg function at the point and on the integration lines, unpolarized. |
| `subtraction_double_poles_gluon.wls` | Terms with two splittings, qg, gq, gg. |
| `subtraction_double_poles_quark.wls` | Terms with two splittings, qq and q qbar. |
| `subtraction_line.wls` | One line integral (kernel times O(alpha_s^2) function). |
| `subtraction_line_more_digits.wls` | The line integral with a chosen number of digits. |
| `subtraction_terms.wls` | Adds up all subtraction terms, unpolarized. |
| `subtraction_terms_more_digits.wls` | The sum with a chosen number of digits. |
| `todd_one_loop_integrals.wls` | T-odd terms: one-loop integrals. |
| `todd_run_subtraction.sh` | T-odd terms: the whole subtraction at a point. |
| `todd_side_of_loop.py` | T-odd terms: on which side of the cut the loop is, per diagram. |
| `todd_subtraction_terms.wls` | T-odd terms: sum. |
| `transversity_qq_subtraction_double_poles.wls` | Transversity, qq: terms with two splittings. |
| `transversity_qq_subtraction_line.wls` | Transversity, qq: one line integral. |
| `transversity_qq_subtraction_terms.wls` | Transversity, qq: sum. |
| `transversity_qqbar_subtraction_double_poles.wls` | Transversity, q qbar: terms with two splittings. |
| `transversity_qqbar_subtraction_line.wls` | Transversity, q qbar: one line integral. |
| `transversity_qqbar_subtraction_terms.wls` | Transversity, q qbar: sum. |
| `two_linear_gluons_one_loop_gg.wls` | Two linear gluons: one-loop gg function. |
| `two_linear_gluons_subtraction_terms.wls` | Two linear gluons: sum. |

### `i_sum_over_families/`: Sum over the 113 families, pole check, F1 and F2

| File | What it does |
|---|---|
| `job_sum_in_parts.sh` | One job of these sums. |
| `run_sum_polarized.sh` | Submits the sums below (linear gluons, helicity). |
| `run_sum_todd_at_point.sh` | Submits the next sum. |
| `run_sum_todd_more_digits.sh` | Submits the next sum. |
| `sum_azimuthal_at_point.wls` | Azimuthal, lepton-spin and Z, W sets. |
| `sum_flavour_change_at_point.wls` | q -> q' and q -> qbar'. |
| `sum_flavour_change_helicity_at_point.wls` | The same with longitudinal polarization. |
| `sum_helicity.wls` | Longitudinal polarization. |
| `sum_linear_gluon.wls` | One linearly polarized gluon. |
| `sum_todd_at_point.wls` | T-odd terms. |
| `sum_todd_more_digits.wls` | T-odd terms, for a run with more digits. |
| `sum_transversity_at_point.wls` | The same for transversity. |
| `sum_two_linear_gluons.wls` | Two linearly polarized gluons. |
| `sum_unpolarized.wls` | Coefficients times integrals, sum over families, subtraction, pole test, F1 and F2: unpolarized. |

### `j_scales_and_structure_functions/`: Scale dependence, structure functions, Z and W, output tables

| File | What it does |
|---|---|
| `helicity_standard_msbar.wls` | Helicity results in the standard MSbar scheme. |
| `print_hats.wls` | Prints F1 and F2 from a result file. |
| `print_hats_at_scales.wls` | Prints the results for given scales. |
| `print_photon_z_w.wls` | Prints the results for photon, Z and W exchange at given scales. |
| `run_structure_functions.sh` | Submits the sums and the next two programs for all sets. |
| `scale_dependence.wls` | Dependence of all results on muF and muR. |
| `scale_dependence_azimuthal.wls` | Scale dependence of the azimuthal, lepton-spin and Z, W sets. |
| `structure_functions.wls` | All structure functions at the point. |
| `write_result_tables.wls` | Writes the tables in results/alpha_s3/. |

### `k_libraries_and_lists/`: Libraries and short lists that the scripts read

| File | What it does |
|---|---|
| `azimuthal_sets.m` | Definition of the azimuthal, lepton-spin and Z, W sets. |
| `coefficient_folders.txt` | Folders kf/<name> with the unpolarized coefficients of every family. |
| `electroweak_couplings.m` | Couplings of photon, Z and W. |
| `helicity_scheme_second_order.m` | Second-order scheme change from the HVBM to the standard MSbar scheme. |
| `helicity_signs.m` | Signs of the helicity projections. |
| `helicity_subtraction_lines.txt` | The same for helicity. |
| `linear_gluon_subtraction_lines_LI.txt` | The same for a linearly polarized incoming gluon. |
| `linear_gluon_subtraction_lines_LO.txt` | The same for a linearly polarized detected gluon. |
| `lines_unpolarized.txt` | The 36 line integrals of the unpolarized channels: line, kernel, channel, projection. |
| `one_loop_cut_integrals.m` | Cut one-loop integrals in closed form. |
| `splitting_kernels_helicity.m` | Splitting kernels, helicity. |
| `splitting_kernels_linear_gluon.m` | Splitting kernels, linearly polarized gluon. |
| `structure_function_projections.m` | From the photon tensor to the structure functions. |
| `transversity_qq_subtraction_lines.txt` | The same for transversity, qq. |
| `transversity_qqbar_subtraction_lines.txt` | The same for transversity, q qbar. |
| `two_linear_gluons_subtraction_lines.txt` | The same for two linearly polarized gluons. |
| `wait_for_mathematica_licence.sh` | Loaded by the other scripts: every Mathematica call waits for a free licence. |

