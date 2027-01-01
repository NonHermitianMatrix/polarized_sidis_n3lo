# The O(alpha_s^2) calculation

This folder contains the scripts of the O(alpha_s^2) calculation by the same new method (no master integrals: real emission by direct angular integration, one loop by projection onto closed-form scalar integrals).
The results agree with the reference results to 30 digits in all six channels; they are in `results/alpha_s2/`.
The scripts read the integrands of the reference calculation (the `polarized_SIDIS/` folder of the repository SIDIS_dsigma_till_NLO), set by `REFERENCE_DIR` in `tools/setup_workdir.sh`.

| File | What it does |
|---|---|
| `check_angular_library.wls` | Check: the angular library against direct integration. |
| `check_endpoint_coefficients.wls` | Check: the endpoint coefficients against the reference. |
| `check_fixed_s23_real.wls` | Check: the real part at fixed s23 against the reference. |
| `library_angular_integrals.wl` | Library: angular integrals of the double-real emission at fixed s23. |
| `library_endpoint_s23_to_0.wl` | Library: the endpoint s23 -> 0 of those integrals, exact in eps. |
| `library_real_emission_evaluation.wl` | Library: evaluation of the real emission in factorized form. |
| `run_step1_decompose.sh` | Slurm script for step 1. |
| `run_step1_decompose_large_memory.sh` | Slurm script for step 1 with more memory. |
| `run_step4_all_pieces.sh` | Submits step 4 for all real pieces of a channel. |
| `run_step4_closed_form.sh` | Slurm script for step 4. |
| `run_step4_closed_form_v1.sh` | Slurm script for the earlier step 4. |
| `step1_decompose_real_integrands.wls` | Step 1: writes every real-emission integrand as a sum of simple monomials. |
| `step2_one_loop_virtual.wls` | Step 2: the one-loop virtual part with symbolic kinematics, no IBP. |
| `step3_double_real.wls` | Step 3: the double-real part of one sector. |
| `step3_double_real_v2.wls` | Later version of step 3. |
| `step4_closed_form_real_emission.wls` | Step 4: closed form of the real emission (production version, uses Ratracer as a linear solver). |
| `step4_closed_form_real_emission_v1.wls` | Earlier version of step 4. |
| `step5_assemble_hats.wls` | Step 5: assembles the closed-form hats F1, F2 of one channel. |
| `step5_fragmentation_measure_term.wls` | The fragmentation-measure term, checked route by route. |
| `step6_compact_final_form.wls` | Step 6: final compact form of the hats. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.

The job scripts load the cluster's module system with `. /u/local/Modules/default/init/modules.sh`; change this line to the one of your cluster, or delete it if `WolframKernel` is already in your path.
