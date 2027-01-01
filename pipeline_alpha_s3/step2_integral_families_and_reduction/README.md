# Step 2: integral families and reduction

This folder contains the scripts that reduce the summed integrand of each family to master integrals. Kira writes the integration-by-parts (IBP) equations, Ratracer solves them together with the amplitude, and the result is the list of master integrals of each family with their coefficients. The same tools also give the differential equations of the masters in s23.

| File | What it does |
|---|---|
| `read_amplitude_coefficients_gluon.wls` | Same for the gluon channels. |
| `read_amplitude_coefficients_quark.wls` | Reads the Ratracer output back into Mathematica: master integrals and their coefficients in the amplitude. |
| `run_family_reduction_array.sh` | Slurm array: one integral family per task, runs the full reduction of that family. |
| `run_family_reduction_stages.sh` | The reduction chain of one family: Kira equations, Ratracer, coefficients, derivatives of the master integrals, repeated until the system closes. |
| `run_gluon_family_reduction.sh` | Reduction of one family for the gluon channels (production version; stops if Kira does not finish cleanly). |
| `run_gluon_family_reduction_v1.sh` | Reduction of one family for the gluon channels (first version). |
| `run_gluon_reduction_gg.sh` | Runs the gluon-family reduction for the gg channel over the list of families. |
| `run_gluon_reduction_qg_gq.sh` | Runs the gluon-family reduction for the qg and gq channels over the list of families. |
| `run_kira_export_ibp_system.sh` | Runs Kira to generate and export the integration-by-parts (IBP) system of a family. |
| `run_kira_reduction.sh` | Runs a plain Kira reduction of a family. |
| `run_ratracer_amplitude_reduction_gluon.sh` | Same for the gluon channels. |
| `run_ratracer_amplitude_reduction_quark.sh` | Runs Ratracer on the exported IBP system plus the amplitude equations (quark channels). |
| `run_ratracer_derivative_equations.sh` | Ratracer reduction of the derivative equations in one variable. |
| `run_ratracer_numerator_basis.sh` | Ratracer reduction of candidate master integrals with numerators. |
| `write_kira_family_config_gluon.wls` | Same for the gluon channels. |
| `write_kira_family_config_gluon_v2.wls` | Same with a smaller seed margin for high-rank gluon integrals (the version used in production). |
| `write_kira_family_config_quark.wls` | Writes the Kira configuration (family, kinematics, list of integrals) of one family, quark channels. |
| `write_master_derivative_equations.wls` | Writes the derivatives of the master integrals as equations, so that Ratracer gives the differential equations. |
| `write_ratracer_equations_gluon.wls` | Same for the gluon channels. |
| `write_ratracer_equations_quark.wls` | Writes the summed amplitude of one family as equations for Ratracer, quark channels. |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `rerun_family_F41_gluon_larger_seeds.sh` | The same fix for family F41 (gg channel). |
| `rerun_gluon_reduction_larger_seeds.sh` | Reruns a gluon reduction with a larger seed range when a pseudo-master was left over. |
| `run_family_reduction_gluon_only_families.sh` | Reduction of the three families that exist only in the gluon channels (F149, F150, F151). |
| `run_gluon_reduction_at_point.sh` | Gluon-channel reduction at the point s23 = 1/3 only. |
| `run_ratracer_amplitude_reduction_gluon_no_optimize.sh` | Same without the 'optimize' pass (needed when that pass aborts). |
| `run_ratracer_reduction_at_point_no_optimize.sh` | Ratracer reduction with s, t and s23 all fixed, without 'optimize'. |
| `write_kira_family_config_gluon_only_families.wls` | Kira configuration for those families. |
| `write_ratracer_equations_gluon_only_families.wls` | Ratracer equations for those families. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
