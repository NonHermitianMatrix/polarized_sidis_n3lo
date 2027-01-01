# The O(alpha_s^3) calculation

This folder contains every script of the O(alpha_s^3) calculation, in the order in which they run:

| Folder | What it does |
|---|---|
| `step1_diagrams_and_integrands/` | Generates all diagrams and turns them into integrands, summed per integral family. |
| `step2_integral_families_and_reduction/` | Reduces each family to master integrals with Kira and Ratracer. |
| `step3_differential_equations/` | Brings the differential equation of each family (in s23) to Fuchsian form. |
| `step4_boundary_constants/` | Computes the boundary values of the masters at s23 = 0 from the method of regions. |
| `step5_transport_to_physical_point/` | Solves the differential equation from s23 = 0 to s23 = 1/3. |
| `step6_quark_channels_sum_and_counterterms/` | Quark channels: sum over families, counterterms, pole check, hats. |
| `step7_gluon_channels/` | Gluon channels: the same steps. |
| `step8_final_hats/` | Writes the final hats of all channels, and the terms at s23 = 0. |
| `step9_any_point_spin_azimuth/` | Evaluates the result at any point s, t, s23 > 0; polarized partons, scales, azimuthal terms, Z and W. |
| `data/` | Lists and tables that the scripts read. |
| `run_one_family.sh` | Steps 2 to 5 for one integral family. |
| `run_region_census.sh` | The regions of all integrals at s23 = 0 (Python only). |
| `run_sums_and_hats.sh` | Steps 6 to 8 at the base point. |
| `commands_per_family.tsv` | For each of the 113 families, the commands that were used in steps 2 to 7, in order of time. |

The main scripts of a step are directly in its folder. Scripts for single families, repairs and older versions are in the subfolder `special_cases/`.
Every script starts with a comment that says what it does, what it reads and what it writes. Many of these comments use the old file names (see `file_map.tsv` in the main folder).

## From nothing to the result

Everything below runs in the folder `detector_test/nnlo/` that `tools/setup_workdir.sh` makes (see the main README). Add your own account and partition options to the `sbatch` lines; `run_commands.txt` in each step folder shows the memory and time that were used. The calculation took about 14 000 core-hours in total, including repeated runs and tests. Most of this is step 2 for the gluon channels and step 4.

The base point is s = 3, t = -1/2, s23 = 1/3, Q = 1. Steps 2 to 8 work on the line s = 3, t = -1/2, where the equations depend on s23 and eps only. Step 9 then goes to any other point.

### Step 1: diagrams and integrands

    cd ../as3_step0                                                       # amplitudes are written here
    for c in qq qqbar qg gq gg; do E40_CH=$c WolframKernel -noprompt -script generate_two_loop_diagrams.wls; done
    cd ../nnlo
    sbatch --array=1-30 run_two_loop_integrands.sh qq UU                  # the same for qqbar, qg, gq, gg, and "qq XX"
    sbatch --array=1-40 run_map_diagrams_to_families.sh raw_qq_UU 4000 40 # the same for the other folders raw_*
    WolframKernel -noprompt -script sum_integrands_per_family_quark_channels.wls qq UU      # qq, qqbar
    sbatch --array=1-16 run_sum_integrands_gluon_channels.sh qg           # qg, gq, gg
    sbatch run_sum_integrands_gluon_channels.sh qg merge

- "UU" means unpolarized, "XX" two transversely polarized quarks. Number of diagrams: 4000 (qq), 1504 (q qbar), 3613 (qg and gq), 3348 (gg).
- Several jobs can work on one channel at the same time; each takes the next free diagram.
- Set `XX_TSTOP` (in seconds) below the time limit of the job; after this time a job starts no new diagram. If a job is stopped in the middle of a diagram, delete the folder `raw_<channel>_<spin>/lock` when no job is running and start the jobs again; finished diagrams are kept.
- The list of integral families `allch_e/families.m` is in the repo. To make it again, run `collect_propagator_sets.wls raw_qq_UU raw_qq_XX raw_qqbar_UU raw_qg_UU raw_gq_UU raw_gg_UU` and then `build_integral_families.wls`, before the mapping. Families F149, F150, F151 occur in the gluon channels only.
- Result: `allch_e/fs_qq_UU/<family>.m`, `allch_e/fs_qqbar_UU/`, `allch_e/gch/fs_qg_UU/`, and so on.

### Steps 2 to 5: every integral family

    sbatch -c 12 --mem=96G -t 24:00:00 run_one_family.sh F66

This makes the reduction, the differential equation, the constants at s23 = 0 and the integrals at s23 = 1/3 (`Kfam/F66_sl_tr200.m`). The families are independent of each other. They are listed in `fams_all.txt` in the working folder (113 families).

- **The regions at s23 = 0** are in `data/region_tables/` (in the working folder: `allch_e/`). To make them again, run `run_region_census.sh blocks` after the block search of step 3 for all families, and `run_region_census.sh masters` after `master_list_for_regions.wls`. This needs Python with numpy, scipy and sympy, and no cluster.
- **Numerator basis.** For 50 families the differential equation has a better form if some integrals with dots are replaced by integrals with numerators. For these families run, after step 3, `run_numerator_basis.sh`, `run_numerator_basis_blocks.sh`, `run_numerator_basis_frame.sh`, and after step 4 `carry_constants_to_numerator_basis.wls`; the files then have the ending `_slnb` in place of `_sl`.
- **The list of master integrals.** The region tables are numbered by the master integrals of the original run (`allch_e/masters_g.txt`). The reduction can give another list, for example if one more relation is found. Both lists are correct, but the tables do not fit then. `run_one_family.sh` compares the lists and stops if they differ. In this case, run step 2 again with `KIRA_KEEP=1` (this keeps the equations of all passes, as in many of the original runs), or make the region tables again for this family.
- **Special cases.** Some families needed larger seeds in the reduction, a greater depth in eps, or a later version of a script. `commands_per_family.tsv` gives the commands of every family in order of time. If a result was computed more than once, the last command counts.

### Step 6: counterterms of the quark channels

Run in this order: `run_one_loop_diagrams_and_integrands.sh` for each channel; `ct_input_born_d_dimensions.wls`, `ct_input_fermion_chain_types.wls`; `ct_input_one_loop_integrands_quark_channels.wls`, `ct_input_run_kira_one_loop_families.sh`, `ct_input_one_loop_coefficients.wls` (one-loop forward functions); `born_full_colour.wls`, `counterterm_one_loop_part_exact.wls`, `ct_input_two_loop_forward_function.wls`; `counterterm_convolution_lines.wls` (one job per line); `counterterm_full_colour.wls`.

These one-loop scripts also give the O(alpha_s^2) functions. So the lower order that enters the O(alpha_s^3) result is computed here as well and is not taken from another calculation.

### Step 7: gluon channels

    sbatch --array=1-163 -c 8 --mem=128G run_gluon_reduction_qg_gq.sh     # reduction; the same for run_gluon_reduction_gg.sh
    sbatch --array=1-110 run_gluon_transport_v1.sh logs_x01/family_lists/gluon_transport_all.txt _g1,_g2
    sbatch --array=1-14 run_gluon_transport.sh logs_x01/family_lists/gluon_transport_more_digits.txt _g1,_g2    # families that need more digits
    sbatch --array=1-9 run_move_gluon_coefficients.sh logs_x01/family_lists/shared_masters.txt
    sbatch --array=1-12 run_counterterm_convolution_lines.sh logs_x01/family_lists/subtraction_lines_gluon_a.txt
    sbatch --array=1-12 --export=ALL,X220_SGG=1 run_counterterm_convolution_lines_gluon_channels.sh logs_x01/family_lists/subtraction_lines_gluon_b.txt

The master integrals are the same as in the quark channels, so only the coefficients are new. The one-loop input of the counterterms comes from step 6: `ct_input_run_flavour_sums.sh`, `ct_input_run_kira_one_loop_gg.sh`, `ct_input_one_loop_coefficients_gg.wls`, `ct_input_two_loop_forward_function_gluon_channels.wls`, `run_counterterm_one_loop_part_gluon_channels.sh`.

### Steps 6 to 8: sums and hats

    sbatch -c 2 --mem=64G -t 8:00:00 run_sums_and_hats.sh

The script adds up the families, checks that the poles in eps cancel against the counterterms, and writes F1 and F2 of all channels to `hats_as3_all_clean.m`. Compare it with `results/alpha_s3/final_hats_alpha_s3_all_channels.m`.

### Step 9: any other point, spin, scales, azimuth, Z and W

    bash evaluate_unpolarized.sh 61/20 -13/25 3/10

See the README of `step9_any_point_spin_azimuth/`.

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit together in that folder, not in the folders of this repo.
