# Step 6: quark channels: sum, counterterms and hats

This folder contains the scripts that add up the results of all families for the quark channels (qq and q qbar), build the mass-factorization counterterm, check that the eps poles cancel, and give the finite hats F1 and F2. The scripts whose names start with `ct_input_` make the inputs of the counterterms (the lower-order forward functions); the counterterm scripts for the gluon channels are here too, because they share the same libraries.

| File | What it does |
|---|---|
| `born_full_colour.wls` | Born forward functions of the channels in the same normalization. |
| `convert_sum_to_counterterm_units.wls` | Puts the family sum in the same units as the counterterm. |
| `counterterm_convolution_lines.wls` | Convolutions of the kernels with the lower-order results (one line of the counterterm per run). |
| `counterterm_convolution_lines_gluon_channels.wls` | Counterterm convolution lines for the gluon channels (writes ctl/). |
| `counterterm_full_colour.wls` | Assembles the full-colour counterterm of the quark channels. |
| `counterterm_one_loop_part.wls` | One-loop part of the mass-factorization counterterm. |
| `counterterm_one_loop_part_exact.wls` | One-loop part of the counterterm of qq and q qbar, exact (ct1x.m; replaces the numerical version). |
| `counterterm_one_loop_part_gluon_channels.wls` | The same for the gluon channels (ct1g.m). |
| `ct_input_born_d_dimensions.wls` | Counterterm input: the Born term in D dimensions in the photon projections (born.m). |
| `ct_input_fermion_chain_types.wls` | Counterterm input: fermion-chain type of every one-loop diagram (for the flavour sums). |
| `ct_input_one_loop_coefficients.wls` | Counterterm input: reads the one-loop reductions and writes the one-loop forward functions (K1fc4.m). |
| `ct_input_one_loop_coefficients_flavour_sums.wls` | Counterterm input: their coefficients (K1fc_q.m). |
| `ct_input_one_loop_coefficients_gg.wls` | Counterterm input: gg one-loop coefficients only where they are needed (at the point and on the convolution lines). |
| `ct_input_one_loop_coefficients_v1.wls` | Counterterm input: reads the one-loop reductions (first version, called by the Kira driver). |
| `ct_input_one_loop_integrands_flavour_sums.wls` | Counterterm input: flavour-summed one-loop integrands for the gluon-channel counterterms. |
| `ct_input_one_loop_integrands_gg.wls` | Counterterm input: the same one-loop integrands for gg. |
| `ct_input_one_loop_integrands_quark_channels.wls` | Counterterm input: one-loop forward integrands at full colour (qq, q qbar, qg, gq), in one-loop families. |
| `ct_input_run_flavour_sums.sh` | Runs the three flavour-sum scripts in order. |
| `ct_input_run_kira_one_loop_families.sh` | Counterterm input: Kira reductions of those one-loop families. |
| `ct_input_run_kira_one_loop_gg.sh` | Counterterm input: Kira reductions of the gg one-loop families. |
| `ct_input_two_loop_forward_function.wls` | Counterterm input: the O(alpha_s^2) forward function at the point in closed form (w2G.m). |
| `ct_input_two_loop_forward_function_gluon_channels.wls` | The same for the gluon-channel counterterms (w2Gg.m). |
| `multiple_polylog_library.m` | Library: exact multiple polylogarithms used in the counterterms. |
| `pole_cancellation_check.wls` | Checks that the eps poles of the family sum cancel against the counterterm. |
| `quark_channel_hats.wls` | Finite part: the quark-channel hats F1, F2 at the point. |
| `run_counterterm_convolution_lines.sh` | Slurm array over the counterterm lines. |
| `run_counterterm_convolution_lines_gluon_channels.sh` | Slurm array over the gluon-channel counterterm lines. |
| `run_counterterm_one_loop_part_gluon_channels.sh` | Runs the gluon-channel one-loop counterterm part. |
| `run_quark_sum_poles_hats.sh` | Runs the quark sum, units, pole check and hats in one go (the production run). |
| `splitting_kernels.m` | Library: splitting kernels per flavour. |
| `splitting_kernels_with_gluon_nlo.m` | Library: splitting kernels including the NLO kernels of the gluon channels. |
| `sum_families_quark_channels.wls` | Adds up the cut amplitudes of all families for the quark channels. |
| `word_integrator.m` | Library: integrates words of polylogarithms (used by the counterterms). |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `contribution_per_family.wls` | Shows the contribution of each family to keys that fail the pole check (used to find errors). |
| `ct_input_one_loop_coefficients_gg_v1.wls` | Counterterm input: gg one-loop coefficients (first version). |
| `sum_families_quark_channels_v1.wls` | Earlier version of the family sum. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
