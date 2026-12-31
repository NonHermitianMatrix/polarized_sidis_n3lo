# Checks

This folder contains the independent checks of the final results, and their output in `logs/`.

| Check | Result |
|---|---|
| The Nf^2 and cm2*Nf parts of the qq channel, predicted from the O(alpha_s^2) result times the quark bubble on the gluon line | agree to 19-30 digits |
| Furry's theorem: no cm1*Nf term in the quark channels | holds |
| Colour structure of the gg (1+cm1)^2 term: proportional to N^2 (N^2-1)(N^2-4) | holds exactly |
| N^3 (N^2 - 1) F vanishes at N = 1 and N = -1 for every term (each colour graph with a gluon vanishes at N = 1) | holds in all channels to 1e-16 |
| Gauge-parameter independence of the q qbar sum over all 108 families, and the photon Ward identity (photon index contracted with q) | every term is zero through eps^0 (exact zeros or below 1e-17) |
| Cancellation of the eps poles against the counterterm (in steps 6 and 7) | holds to 1e-18 |

| File | What it does |
|---|---|
| `check_colour_N1_absolute.wls` | Same check with absolute sizes. |
| `check_colour_N1_duplicates.wls` | Same check for duplicated entries. |
| `check_colour_N1_per_family.wls` | Same check family by family (to find the failing piece). |
| `check_colour_N1_rebuild_sum.wls` | Rebuilds the gluon sum to find the cause of a failing N = 1 test. |
| `check_colour_at_N_equal_1.py` | Python version of the N = 1 check on the final hats file. |
| `check_colour_at_N_equal_1.wls` | Check: N^3 (N^2 - 1) F must vanish at N = 1 and N = -1, term by term. |
| `check_gauge_parameter_production_ibp.sh` | Gauge check: same with the production IBP system. |
| `check_gauge_parameter_reduction.sh` | Gauge check: reduces the gauge-parameter part of the q qbar channel. |
| `check_gauge_parameter_transport.sh` | Gauge check: transports the gauge-parameter part. |
| `check_nf_bubble.wls` | Check: the Nf^2 and cm2*Nf parts against the O(alpha_s^2) result times the quark bubble. |
| `check_ward_identity_qqbar.sh` | Ward-identity check of the q qbar channel. |
| `map_coefficients_to_production_masters.wls` | Helper for the gauge and Ward checks: moves coefficients onto the production masters. |
| `sum_ward_identity_over_families.wls` | Helper for the Ward check: sums over families. |

The final sums of the gauge and Ward checks were made by `x399_xisum.wls` and `x251d_wisum.wls`, which are in `archive/` under their original names.

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.

## Later checks

| Folder | What it contains |
|---|---|
| `small_qT_limit/` | the O(alpha_s^3) hats against the published small-qT limit (independent test of the finite parts) |
| `published_alpha_s3_FL/` | the O(alpha_s^3) hats integrated over qT against the published F_L of arXiv:2612.41861 at one point (x, z), all channels |
| `published_alpha_s2/` | the O(alpha_s^2) hats against published coefficient functions |
| `report_examples/` | programs for the worked examples of the report |
