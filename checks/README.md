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

| Folder | What it contains |
|---|---|
| `small_qT_limit/` | O(alpha_s^3) functions against the published limit of small transverse momentum (independent test of the finite parts) |
| `published_alpha_s3_FL/` | O(alpha_s^3) functions integrated over qT against the published F_L of arXiv:2612.41861 at one point (x, z), all channels |
| `published_alpha_s2/` | O(alpha_s^2) functions against published coefficient functions |
| `report_examples/` | programs for the worked examples and formulas of the report; they also contain the test of the limit s23 -> 0 |
| `colour_and_flavour_structure/` | N = 1 test and quark-bubble test |
| `gauge_and_ward_identity/` | gauge-parameter independence and photon Ward identity of the q qbar channel |
| `logs/` | output of the colour, flavour and pole checks |

## `colour_and_flavour_structure/`

| File | What it does |
|---|---|
| `check_colour_at_N_equal_1.py` | N^3 (N^2 - 1) F must vanish at N = 1 and N = -1: `python3 check_colour_at_N_equal_1.py ../../results/alpha_s3/final_hats_alpha_s3_all_channels.m` |
| `check_colour_at_N_equal_1.wls` | the same in Mathematica, in the working folder |
| `check_nf_bubble.wls` | Nf^2 and cm2*Nf parts against the O(alpha_s^2) result times the quark bubble |

## `gauge_and_ward_identity/`

| File | What it does |
|---|---|
| `check_gauge_parameter_reduction.sh` | reduces the gauge-parameter part of the q qbar channel |
| `check_gauge_parameter_production_ibp.sh` | the same with the equations of the main calculation |
| `check_gauge_parameter_transport.sh` | values of these integrals at the base point |
| `sum_gauge_parameter_over_families.wls` | sum over the families: must be zero |
| `check_ward_identity_qqbar.sh` | reduction for the Ward identity of the q qbar channel |
| `map_coefficients_to_production_masters.wls` | helper of both checks |
| `sum_ward_identity_over_families.wls` | sum over the families: must be zero |

The `.wls` and `.sh` files of these two folders run in the working folder made by `tools/setup_workdir.sh`. `run_commands.txt` gives the commands that were used.
