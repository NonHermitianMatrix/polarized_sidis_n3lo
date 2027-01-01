# O(alpha_s^3) results

| Folder | What it contains |
|---|---|
| `tables/` | all results at 23 points as plain tables (JSON): every spin state, scales, structure functions, photon, Z and W exchange, read by `../evaluate_alpha_s3.py` |
| `starting_values/` | starting values of the integrals of all 113 families |
| `threshold_distributions.m` | closed formulas for the coefficients of the distributions L0 ... L3 at s23 = 0 (the header of the file explains the notation) |

The file below contains F1 and F2 at the base point s = 3, t = -1/2, s23 = 1/3, with Q = mu = 1, in units of alpha_s^3 e_q^2. In this repo "hat" means a partonic structure function, F1-hat or F2-hat.

| File | What it contains |
|---|---|
| `final_hats_alpha_s3_all_channels.m` | **The final result.** For every channel (qq, q qbar, qg, gq, gg) and for F1 and F2: N^3 (N^2 - 1) times the hat as a polynomial in N, Nf, cm1, cm2 (key `DtimesF`), and the value at N = 3 (key `atN3`), 12 significant digits. |

Nf is the number of light flavours. cm1 and cm2 come from closed quark loops attached to one or two photons (charge moments divided by e_q^2; a loop without a photon gives Nf). N is the number of colours (SUNN in the files).

Values at N = 3:

| Channel | F1 | F2 |
|---|---|---|
| qq | -20.9561310682 + 2.91123714749 Nf - 0.0549512296958 Nf^2 + 0.0100731131558 cm1 + 0.0159001829234 cm2 - 0.000122929713089 cm2 Nf | -12.2143522976 + 1.70751768512 Nf - 0.0344120576078 Nf^2 + 0.00782760452974 cm1 + 0.0163995906433 cm2 - 0.000109582856171 cm2 Nf |
| q qbar | 0.402623539398 + 0.00153268504539 Nf | -0.101015654524 + 0.0134785605971 Nf |
| qg | 5.10882826349 + 0.318881697954 Nf - 0.00278844086711 cm1 + 0.0263276648564 cm2 | 2.78120466646 + 0.169975053004 Nf + 0.000945848964137 cm1 + 0.0175025403338 cm2 |
| gq | 3.96830774017 + 0.240729149146 Nf - 0.00100835748509 cm1 + 0.00450363349387 cm2 | 2.38789004104 + 0.227885775370 Nf - 0.00206977254913 cm1 + 0.00241123936630 cm2 |
| gg | (1 + cm2)(0.202045390597 - 0.000281038893713 Nf) - 0.0129602382587 (1 + cm1)^2 | (1 + cm2)(0.230500109454 - 0.000135623872418 Nf) - 0.00753679988602 (1 + cm1)^2 |

The files are Mathematica expressions; read them with `Get["final_hats_alpha_s3_all_channels.m"]`.
