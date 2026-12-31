# F_L at O(alpha_s^3) against the published third-order coefficient functions

The unpolarized O(alpha_s^3) hats, integrated over the transverse momentum, against the longitudinal coefficient functions of arXiv:2612.41861, at one point: x = 20/81, z = 323/405, muF = muR = Q, N = 3. All seven channels and all charge factors.

At fixed x and z the integral over qT is an integral over s23 along the line s = 61/20, t = s23 - 41/50, 0 < s23 < 2501/4050. The hats were computed at 21 values of s23 on this line.

**Result:** see `compare.log`. Every line gives the value of this work, the published value and ratio - 1, for three integration rules (`tp21` is the rule quoted in the report). No factor was fitted: the overall normalization follows from the order-alpha_s function.

**What it does not test:** F_T at large qT, other values of x and z, polarized partons, the azimuthal terms, the axial couplings of Z and W, and the T-odd terms.

| File | What it is |
|---|---|
| `nodes.txt` | the hats F1, F2 at the 21 values of s23, per channel and power of Nf, cm1, cm2 (N = 3) |
| `compare.log`, `y211_cmp.py` | the comparison and the script that makes it |
| `line_weights*.py`, `line_weightsT.json` | the integration rules (they do not use the hats) |
| `y209_*` | the terms at s23 = 0 |
| `y200b_*`, `y200f*` | master integrals at all points from one solution of the differential equations along the line |
| `y225_*`, `y210_nodes.wls`, `y217_final.sh` | sums over the families, table of node values, final job |
| `y204*`, `y206*`, `y207*`, `y208*`, `y212*`, `y213b*`, `y214*` | evaluation of the published functions at the point |
| `fl3_test.py` | the same integration rule at O(alpha_s^2), where the exact answer is known |

The full hats at the 20 new points, with N, Nf, cm1 and cm2 as symbols, are in `results/alpha_s3/points/line_x20o81_z323o405/`. The published files are not included; they are on Zenodo (see the paper). The scripts keep their original names and contain placeholders for paths and accounts.
