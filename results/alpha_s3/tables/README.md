# Tables of the O(alpha_s^3) results

Plain JSON files, one per point. Units: Q = 1, alpha_s^3 e_q^2 (the entry "NLO regular part": alpha_s^2 e_q^2). The program `../../evaluate_alpha_s3.py` reads them.

| File | Point (s, t, s23) | Content |
|---|---|---|
| `base_point.json` | 3, -1/2, 1/3 | F1, F2, unpolarized, at muF = muR = Q; q -> q' and q -> qbar' at this point are in `../points/base_point/` |
| `s23_3o10_hats.json` | 61/20, -13/25, 3/10 | F1, F2, all spin states, with scales |
| `s23_3o10_structure_functions.json` | the same | F_T, F_L, F_cos(phi), F_cos(2phi) and the polarized ones, photon exchange, with scales |
| `s23_317o200_*.json` | 61/20, -13/25, 317/200 | the same at small transverse momentum |
| `line_x20o81_z323o405/line_<s23>.json` | 61/20, s23 - 41/50, s23 | F1, F2, unpolarized, 20 values of s23 at fixed x = 20/81, z = 323/405 |

**Format.** `results` is a tree: spin state, channel, function. At the end of each branch is a list of terms. A term `[a, b, c, d, e, f, g, "x"]` stands for

    x * N^a * (N^2-1)^b * Nf^c * cm1^d * cm2^e * LF^f * LR^g

and the function is the sum of the terms. N is the number of colors and Nf the number of light flavors. cm1 and cm2 are the sums over the other quark flavors of e_f/e_q and (e_f/e_q)^2. LF = ln(muF^2/Q^2) and LR = ln(muR^2/muF^2). For q -> q' (`qp`) and q -> qbar' (`qpb`), cm1 = r and cm2 = r^2 with r = e_q'/e_q.

**Spin states.** UU unpolarized; HH both partons longitudinally polarized; TT transversely polarized quarks; "linear gluon in/out" linearly polarized incoming or detected gluon; "T-odd" one parton with helicity and one linearly polarized gluon (`gg34`, `gg43`: which of the two gluons has the helicity; see the paper). Use "HH, standard MSbar" with standard polarized parton distributions; "HH" alone does not contain the second-order scheme term. The entries `loop ...` and `same side ...` are parts that Z and W exchange needs separately.

The terms at s23 = 0 (distributions) are not in these tables, see `../threshold_distributions.m`.
