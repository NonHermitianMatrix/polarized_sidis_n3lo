# Tables of the O(alpha_s^3) results

Plain JSON files, one per point. Units: Q = 1, alpha_s^3 e_q^2 (the entry "NLO regular part": alpha_s^2 e_q^2). The program `../../evaluate_alpha_s3.py` reads them.

| File | Point (s, t, s23) | Content |
|---|---|---|
| `base_point.json` | 3, -1/2, 1/3 | F1, F2, unpolarized, all channels, at muF = muR = Q |
| `s23_3o10_hats.json` | 61/20, -13/25, 3/10 | F1, F2, all spin states, with scales |
| `s23_3o10_structure_functions.json` | the same | F_T, F_L, F_cos(phi), F_cos(2phi) and the polarized ones, photon exchange, with scales |
| `s23_3o10_photon_Z_W.json` | the same | structure functions for photon, Z and W exchange, at muF = muR = Q (numbers for N = 3, five flavours, sin^2(theta_W) = 0.2232) |
| `s23_317o200_*.json` | 61/20, -13/25, 317/200 | the same at small transverse momentum |
| `line_x20o81_z323o405/line_<s23>.json` | 61/20, s23 - 41/50, s23 | F1, F2, unpolarized, 20 values of s23 at fixed x = 20/81, z = 323/405 |

**Format.** `results` is a tree: spin state, channel, function. At the end of each branch is a list of terms. A term `[a, b, c, d, e, f, g, "x"]` stands for

    x * N^a * (N^2-1)^b * Nf^c * cm1^d * cm2^e * LF^f * LR^g

and the function is the sum of the terms. N is the number of colors and Nf the number of light flavors. cm1 and cm2 are the sums over the other quark flavors of e_f/e_q and (e_f/e_q)^2. LF = ln(muF^2/Q^2) and LR = ln(muR^2/muF^2). For q -> q' (`qp`) and q -> qbar' (`qpb`), cm1 = r and cm2 = r^2 with r = e_q'/e_q.

**Spin states.** UU unpolarized; HH both partons longitudinally polarized; TT transversely polarized quarks; "linear gluon in/out" linearly polarized incoming or detected gluon; "T-odd" one parton with helicity and one linearly polarized gluon (`gg34`, `gg43`: which of the two gluons has the helicity; see the paper). Use "HH, standard MSbar" with standard polarized parton distributions; "HH" alone does not contain the second-order scheme term. The entries `loop ...` and `same side ...` are parts that Z and W exchange needs separately.

**Photon, Z and W.** The branches are: boson (photon, Z, W, or the photon-Z interference, which contains both orders), channel with the flavour of the quark, polarization, function. `hp1` means that the incoming parton has a definite helicity, `hp0` that it is unpolarized; `hk` is the same for the detected parton. `FT`, `FL`, `Fcos`, `Fcos2` belong to the symmetric part of the photon tensor and `FLL`, `FLLcos` to the antisymmetric part. Channel names: `gqbar` is g -> qbar; `qp u -> c` is q -> q' with incoming u and detected c; for W, `change` means that the detected quark has another flavour than the incoming one, `same` that it has the same flavour, and `pair on p`, `pair on k` say on which quark line both W vertices sit. The quark couplings are included (arXiv:2510.00100): photon v = e_q; Z v = T3 - 2 e_q sin^2(theta_W), a = T3; W per |V|^2. The coupling of the lepton and the propagators are not included. Closed loops with one axial vertex are left out. Entries that are zero are left out.

The terms at s23 = 0 (distributions) are not in these tables, see `../threshold_distributions.m`.
