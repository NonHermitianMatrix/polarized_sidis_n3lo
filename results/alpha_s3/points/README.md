# O(alpha_s^3) results at more points

Q = mu = 1 (except where scales are kept), units alpha_s^3 e_q^2, Mathematica expressions. N (SUNN), Nf, cm1 and cm2 are symbols.

| Folder | Point | Transverse momentum |
|---|---|---|
| `base_point/` | s = 3, t = -1/2, s23 = 1/3 | qT^2 = 0.37; q -> q' and q -> qbar' (`hatqo_*`); the other channels are in the folder above |
| `s23_3o10/` | s = 61/20, t = -13/25, s23 = 3/10 | qT^2 = 0.40 |
| `s23_317o200/` | s = 61/20, t = -13/25, s23 = 317/200 | qT^2 = 0.00051, used for the comparison with the small-qT limit |
| `line_x20o81_z323o405/` | s = 61/20, t = s23 - 41/50, 20 values of s23 from 1/12071 to 92/149 | qT^2 from 0.774 down to 0.0001; unpolarized only (`hat518_*`, `hatqo_*`; `fhat_*.txt` lists the first as numbers for N = 3); used for the comparison of F_L in `checks/published_alpha_s3_FL/` |

| File | What it contains |
|---|---|
| `hat518_*` | unpolarized F1, F2: qq, q qbar, qg, gq, gg |
| `hat518xx_*`, `hat518xb_*` | transversely polarized quarks: qq, q qbar |
| `hat518HH_*` | two longitudinally polarized partons |
| `hat518LLI_*`, `hat518LLO_*`, `hat518LL_*` | linearly polarized gluon: incoming, detected, both |
| `hat518TOd_*` | T-odd terms |
| `hatqo_*`, `hatqoHH_*` | q -> q' and q -> qbar', unpolarized and longitudinally polarized (cm1 = r, cm2 = r^2, r = e_q'/e_q) |
| `hatz2_*` | second-order helicity term that converts to the standard MSbar scheme |
| `hatmu_*` | dependence on LF = ln(muF^2/Q^2) and LR = ln(muR^2/muF^2), and helicity in the standard MSbar scheme |
| `hatz_<SET>_*`, `hatzmu_<SET>_*` | projections needed for the azimuthal terms, one file per set, without and with scales |
| `hatsf_*` | **structure functions**: F_T, F_L, F_cos(phi), F_cos(2phi), F_LL, F_LL,cos(phi) |
| `hatew_*` | the same for photon, Z and W exchange, at muF = muR = Q |

The poles cancel to about 40 digits at the first point (files with `hz100c`). At the second point the largest relative remainder is 8e-10 (T-odd terms). The helicity files `hat518HH_*` do not contain the second-order scheme term; use the entries "standard MSbar" of `hatmu_*` with standard polarized parton distributions. The same numbers as plain tables are in `../tables/`.
