# O(alpha_s^2) results

This folder contains the O(alpha_s^2) hats F1 and F2 of all six channels in closed form, as full functions of s, t, s23 and Q, for the spin pairs UU, XX, YY, HH.
Each entry is split into the distributions at s23 = 0 (`Delta`, `L0`, `L1`) and the regular part (`Regular`). The header of each file explains the notation.

| File | Channel |
|---|---|
| `hats_alpha_s2_qq.m` | quark -> same quark |
| `hats_alpha_s2_qqbar.m` | quark -> antiquark |
| `hats_alpha_s2_qqprime.m` | quark -> quark of another flavour |
| `hats_alpha_s2_qg.m` | quark -> gluon |
| `hats_alpha_s2_gq.m` | gluon -> quark |
| `hats_alpha_s2_gg.m` | gluon -> gluon |

For s23 > 0 the function is `Regular + L0/s23 + L1 ln(s23)/s23`. The plus distributions are defined on 0 < s23 < B; B = Q^2 in `../evaluate_alpha_s2.py`, which evaluates these files:

    python3 evaluate_alpha_s2.py qg 61/20 -13/25 3/10 Nf=5 spin=HH

HH is in the MSbar scheme with the first-order helicity restoration on quark lines.

All six agree with the reference results to 30 digits.
