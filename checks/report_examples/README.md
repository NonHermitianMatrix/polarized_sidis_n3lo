# Programs for the formulas of the report

They check formulas and numbers printed in `report/report.pdf`. Run them in this folder with Python 3 (mpmath, sympy). Run `c1_tree.py` and then `c3_lo_nf.py` first: they write `tree.pkl` and `lo.pkl`, which others read.

| File | What it checks |
|---|---|
| `c1_tree.py` | Dirac traces of the lowest order in D dimensions, independent of all other code |
| `c2_examples.py` | one-loop examples, at finite eps |
| `c3_lo_nf.py` | lowest order and quark-bubble terms against the stored results |
| `c4_kin.py` | kinematics, projections, convolution lines |
| `c5_dist.py` | distributions and the threshold logarithm |
| `c6_tmd.py` | one-loop TMD functions (needs `PUBLISHED_DIR`, see `../published_alpha_s2/README.md`) |
| `c7_explicit.py` | explicit lowest-order formulas and the explicit small-qT formula |
| `c8_formalism.py` | formulas of the method sections (a few minutes) |
| `c9_threshold.py`, `c10_numbers.py` | the coefficients of the distributions L0 ... L3 at s23 = 0 |
| `c11_newchannels.py` | rows of the tables for q -> q' and q -> qbar'; needs a copy of `hatqo_*.m` from `results/alpha_s3/points/` in `../small_qT_limit/` |
| `c12_line.py` | **independent test at O(alpha_s^3):** the functions at s23 > 0, multiplied by s23, against the closed coefficients of L0 ... L3: `python3 c12_line.py ../../results/alpha_s3/tables/line_x20o81_z323o405`. The relative difference is at most 9.3e-5 at s23 = 1/12071 and 1.5e-3 at s23 = 1/757. |
