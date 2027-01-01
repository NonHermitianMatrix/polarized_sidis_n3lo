# Programs for the formulas of the report

They check formulas and numbers printed in `report/report.pdf`. Run them in this folder with Python 3 (mpmath, sympy). Run `lowest_order_traces.py` and then `lowest_order_and_quark_bubble.py` first: they write two files that others read. The small-qT programs need `PUBLISHED_DIR`, see `../published_alpha_s2/README.md`.

| File | What it does |
|---|---|
| `lowest_order_traces.py` | Dirac traces of the lowest order in D dimensions, independent of all other programs |
| `one_loop_examples.py` | The one-loop examples, at finite eps |
| `lowest_order_and_quark_bubble.py` | Lowest order and quark-bubble terms against the stored results |
| `kinematics.py` | Kinematics, projections, convolution lines |
| `distributions.py` | Distributions and the threshold logarithm |
| `tmd_functions_one_loop.py` | One-loop TMD functions |
| `explicit_formulas.py` | Explicit lowest-order formulas and the explicit small-qT formula |
| `method_formulas.py` | Formulas of the method sections |
| `threshold_coefficients_explicit.py` | Explicit coefficients of L0 ... L3 |
| `threshold_numbers.py` | Numbers of the coefficients of L0 ... L3 quoted in the report |
| `threshold_limit_alpha_s3.py` | The functions for s23 -> 0 against the closed coefficients of L0 ... L3 |

**Independent test at O(alpha_s^3):** `python3 threshold_limit_alpha_s3.py ../../results/alpha_s3/tables/line_x20o81_z323o405` compares the functions at s23 > 0, multiplied by s23, with the closed coefficients of L0 ... L3. The relative difference is at most 9.3e-5 at s23 = 1/12071 and 1.5e-3 at s23 = 1/757.
