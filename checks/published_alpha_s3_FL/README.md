# F_L at O(alpha_s^3) against the published third-order coefficient functions

The unpolarized O(alpha_s^3) hats, integrated over the transverse momentum, against the longitudinal coefficient functions of arXiv:2612.41861, at one point: x = 20/81, z = 323/405, muF = muR = Q, N = 3. All seven channels and all charge factors.

At fixed x and z the integral over qT is an integral over s23 along the line s = 61/20, t = s23 - 41/50, 0 < s23 < 2501/4050. The hats were computed at 21 values of s23 on this line.

**Result:** see `comparison.log`. Every line gives the value of this work, the published value and ratio - 1, for three integration rules (`tp21` is the rule quoted in the report). No factor was fitted: the overall normalization follows from the order-alpha_s function.

**What it does not test:** F_T at large qT, other values of x and z, polarized partons, the azimuthal terms, the axial couplings of Z and W, and the T-odd terms.

Run `python3 compare_with_published.py` to repeat the comparison from the stored numbers of this work. Without the evaluated published functions it prints only our values.

| File | What it is |
|---|---|
| `comparison.log` | the result |
| `compare_with_published.py` | integrates our functions over s23 and compares |
| `our_functions_on_line/function_values.txt` | F1, F2 at the 21 values of s23, per channel and power of Nf, cm1, cm2 (N = 3); the same with N as a symbol is in `results/alpha_s3/tables/line_x20o81_z323o405/` |
| `terms_at_s23_zero/terms_*.json` | the terms at s23 = 0 |
| `integration_rule/line_weights.json` | the weights of the integration (they do not use our functions) |

## `our_functions_on_line/`

| File | What it does |
|---|---|
| `submit_line.sh` | Submits the integrals at all points of the line |
| `job_integrals_on_line.sh` | Job script for integrals_on_line.wls |
| `integrals_on_line.wls` | Master integrals of one family at many points of one line |
| `job_integrals_on_line_parallel.sh` | The same for large families, with 16 processes |
| `integrals_on_line_parallel.wls` | The same for large families, with 16 processes |
| `matrices_on_line.sh` | Differential equations on the line |
| `subtraction_terms_on_line.sh` | Subtraction terms and assembly at the points of the line |
| `subtraction_terms_extra_points.sh` | The same for the four extra points |
| `flavour_change_on_line.sh` | q -> q' and q -> qbar' at the points of the line |
| `assemble_on_line.wls` | Sum over the families and subtraction terms |
| `assemble_flavour_change_on_line.wls` | The same for q -> q' and q -> qbar' |
| `write_function_values.wls` | Writes function_values.txt |

## `terms_at_s23_zero/`

| File | What it does |
|---|---|
| `evaluate_terms_at_zero.py` | Terms at s23 = 0 of qq, qg and gq on the line |

## `integration_rule/`

| File | What it does |
|---|---|
| `line_weights_start.py` | First step: basis functions and Gauss rule |
| `line_weights_base.py` | Second step: points and weights, 17 points |
| `line_weights.py` | Third step: points and weights, 21 points |
| `test_rule_at_alpha_s2.py` | Test of the rule at O(alpha_s^2), where the exact answer is known |

## `published_functions/`

| File | What it does |
|---|---|
| `read_published_files.wls` | Reads the published files as data |
| `read_published_files_start_point.wls` | The same at the start point of the solution |
| `read_wxf.py` | Reader of the WXF format |
| `read_published_system.py` | Reads the published linear system |
| `prepare_published_system.py` | Input files for the solution of the published system |
| `denominator_factors_part.wls` | Factors of the denominators, one part |
| `denominator_factors_join.wls` | Factors of the denominators, all parts |
| `prepare_kernels.py` | Input of published_system_kernels.c |
| `published_system_kernels.c` | Tables of the coefficients along the path |
| `solve_published_system.c` | Solves the published system along the path |
| `polylogarithms.py` | Numerical values of Goncharov polylogarithms |
| `published_closed_terms.py` | The published terms in closed form |
| `published_coupled_functions.py` | The published functions given by the linear system |
| `published_total.py` | Sum of the published terms |

The published files are not included; they are on Zenodo (see the paper). The scripts in `our_functions_on_line/` and `published_functions/` run in the working folder made by `tools/setup_workdir.sh`; they use the scripts of step 9.
