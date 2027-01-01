# Exact forms

Two parts of the O(alpha_s^3) result that were known only as numbers, or needed a numerical integral, in exact form.

## `counterterm_lines/`: the subtraction terms

The collinear subtraction terms are integrals of the O(alpha_s^2) function along a line in (s, t, s23). `line_integral_closed_form.py` does such an integral exactly: the result is a finite sum of algebraic functions of s, t, s23 times multiple polylogarithms of weight three or less (so ln, Li2 and Li3). The method is explained in the report, section "The line integrals in closed form".

| File | What it does |
|---|---|
| `line_integral_closed_form.py` | The closed form of one line integral in logarithms, Li2 and Li3 |
| `compare_with_numerical_integration.py` | Compares the closed form with the numerical integration of the same line |
| `export_line_integrand.wls` | Writes the integrand of one line as exact rational functions |
| `make_export_scripts.py` | Makes the export script of every set of spin states from export_line_integrand.wls |
| `job_export_line_integrands.sh` | Job script: writes the integrands of all lines |
| `example/` | Input (`_integrand.txt`) and numerical value (`_numerical.m`) of one line |
| `comparison_unpolarized.log, comparison_all_other_sets.log` | Output of the comparison for all lines |

Example (1 to 3 minutes, about 1.5 GB of memory):

    cd counterterm_lines
    python3 compare_with_numerical_integration.py example/in_g_u_gq_PP_integrand.txt

Done for all subtraction lines, at the point s = 61/20, t = -13/25, s23 = 3/10:

| Lines | Number | Largest relative difference to the numerical integration |
|---|---|---|
| qq, q qbar, qg, gq, gg without polarization (`comparison_unpolarized.log`) | 36 | 2e-42 |
| all other sets (`comparison_all_other_sets.log`) | 396 | 5.1e-43 |

The names of the sets in the log file are:

| Set | Meaning |
|---|---|
| `qo` | q -> q' and q -> qbar' (another flavour), unpolarized |
| `HH`, `HHqo` | both partons longitudinally polarized; `HHqo` for q -> q', q -> qbar' |
| `xx`, `xb` | transversity, qq and q qbar |
| `LI`, `LO`, `L22`, `L33` | linearly polarized gluon: incoming, detected, both |
| `UUz`, `HHz`, `XXz`, `LIz`, `LOz`, `L2z`, `L3z` | the same spin states, for the terms with cos(phi) and cos(2 phi) |
| `EI`, `EO` | polarized lepton (or parity violation), with a polarized incoming or detected parton |
| `UUg` | extra flavour structure of Z and W exchange, unpolarized |

The subtraction term of the T-odd terms has no line integral.

## `todd_starting_value/`: the extra function of the T-odd terms

`starting_value_exact.m` is the starting value of this function at s = 3, t = -1/2, s23 = 1/3: Pi times rational numbers, logarithms and 14 dilogarithms of rational numbers. It agrees with the earlier number to 80 digits.

| File | What it does |
|---|---|
| `read_derivative_table.py` | Reads the table of derivatives of the integrals of family F12 |
| `block_system.py` | The differential equations of the 23 integrals with a discontinuity, ordered in blocks |
| `solve_blocks.py` | Rational solutions of every block at leading order |
| `solve_coupled_blocks.py` | Rational solutions of the coupled blocks |
| `basis_change.py` | Change of basis that removes the diagonal parts |
| `read_values_at_points.py` | Reader of the values of the integrals at single points |
| `discontinuities_at_points.py` | Discontinuities of the 23 integrals at single points, used for the integration constants |
| `solve_in_polylogarithms.py` | Solves the 23 integrals in polylogarithms, order by order in eps |
| `last_integration.py` | The last integration, and its constants from the allowed powers of s23 |
| `constant_term_at_zero.py` | Constant term of a solution at s23 = 0 |
| `read_series.py` | Reader of the numerical starting value |
| `starting_value_in_words.py` | The starting value as a sum of iterated integrals |
| `convert_to_dilogarithms.py` | Rewrites the starting value in logarithms and dilogarithms |
| `fewest_dilogarithms.py` | Reduces the number of dilogarithms |
| `write_starting_value.py` | Writes starting_value_exact.m |
| `list_recognized_constants.py` | Lists every constant that was recognized from its numerical value |
| `recognized_constants.log` | Output of list_recognized_constants.py |

Run the programs in the working folder (`detector_test/nnlo/`), because they read the differential equations and the integrals of family F12 (`kf/F12/`, `kf/F12_hd/`, `Kfam/F12_*`) that steps 2 to 5 and step 9 write there. Order: `solve_blocks.py`, `solve_coupled_blocks.py`, `basis_change.py`, `discontinuities_at_points.py`, `solve_in_polylogarithms.py`, `last_integration.py`, `convert_to_dilogarithms.py`, `fewest_dilogarithms.py`, `write_starting_value.py`. The other files are helpers that these programs load.

**Note:** the integration constants of the 23 simpler integrals are rational combinations of 1, ln 2, ln 3, ln 7, pi^2 and Li2(-1/7). The rational numbers were recognized from values with 110 digits (integer relations that hold to at least 107 digits, with integers up to 1248). They were not derived.

Needs Python 3 with mpmath and sympy.
