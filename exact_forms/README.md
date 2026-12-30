# Exact forms

Two parts of the O(alpha_s^3) result that were known only as numbers, or needed a numerical integral, in exact form.

## `counterterm_lines/`: the subtraction terms

The collinear subtraction terms are integrals of the O(alpha_s^2) function along a line in (s, t, s23). `ctline.py` does such an integral exactly: the result is a finite sum of algebraic functions of s, t, s23 times multiple polylogarithms of weight three or less (so ln, Li2 and Li3). The method is explained in the report, section "The line integrals in closed form".

| File | What it is |
|---|---|
| `ctline.py` | the closed form of one line integral |
| `cmp.py` | compares it with the numerical integration: `python3 cmp.py ctx/61o20_m13o25_3o10/dump/in_g_u_gq_PP.txt` (1 to 3 minutes) |
| `cmp2.log` | output for the integrals: relative difference below 2e-42, the accuracy of the numerical integration |
| `ctx/`, `ctst/` | input (integrand of each line) and the numerical values, at s = 61/20, t = -13/25, s23 = 3/10 |

Done for the 36 line integrals of qq, q qbar, qg, gq, gg without polarization. For q -> q', q -> qbar' and polarized partons the same steps apply, but they have not been run.

## `todd_starting_value/`: the extra function of the T-odd terms

`F12_y1top_base.exact.m` is the starting value of this function at s = 3, t = -1/2, s23 = 1/3: Pi times rational numbers, logarithms and 14 dilogarithms of rational numbers. It agrees with the earlier number to 80 digits.

| File | What it does |
|---|---|
| `solve2.py` | solves the 23 simpler integrals in polylogarithms |
| `top.py` | the last integration, and the constants from the allowed powers of s23 |
| `li2form.py`, `simp.py`, `wr.py` | rewrite the result in logarithms and dilogarithms, and write it |
| `fitlog.py`, `fitlog.out` | list of the constants that were recognized from numbers |
| `sub.py`, `sub2.py`, `sys3.py`, `solve.py`, `blk.py`, `trf.py`, `nodes.py`, `ims.py`, `rd.py`, `lau.py`, `fin.py` | helpers |
| `inputs.tar.gz` | input files; unpack it in this folder first |

Order: `sub.py`, `sys3.py`, `solve.py`, `blk.py`, `trf.py`, `ims.py`, `solve2.py`, `top.py`, `li2form.py`, `simp.py`, `wr.py`. With `inputs.tar.gz` unpacked one can start at `li2form.py`.

**Note:** the integration constants of the 23 simpler integrals are rational combinations of 1, ln 2, ln 3, ln 7, pi^2 and Li2(-1/7). The rational numbers were recognized from values with 110 digits (integer relations that hold to at least 107 digits, with integers up to 1248). They were not derived.

Needs Python 3 with mpmath and sympy.
