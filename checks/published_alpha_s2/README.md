# Comparison with published O(alpha_s^2) coefficient functions

The O(alpha_s^2) functions, integrated over the transverse momentum, against arXiv:2401.16281 (unpolarized, all channels) and arXiv:2510.00100 (polarized: gg, q qbar, q -> q', q -> qbar'). All agree within the accuracy of the integration; the output is in `output/`.

The ancillary files of the papers are not included. Download them from arXiv into one folder and set, for example, `export PUBLISHED_DIR=/your/folder`. The expected places are

    arxiv_2401.16281/x/anc/ancillary.inc
    arxiv_2510.00100/x/anc/ancillary_pol_EW.inc
    arxiv_2509.01655/x/anc/        (needed by compare_polarized.py)
    lyzz_2012.03256/src/anc/       (needed by compare_polarized.py)

Run the scripts from this folder. They need Python 3 with mpmath.

| File | What it does |
|---|---|
| `our_functions.py` | Evaluates the closed O(alpha_s^2) functions of results/alpha_s2/ |
| `read_published_functions.py` | Evaluates the published FORM files at one point |
| `compare_FL.py` | F_L at O(alpha_s^2) against arXiv:2401.16281 |
| `compare_FT.py` | F_T at O(alpha_s^2) against arXiv:2401.16281 |
| `compare_polarized.py` | Polarized function at O(alpha_s^2) against arXiv:2510.00100 |
| `polarized_function_at_point.wls` | Value of the polarized O(alpha_s^2) function at one point |
| `job_polarized_function.sh` | Job script for polarized_function_at_point.wls |
| `interference_from_diagrams.py` | Interference of two quark charges from the four tree diagrams, with explicit Dirac matrices |
| `interference_split_regions.py` | The same with the two collinear regions integrated separately |
| `interference_polarized.py` | The same for longitudinally polarized partons |
| `polarized_points_A.json, polarized_points_B.json` | Points and weights of the integration over s23 for compare_polarized.py |

Use: `python3 compare_FL.py <channel> <x> <z>` and `python3 compare_FT.py <channel> <x> <z> 50` (up to half an hour per point).

`python3 compare_polarized.py A 0.3 0.4` and `python3 compare_polarized.py B 0.1 0.6` read the polarized function at the points of integration from a folder `pt2/`. Make these values first with `job_polarized_function.sh` in the working folder (one-loop functions only).
