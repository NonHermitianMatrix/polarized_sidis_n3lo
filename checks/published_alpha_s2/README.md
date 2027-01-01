# Comparison with published O(alpha_s^2) coefficient functions

The O(alpha_s^2) functions, integrated over the transverse momentum, against arXiv:2401.16281 (unpolarized, all channels) and arXiv:2510.00100 (polarized: gg, q qbar, q -> q', q -> qbar'). All agree within the accuracy of the integration; the output is in `output/`.

The ancillary files of the papers are not included. Download them from arXiv into one folder and set, for example, `export PUBLISHED_DIR=/your/folder`. The expected places are

    arxiv_2401.16281/x/anc/ancillary.inc
    arxiv_2510.00100/x/anc/ancillary_pol_EW.inc
    arxiv_2509.01655/x/anc/        (needed by pol2.py through ../small_qT_limit/predictLL.py)
    lyzz_2012.03256/src/anc/       (needed by pol2.py through ../small_qT_limit/tmdlib2.py)

Run the scripts from this folder. They need Python 3 with mpmath.

| File | What it does |
|---|---|
| `ours.py` | evaluates the closed O(alpha_s^2) functions of `results/alpha_s2/` |
| `formeval.py` | evaluates the published FORM files at a point |
| `fl2b.py`, `ft2c.py` | F_L and F_T: `python3 ft2c.py <channel> <x> <z> 50` (up to half an hour per point); `fl2.py` is a part of both |
| `pol2.py` | the polarized function: `python3 pol2.py A 0.3 0.4`, `python3 pol2.py B 0.1 0.6` (the tag selects the input file `z22_<tag>.json`, which belongs to this x and z); 15 seconds |
| `z22_pt2.wls`, `z22_node.sh`, `pt2/` | Mathematica script, job script and values of the polarized function at the integration points |
| `direct2.py`, `directH.py`, `chain.py` | the interference e_q e_q' from tree diagrams |
