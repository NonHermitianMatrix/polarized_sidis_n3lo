# Comparison with published O(alpha_s^2) coefficient functions

The O(alpha_s^2) hats, integrated over the transverse momentum, against arXiv:2401.16281 (unpolarized, all channels) and arXiv:2510.00100 (polarized: gg, q qbar, q -> q', q -> qbar'). All agree within the accuracy of the integration. The ancillary files of the papers are not included; download them and set the paths in the scripts (`/path/to/project/literature/...`).

| File | What it does |
|---|---|
| `formeval.py` | evaluates the published FORM files at a point |
| `ours.py` | evaluates the closed O(alpha_s^2) hats |
| `fl2b.py`, `ft2c.py` | F_L and F_T: `python3 ft2c.py <channel> <x> <z> 50` |
| `pol2.py` | the polarized function |
| `direct2.py`, `directH.py`, `chain.py` | the interference e_q e_q' from tree diagrams |
