# Regions at the threshold

These Python programs find the momentum regions of every master integral at s23 -> 0. The input is the list of propagators of a family. The regions are the lower faces of the Newton polytope of the polynomial U + F in the Feynman parameters, with the power of s23 as one more coordinate. Each region contributes a power s23^(integer + h eps).

They need numpy, scipy and sympy and run on one computer. Start them with `run_region_census.sh` in `pipeline_alpha_s3/`. The results are also stored in `data/nnlo/allch_e/`.

| File | What it does |
|---|---|
| `x96b_batch.py` | Finds which diagonal blocks of each family have a region with a non-integer power of s23. Only these blocks have a discontinuity of their own at s23 = 0. |
| `x107b_regions.py` | The powers h and the lowest integer part, for every master integral. |
| `x107c_regions.py` | The same, with every region listed separately. |
| `x111i_eikrec.py` | Regions with soft momenta: writes each one as a known type of integral with its parameters. |
| `x149_kitecensus.py`, `x149_trips.py`, `x149_kitetrees.py` | Master integrals with several three-particle cuts. |
| `x111g_pairs.py` | Master integrals with several two-particle cuts. |

The programs keep their original names, because they load each other by name.
