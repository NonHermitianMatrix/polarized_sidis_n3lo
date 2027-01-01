# Small transverse momentum

For qT -> 0 the hats must agree with the product of a hard factor, a transverse-momentum-dependent (TMD) parton distribution and a TMD fragmentation function. These functions are published (arXiv:2012.03256, and arXiv:2509.01655 for helicity). The scripts `predict_*.py` compute the prediction and `compare_*.py` compare it with our functions, which step 9 writes. The `prediction_*.json` files are the predictions and the `comparison_*.txt` files the results. The published files themselves are not included; set `PUBLISHED_DIR` as described in `../published_alpha_s2/README.md`.

Result: all channels agree, colour factor by colour factor, for unpolarized partons, for a polarized lepton with one polarized parton, and for two longitudinally polarized partons. Tables are in the report. The T-odd terms, the azimuthal terms, transversity and linearly polarized gluons are not covered by this test.

| File | What it does |
|---|---|
| `tmd_factorization.py` | Prediction at small transverse momentum from the published TMD functions |
| `test_at_alpha_s2.py` | Test of the prediction with the closed O(alpha_s^2) functions |
| `predict_unpolarized.py` | Prediction at O(alpha_s^3), unpolarized |
| `predict_flavour_change.py` | Prediction at O(alpha_s^3) for q -> q' and q -> qbar' |
| `tmd_factorization_polarized.py` | Prediction for one or two polarized partons |
| `predict_polarized.py` | Writes the prediction for one or two polarized partons |
| `compare_unpolarized.py` | Comparison, unpolarized |
| `compare_polarized.py` | Comparison, polarized |
| `compare_flavour_change.py` | Comparison for q -> q' and q -> qbar' |
| `compare_flavour_change_polarized.py` | q -> q' and q -> qbar' with polarized partons against the qq and q qbar functions |
| `compare_colour_factors.py` | Comparison, colour factor by colour factor |
| `check_sum_over_charges.py` | q -> q' summed over the charge structures against the qq and q qbar functions |
