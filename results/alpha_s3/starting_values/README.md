# Starting values of the integrals

One file for each of the 113 integral families: the discontinuities in s23 of the master integrals at s = 3, t = -1/2, s23 = 1/3, Q = 1, in D = 4 - 2 eps. Together with the differential equations they fix the integrals at every point.

| Key | Meaning |
|---|---|
| `masters` | the integrals, `F12[a1, ..., a9]` with a_i the power of propagator i of family F12. The propagators are in `pipeline_alpha_s3/data/nnlo/kf/<family>/config/integralfamilies.yaml`; there p1 = p (incoming parton), p2 = q (photon), p3 = k1 (detected parton), and k1, k2 are the loop momenta |
| `eps_lowest_order` | power of eps of the first value |
| `values` | for each master the list over the orders of eps, each as [real part, imaginary part] |

**Normalization.** All discontinuities are divided by the same factor, so that the sunrise integral with three massless lines and total momentum squared s23 has the value s23^(1 - 2 eps). Without the cut this integral is -Gamma(2 eps - 1) Gamma(1 - eps)^3 / Gamma(3 - 3 eps) (-s23)^(1 - 2 eps), for the measure d^D k / (i pi^(D/2)) per loop.

The numbers have at most 50 digits. The calculation used 100 digits and more. Values smaller than 1e-38, which are zero within the accuracy, are written as 0. The files were written by `y227_startvals.wls` (step 9).
