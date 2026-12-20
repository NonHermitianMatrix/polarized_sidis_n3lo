# Libraries of region integrals

This folder contains Mathematica libraries (`.m` files) that the step-4 scripts load. Each one gives, in closed form, one type of region integral that appears at the threshold s23 = 0.

| File | What it does |
|---|---|
| `box_four_corner_form.m` | Box rows in closed four-corner form (production version). |
| `box_four_corner_form_v1.m` | Earlier version of the same. |
| `box_inverted_corner_form.m` | Box rows whose four-corner form fails at an endpoint (inverted form). |
| `box_one_mass_all_orders.m` | One-mass box at one point, all orders in eps. |
| `box_two_mass_hard_all_orders.m` | Two-mass-hard box at one point, all orders in eps. |
| `box_words_fast.m` | Faster word coefficients of triangle and box words. |
| `bubble_box_canonical_matrix.m` | Canonical matrix of the bubble-box system. |
| `bubble_box_reduction.m` | Reduction table of the bubble-box system. |
| `bubble_words_fix.m` | Fix for the bubble words at unit mass. |
| `eps_expansion_one_fold.m` | Eps-expansion of one-fold region integrals in polylogarithms. |
| `eps_expansion_one_fold_endpoints.m` | Same, with exact treatment of singular endpoints. |
| `eps_expansion_three_fold.m` | Eps-expansion of three-fold region integrals. |
| `eps_expansion_two_fold.m` | Eps-expansion of two-fold region integrals. |
| `fast_region_right_hand_side.m` | Faster assembly of the region right-hand sides, order by order in eps. |
| `holonomic_box_values.m` | Box values by holonomic reduction. |
| `holonomic_box_values_v2.m` | Same, with a non-recursive library check. |
| `kite_rows.m` | Kite masters, one row per kite family. |
| `kite_rows_general.m` | Kite masters of any type. |
| `region_eikonal_inner_pole.m` | Soft regions with a pole inside the integration range. |
| `region_eikonal_soft_kite.m` | Soft regions of soft-kite type. |
| `region_eikonal_soft_kite_side.m` | Soft-kite regions with extra lines on one side. |
| `region_eikonal_soft_v1.m` | Soft (eikonal) regions, first set. |
| `region_eikonal_soft_v2.m` | Soft (eikonal) regions, second set. |
| `region_factorized_masters.m` | Masters that factorize into two one-loop integrals. |
| `region_hard_box_collinear.m` | Regions whose hard part is a box with collinear legs. |
| `region_integrals_general.m` | Region integrals of general type (collects the special cases below). |
| `region_kite_collinear.m` | Kite regions with both loops collinear. |
| `region_nested_dots.m` | Nested regions with raised powers (dots) on cut lines. |
| `region_nested_numerator.m` | Nested regions with a numerator on the collinear line. |
| `region_nested_two_trees.m` | Nested collinear regions with two denominator trees. |
| `region_pairs_v10.m` | Pairs of region terms (version 10). |
| `region_pairs_v11.m` | Pairs of region terms (version 11, used in production). |
| `region_ray_lines.m` | Regions with three hard lines on one ray. |
| `region_ray_lines_sign_fix.m` | Same with a sign fix. |
| `region_three_mass_triangle.m` | Regions whose hard part is a three-mass triangle. |
| `region_two_mass_easy_box.m` | Regions whose hard part is a two-mass-easy box. |
| `region_two_mass_hard_box.m` | Regions whose hard part is a two-mass-hard box. |
| `regions_leading_power.m` | Leading threshold behaviour of the masters from momentum regions. |
| `transport_coefficients_numerical.m` | Numerical transport coefficients. |

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
