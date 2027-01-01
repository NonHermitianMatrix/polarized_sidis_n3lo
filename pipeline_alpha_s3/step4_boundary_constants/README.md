# Step 4: boundary constants at the threshold

This folder contains the scripts that compute the boundary constants of the master integrals at the threshold s23 = 0. They come from the method of regions: every region gives an integral that is evaluated in closed form, order by order in eps. The folder `region_census/` contains the programs that find the regions at s23 = 0 (its own README lists them).

`libraries/` contains the closed-form region integrals that these scripts load.

| File | What it does |
|---|---|
| `compare_master_list.py` | Checks that the master integrals of a family are those of the stored region tables. |
| `boundary_constants_from_regions.wls` | Main step-4 script: the boundary constants of the masters at the threshold s23 = 0, from the method of regions (production version). |
| `boundary_constants_from_regions_deeper_orders.wls` | Version that goes deeper in eps with a faster word evaluation. |
| `boundary_constants_from_regions_numerator_basis.wls` | Version for families that use the numerator basis. |
| `carry_constants_to_numerator_basis.wls` | Carries the boundary constants over to the numerator basis. |
| `fill_hard_region_store_compact.wls` | Precomputes the hard-region constants (triangle and box) in compact form. |
| `fill_region_integral_store.wls` | Precomputes region integrals into a store on disk (with a time limit per item). |
| `master_list_for_regions.wls` | Adds families to the master list used by the region step. |
| `numerical_transport_coefficients_for_store.wls` | Numerical values of the transport coefficients used by the compact store. |
| `run_boundary_constants.sh` | Runs the boundary step for one family. |
| `run_deeper_constants_and_transport_chain.sh` | Chain: deeper boundary constants, then the transport. |
| `run_expensive_rows.sh` | Computes the expensive rows of one family in parallel. |
| `run_fill_hard_region_chunk.sh` | Runs one chunk of the compact hard-region filling. |
| `run_fill_hard_region_many.sh` | Runs many chunks of the compact hard-region filling. |
| `run_fill_region_store_chunk.sh` | Runs one chunk of the store filling. |
| `run_fill_region_store_many.sh` | Runs many chunks of the store filling on one node. |
| `run_numerical_transport_coefficients.sh` | Runs the numerical transport coefficients in 16 processes. |
| `soft_kite_function_J2.wls` | Eps-expansion of the soft-kite function J2 that appears in the soft regions. |
| `transport_coefficients_by_series.wls` | Computes the transport coefficients by a series solution (replaces the numerical ones). |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `boundary_constants_from_regions_v0_after_frame.wls` | Version started right after the frame step. |
| `boundary_constants_from_regions_v0_first_pass.wls` | First production pass of the boundary constants. |
| `boundary_constants_from_regions_v1_sharded.wls` | Earlier version of the same, with sharding over rows. |
| `boundary_constants_per_master_anatomy.wls` | Shows the boundary constants master by master (used to find errors). |
| `boundary_constants_single_rows.wls` | Computes single expensive rows of the boundary step. |
| `canonical_logarithms_in_constants.wls` | Writes all logarithms of rationals in the constants as logarithms of primes. |
| `fix_transport_coefficient_poles.wls` | Fixes the pole parts of certain transport coefficients in the step-4 files. |
| `install_fixed_constants_F12.sh` | Same for family F12. |
| `install_fixed_constants_F12_F16_F26.sh` | Installs the corrected constants of families F12, F16, F26 and reruns their transport. |
| `rerun_boundary_box_rows.sh` | Recomputes box rows that came from an older engine. |
| `run_boundary_constants_sharded_chain.sh` | Runs the boundary step in shards, then the rest of the chain. |
| `run_boundary_constants_shards.sh` | Runs the shards of the boundary step in parallel. |
| `run_fill_store_gluon_only_families.sh` | Fills the region store for the gluon-only families. |
| `run_master_list_gluon_only_families.sh` | Adds the gluon-only families to the master list. |
| `soft_kite_function_J2_check.wls` | Independent check of the same function. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

`libraries/` contains the libraries of closed-form region integrals (its own README lists them).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
