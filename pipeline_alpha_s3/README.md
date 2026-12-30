# The O(alpha_s^3) calculation

This folder contains every script of the O(alpha_s^3) calculation, in the order in which they run:

| Folder | What it does |
|---|---|
| `step1_diagrams_and_integrands/` | Generates all diagrams and turns them into integrands, summed per integral family. |
| `step2_integral_families_and_reduction/` | Reduces each family to master integrals with Kira and Ratracer. |
| `step3_differential_equations/` | Brings the differential equation of each family (in s23) to Fuchsian form. |
| `step4_boundary_constants/` | Computes the boundary values of the masters at s23 = 0 from the method of regions. |
| `step5_transport_to_physical_point/` | Solves the differential equation from s23 = 0 to s23 = 1/3. |
| `step6_quark_channels_sum_and_counterterms/` | Quark channels: sum over families, counterterms, pole check, hats. |
| `step7_gluon_channels/` | Gluon channels: the same steps. |
| `step8_final_hats/` | Writes the final hats of all channels. |
| `step9_any_point_spin_azimuth/` | Evaluates the result at any point s, t, s23 > 0; polarized partons, scales, azimuthal terms, Z and W. |
| `data/` | Input files and intermediate files that the scripts read. |

Scripts whose name ends in `_v1`, `_v0_...` or similar are earlier versions that were still used for some families; the version without such a suffix is the one used last.
Every script starts with a comment that says what it does, what it reads and what it writes. Many of these comments use the old file names (see `file_map.tsv` in the main folder).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
