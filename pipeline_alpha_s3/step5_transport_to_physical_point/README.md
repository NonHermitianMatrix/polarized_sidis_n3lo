# Step 5: transport to the physical point

This folder contains the scripts that solve the differential equation from s23 = 0 to the physical point s23 = 1/3, starting from the boundary constants of step 4. The output for each family is the cut amplitude omega at the point.

| File | What it does |
|---|---|
| `export_transported_masters.wls` | Writes the transported masters of every family as text, to compare the same integral in different families. |
| `run_gauge_and_transport.sh` | Runs the gauge step and then the transport for one family. |
| `run_threshold_residues.sh` | Runs the threshold residues for a list of families. |
| `threshold_residues.wls` | Threshold residues of one family (production version). |
| `transport_exact_order.wls` | Version that keeps the exact eps order of omega. |
| `transport_from_stored_class_matrices.wls` | Version that reads stored class matrices instead of transporting again. |
| `transport_gluon_channels.wls` | Transport for the gluon channels (reads the gluon amplitude coefficients). |
| `transport_gluon_channels_high_precision.wls` | Same, with low-precision words recomputed at higher precision. |
| `transport_quark_channels.wls` | Transports the masters from s23 = 0 to the physical point s23 = 1/3 and gives the cut amplitude omega (quark channels, production version). |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `compare_two_transport_results.wls` | Check: the change of omega between two versions of the inputs. |
| `run_threshold_residues_v1.sh` | Earlier version of the same. |
| `threshold_residues_v1.wls` | Earlier version of the same. |
| `transport_accuracy_per_order.wls` | Check: accuracy of omega order by order in eps. |
| `transport_quark_channels_v1.wls` | Earlier version of the same. |
| `transport_vs_frobenius_series_check.wls` | Check: transport near s23 = 0 against the series solution. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
