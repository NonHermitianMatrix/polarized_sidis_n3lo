# Step 7: gluon channels

This folder contains the scripts for the channels with a gluon (qg, gq, gg): amplitude coefficients, transport, the sum over families, the counterterms, the pole check and the hats F1 and F2.

| File | What it does |
|---|---|
| `gluon_amplitude_coefficients.wls` | Gluon-channel amplitude coefficients on the production master list of a family. |
| `gluon_counterterms_and_hats.wls` | Gluon-channel counterterms, pole check and hats F1, F2 at the point. |
| `move_gluon_coefficients_to_shared_masters.wls` | Moves coefficients on masters that belong to another family onto that family. |
| `run_gluon_transport.sh` | Transport of the gluon channels for a list of families. |
| `run_gluon_transport_v1.sh` | Earlier version of the gluon transport driver. |
| `run_move_gluon_coefficients.sh` | Runs the move for every source family. |
| `sum_families_gluon_channels.wls` | Adds up the families for the gluon channels (qg, gq, gg) and converts the units. |

## Special cases and older versions: `special_cases/`

These scripts were used only for single families, for repairs or for tests. They are needed only if you meet the same problem.

| File | What it does |
|---|---|
| `rerun_gluon_transport_F16.sh` | Reruns the F16 gluon transport after the F16 fix. |
| `rerun_gluon_transport_F93.sh` | Reruns the F93 gluon transport after the larger-seed reduction. |
| `run_gluon_transport_production_masters.sh` | Transport of the production-master part of the gluon amplitude. |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
