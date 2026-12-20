# Step 8: final hats

This folder contains the script that collects the hats of all channels and writes them in their final, clean form.

| File | What it does |
|---|---|
| `final_hats_all_channels.wls` | Collects all channels and writes the final hats in clean form (polynomial in N, Nf, cm1, cm2 and the value at N = 3). |

`run_commands.txt` contains the exact commands that were used on the cluster to run these scripts (taken from the Slurm job records).

To run these scripts, first build the working folder with `tools/setup_workdir.sh` (see the main README). The scripts expect to sit in that folder, not in this one.
