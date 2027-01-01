# Tools

`setup_workdir.sh <folder>` builds the working folder `<folder>/detector_test` that the scripts expect, with the sub-folders `nnlo/`, `as3_step0/` and `nlo2/`. It

1. unpacks all original scripts from `archive/`,
2. copies every file listed in `file_map.tsv` to its place,
3. puts your paths and Slurm settings into all scripts.

| Variable | Meaning | If it is not set |
|---|---|---|
| `TOOLS_DIR` | folder with `bin/kira`, `Ferl7/fer64` and Ratracer | `/path/to/tools` stays in the scripts |
| `MATHEMATICA_APPS` | folder that contains FeynCalc | `/path/to/MathematicaApplications` stays |
| `FORM_BIN` | the FORM executable | `/path/to/form` stays |
| `REFERENCE_DIR` | integrands of the earlier O(alpha_s^2) calculation, only for `pipeline_alpha_s2/` | `/path/to/polarized_SIDIS` stays |
| `SLURM_ACCOUNT_NAME`, `SLURM_PARTITION_NAME`, `SLURM_QOS_NAME` | your Slurm settings | the options `-A`, `-p`, `-q` are removed from all jobs |

Example:

    TOOLS_DIR=$HOME/tools MATHEMATICA_APPS=$HOME/.Mathematica/Applications FORM_BIN=$HOME/bin/form \
    SLURM_ACCOUNT_NAME=myaccount bash tools/setup_workdir.sh /scratch/me/sidis

Some helper scripts that copied files between two computers still contain `user@cluster`; they are not needed for the calculation.
