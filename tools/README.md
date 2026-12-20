# Tools

This folder contains `setup_workdir.sh`, which builds the working folder that the scripts expect.
The scripts were written for one working folder on the cluster, with sub-folders `nnlo/`, `as3_step0/` and `nlo2/`. The setup script copies every file of this repo listed in `file_map.tsv` to its place in that layout, and replaces the cluster paths inside the scripts by your own.

    TOOLS_DIR=/path/to/kira_fermat_ratracer MATHEMATICA_APPS=/path/to/Applications \
    FORM_BIN=/path/to/form REFERENCE_DIR=/path/to/polarized_SIDIS \
    bash tools/setup_workdir.sh /path/to/workdir
