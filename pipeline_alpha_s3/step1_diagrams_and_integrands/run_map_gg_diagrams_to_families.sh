#!/bin/bash
# run_map_gg_diagrams_to_families.sh (2026-12-18, notes item 245): array task i maps the gg raw diagrams of line i of logs_x01/family_lists/gg_diagram_ranges.txt
# (first last) onto the families (x84_pfmap, unchanged; finished diagrams are skipped by the script).
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
r=$(sed -n "${SLURM_ARRAY_TASK_ID}p" logs_x01/family_lists/gg_diagram_ranges.txt)
WolframKernel -noprompt -script map_diagrams_to_integral_families.wls raw_gg_UU $r
