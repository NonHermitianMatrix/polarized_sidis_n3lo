#!/bin/bash
# s01_import_reference: fetch the pinned reference's LFS objects (verified), hash-check and index them,
# reload the final results. Batch job (needs network): bash common/s01_import_reference.sh
echo "START s01 $(hostname) $(date)"
ROOT=/u/home/r/rushil/polarized_sidis_n3lo
REF=/u/scratch/r/rushil/polarized_sidis_n3lo_work/reference/ref_sparse
RES=$ROOT/common/s01_result; mkdir -p "$RES"
PY=/usr/bin/python3; MATH=/u/local/apps/mathematica/13.1/Executables/math
$PY "$ROOT/common/s01_lfs_fetch.py" "$REF/polarized_SIDIS" || { echo "S01 FAILED lfs"; exit 1; }
echo "PROGRESS 1/3 lfs objects fetched"
PATH=/u/local/apps/git/2.40.0/bin:$PATH $PY "$ROOT/common/s01_import_reference.py" "$REF" "$RES" || { echo "S01 FAILED python gates"; exit 1; }
echo "PROGRESS 2/3 manifest and hash gates"
export MATHEMATICA_USERBASE=$ROOT/.tools/wolfram_userbase S01_REF=$REF/polarized_SIDIS
$MATH -noprompt -script "$ROOT/common/s01_reload.wls" > "$RES/reload.log" 2>&1
grep -E "^GATE|^TOOL" "$RES/reload.log"
grep -q "^GATE reload_all PASS" "$RES/reload.log" && echo "PROGRESS 3/3 reload" && echo DONE || echo "S01 FAILED reload"
