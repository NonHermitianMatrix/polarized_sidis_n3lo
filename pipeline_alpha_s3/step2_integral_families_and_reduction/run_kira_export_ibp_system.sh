#!/bin/bash
#SBATCH -o kinput_%j.log
T=/path/to/tools
export FERMATPATH=$T/Ferl7/fer64
SRC=/path/to/workdir/detector_test/nnlo/$1
[ -n "$1" ] || exit 1
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/$1
[ "$KIRA_KEEP" = 1 ] || rm -rf "$LOC"   # equations of an earlier pass in the same job would be added (KIRA_KEEP=1 keeps them)
mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $LOC/ && cd $LOC || exit 1
[ -f $SRC/targets ] && cp $SRC/targets $SRC/preferred $LOC/
SECONDS=0
$T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "exit $? elapsed $SECONDS s" > $SRC/done.txt
ls -la . >> $SRC/done.txt; du -sh input_kira >> $SRC/done.txt 2>&1; find input_kira | head -30 >> $SRC/done.txt 2>&1
[ -d input_kira ] && rm -rf $SRC/input_kira $SRC/sectormappings && cp -r input_kira sectormappings $SRC/   # no stale sector files from an earlier pass
