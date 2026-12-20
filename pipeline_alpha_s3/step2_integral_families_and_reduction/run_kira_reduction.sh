#!/bin/bash
#SBATCH -o kira_%j.log
# usage: sbatch ... run_kira_reduction.sh <dir under nnlo>   (Kira on node-local disk; stdout kept on scratch for monitoring)
T=/u/home/r/rushil/polarized_sidis_n3lo/.tools
export FERMATPATH=$T/Ferl7/fer64
SRC=/u/scratch/r/rushil/detector_test/nnlo/$1
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/$1; mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $SRC/preferred $LOC/ && cd $LOC || exit 1
SECONDS=0
$T/bin/kira --parallel=$SLURM_CPUS_PER_TASK job.yaml > $SRC/kira.out 2>&1; echo "exit $? elapsed $SECONDS s" > $SRC/done.txt
mkdir -p $SRC/results; cp -r results/PL/kira_targets* results/PL/masters* $SRC/results/ 2>/dev/null
du -sh . >> $SRC/done.txt; ls -la results/PL | head -20 >> $SRC/done.txt
