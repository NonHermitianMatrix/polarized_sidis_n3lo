#!/bin/bash
# run_one_loop_azimuthal.sh: One-loop functions of the azimuthal, lepton-spin and Z, W sets.
# run_one_loop_azimuthal.sh <out> <raw1 tag> .. (2026-12-28): point-independent one-loop part of the z chain: completeness of the raw sets (number of diagrams as raw1_<ch>_UU),
# one_loop_integrals_azimuthal.wls -> int1fc_<out>.m, k1fc_<out>/C*/, then Kira per family on node-local disk, four families at a time.
module load mathematica/15.0
T=/path/to/tools; export FERMATPATH=$T/Ferl7/fer64 T
export W=/path/to/workdir/detector_test/nnlo; cd $W; export OUT=$1; shift; SECONDS=0
for t in "$@"; do a=$(ls raw1_$t | grep -c '^d.*\.m$'); b=$(ls raw1_${t%%_*}_UU | grep -c '^d.*\.m$'); [ $a = $b ] || { echo "$t: $a of $b diagrams"; exit 1; }; done
WolframKernel -noprompt -script one_loop_integrals_azimuthal.wls $OUT "$@" > logs_x01/z/map1_$OUT.log 2>&1 || { echo "map failed"; tail -3 logs_x01/z/map1_$OUT.log; exit 1; }
echo "map done $SECONDS s"
one() { d=$1; nm=$(basename $d); SRC=$W/k1fc_$OUT/$nm; LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/k1fc_$OUT/$nm
  sed -i 's/Q2/qq/g' $SRC/config/kinematics.yaml
  mkdir -p $LOC && cp -r $SRC/config $SRC/job.yaml $SRC/targets $LOC/ && cd $LOC || return 1
  SECONDS=0; $T/bin/kira --parallel=$((SLURM_CPUS_PER_TASK/4)) job.yaml > $SRC/kira.out 2>&1; echo "$nm exit $? $SECONDS s"
  mkdir -p $SRC/results; cp results/$nm/kira_targets* $SRC/results/; }
export -f one
ls -d k1fc_$OUT/C*/ | xargs -P 4 -I{} bash -c 'one {}'
n=$(ls -d k1fc_$OUT/C*/ | wc -l); m=$(ls k1fc_$OUT/C*/results/kira_targets.m | wc -l); echo "families $n, reduced $m, $SECONDS s"; [ $n = $m ]
