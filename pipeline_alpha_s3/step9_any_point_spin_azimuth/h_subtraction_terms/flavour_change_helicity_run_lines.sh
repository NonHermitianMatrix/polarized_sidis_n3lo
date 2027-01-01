#!/bin/bash
# flavour_change_helicity_run_lines.sh: Runs one line integral.
# flavour_change_helicity_run_lines.sh (2026-12-27): counterterm line SLURM_ARRAY_TASK_ID = 0..15 of the helicity block of q -> q', q -> qbar' (env CTDIR, CTOUT, CTPT).
module load mathematica/15.0; cd $CTOUT; i=$SLURM_ARRAY_TASK_ID; P=(G PP); p=${P[$((i/8))]}
L=("in u<-u qp" "out u<-u qp" "in u<-u qpb" "out u<-u qpb" "in z<-z qp" "out z<-z qp" "in z<-z qpb" "out z<-z qpb"); set -- ${L[$((i%8))]}
f=ctl/$1_$(echo "$2" | sed 's/<-/_/')_$3_$p.m; [ -s $f ] && { echo "$f exists"; exit 0; }
WolframKernel -noprompt -script /path/to/workdir/detector_test/nnlo/flavour_change_helicity_subtraction_line.wls $1 "$2" $3 $p; [ -s $f ] || { echo "FAIL: $f not written"; exit 1; }
