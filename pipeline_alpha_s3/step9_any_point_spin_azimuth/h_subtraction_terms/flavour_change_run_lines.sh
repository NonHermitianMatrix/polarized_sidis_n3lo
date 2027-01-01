#!/bin/bash
# flavour_change_run_lines.sh: q -> q', q -> qbar': runs one line integral.
# flavour_change_run_lines.sh (2026-12-27): counterterm line number SLURM_ARRAY_TASK_ID = 0..11 of q -> q', q -> qbar' (env CTDIR, CTOUT, CTPT); an existing file is kept.
module load mathematica/15.0; cd $CTOUT; mkdir -p ctl
L=("in u<-u qp" "out u<-u qp" "in u<-u qpb" "out u<-u qpb" "in g<-u gq" "out u<-g qg"); i=$SLURM_ARRAY_TASK_ID; P=(G PP); p=${P[$((i/6))]}
set -- ${L[$((i%6))]}; f=ctl/$1_$(echo "$2" | sed 's/<-/_/')_$3_$p.m
[ -s $f ] && { echo "$f exists"; exit 0; }
WolframKernel -noprompt -script /path/to/workdir/detector_test/nnlo/flavour_change_subtraction_line.wls $1 "$2" $3 $p; [ -s $f ] || { echo "FAIL: $f not written"; exit 1; }
