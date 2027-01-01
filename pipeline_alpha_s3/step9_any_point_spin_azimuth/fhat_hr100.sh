#!/bin/bash
# fhat.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals,
#                                        Q = mu = 1).  Run on the login node: it only submits jobs (x519j_fhat.sh) and returns.
# fhat.sh show <s> <t> <s23> [digits]    print the finished result(s) for the point (small batch job, waits for it).
# Settings from the measurements at (61/20, -13/25, 3/10), notes 245(i):
#   digits <= 12: stored boundary constants (they limit the result to 12 digits), 64 nodes, 60 working digits.
#   digits  > 12: boundary constants with the row values recomputed from their exact expressions (y124e_bdry.sh, tag hr100; good to
#                 about 115 digits; the tag hp100 of y01_bdry.sh kept the stored rows and stopped near 18 digits), nodes = max(96, 2.5 digits) (measured, slowest family F14:
#                 31 digits at 64 nodes, 49.5 at 96), working digits max(100, digits + 40), counterterm quadrature to digits + 10.
# Output: fhat_<pt>[.hr100].txt (plain numbers, N = 3) and hat518_<pt>[.hr100].m (N, Nf, cm1, cm2 symbolic, pole residuals).
# 2026-12-25: chain x519j_fhat.sh (masters x517f: memory independent of the number of path pieces; rows y127b_ser.sh: no slow
#   reconstruction at points where a stored pivot vanishes, e.g. s - s23 = 2).  The former launcher is fhat_x519i.sh.
D=/path/to/workdir/detector_test/nnlo; cd $D
if [ "$1" = show ]; then
  PT=$(echo "${2}_${3}_${4}" | sed 's|/|o|g; s|-|m|g'); DG=${5:-20}; n=0
  for f in hat518_$PT.m hat518_$PT.hp100.m hat518_$PT.hr100.m; do [ -s $f ] || continue; n=$((n+1))
    srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script y17b_show.wls $f $DG" 2> /dev/null | tr -d '"'; done
  [ $n = 0 ] && echo "no finished result for ($2, $3, $4); jobs: $(grep "point ($2, $3, $4)" logs_x01/x519_jobs.txt | tail -1)"; exit 0
fi
[ $# -ge 3 ] || { sed -n 2,4p $0; exit 2; }
DG=${4:-12}
if [ $DG -le 12 ]; then bash x519j_fhat.sh $1 $2 $3 64 60 none none
else NN=$(( DG*5/2 )); [ $NN -lt 96 ] && NN=96; WP=$(( DG+40 )); [ $WP -lt 100 ] && WP=100
  bash x519j_fhat.sh $1 $2 $3 $NN $WP hr100 $(( DG+10 )); fi
