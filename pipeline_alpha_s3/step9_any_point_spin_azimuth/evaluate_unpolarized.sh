#!/bin/bash
# evaluate_unpolarized.sh: F1, F2 of qq, q qbar, qg, gq, gg without polarization, at a point s, t, s23. Run this first.
# evaluate_unpolarized.sh <s> <t> <s23> [digits = 12]    F-hat_1, F-hat_2 at O(alphaS^3) (UU, s23 > 0), all five channels, at the point (rationals,
#                                        Q = mu = 1).  Run on the login node: it only submits jobs (run_unpolarized_chain.sh) and returns.
# evaluate_unpolarized.sh show <s> <t> <s23> [digits]    print the finished result(s) for the point (small batch job, waits for it).
# Settings from the measurements at (61/20, -13/25, 3/10), notes 245(i):
#   digits <= 12: stored boundary constants (they limit the result to 12 digits), 64 nodes, 60 working digits.
#   digits  > 12: boundary of the tag hz100 (2026-12-26): exact constants (rows recomputed from their exact expressions, exact
#                 soft x hard constants, double-soft rows in words) and the class matrices transported again with the unit solve at
#                 the working precision (round5_final_transport.wls).  The tags hp100, hr100, hx100 read class matrices in which some blocks
#                 had lost their digits and stopped at a pole residual of 1e-17; with hz100 the residual at (61/20, -13/25, 3/10),
#                 digits 50, is 3e-40 in all channels.  Present ceiling about 40 digits (class matrices built for 48, words stored
#                 with 80).  nodes = max(96, 2.5 digits) (measured, slowest family F14: 31 digits at 64 nodes, 49.5 at 96), working
#                 digits max(100, digits + 40), counterterm quadrature to digits + 10.
# Output: fhat_<pt>[.hz100].txt (plain numbers, N = 3) and hat518_<pt>[.hz100].m (N, Nf, cm1, cm2 symbolic, pole residuals).
# The polarized blocks with these masters: after the default runs evaluate_unpolarized.sh <s> <t> <s23> and evaluate_polarized.sh <s> <t> <s23>,
#                 evaluate_polarized_more_digits.sh <s> <t> <s23> hz100 (assemblies only).
# 2026-12-26: tag hz100 in place of hr100; the former launcher is fhat_hr100.sh.
# 2026-12-25: chain run_unpolarized_chain.sh (masters x517f: memory independent of the number of path pieces; rows coefficients_at_point_with_series.sh: no slow
#   reconstruction at points where a stored pivot vanishes, e.g. s - s23 = 2).  The former launcher is fhat_x519i.sh.
D=/path/to/workdir/detector_test/nnlo; cd $D
if [ "$1" = show ]; then
  PT=$(echo "${2}_${3}_${4}" | sed 's|/|o|g; s|-|m|g'); DG=${5:-20}; n=0
  for f in hat518_$PT.m hat518_$PT.hp100.m hat518_$PT.hr100.m hat518_$PT.hz100.m; do [ -s $f ] || continue; n=$((n+1))
    srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script print_hats.wls $f $DG" 2> /dev/null | tr -d '"'; done
  [ $n = 0 ] && echo "no finished result for ($2, $3, $4); jobs: $(grep "point ($2, $3, $4)" logs_x01/x519_jobs.txt | tail -1)"; exit 0
fi
[ $# -ge 3 ] || { sed -n 3,5p $0; exit 2; }
DG=${4:-12}
if [ $DG -le 12 ]; then bash run_unpolarized_chain.sh $1 $2 $3 64 60 none none
else NN=$(( DG*5/2 )); [ $NN -lt 96 ] && NN=96; WP=$(( DG+40 )); [ $WP -lt 100 ] && WP=100
  nb=$(ls Kfam/*_tr200.m.hz100 2>/dev/null | wc -l); [ $nb -ge $(wc -l < fams_all.txt) ] || { echo "only $nb boundary files with the tag hz100 (the evaluation would fall back to the old ones without notice)"; exit 1; }
  bash run_unpolarized_chain.sh $1 $2 $3 $NN $WP hz100 $(( DG+10 )); fi
