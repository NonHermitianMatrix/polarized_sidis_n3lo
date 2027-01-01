#!/bin/bash
# run_unpolarized_chain.sh: Submits all jobs of evaluate_unpolarized.sh: integrals, coefficients, subtraction terms, sums.
# run_unpolarized_chain.sh (2026-12-25) = x519i_fhat.sh with (1) the masters by run_solve_family.sh (memory independent of the number of path pieces),
# (2) the rows K by coefficients_at_point_with_series.sh: where a pivot stored in a trace vanishes at the point (every point with s - s23 = 2) the rows come
# from the expansion in s around the point (to-series) instead of a reconstruction in (s, d), 80-100 times cheaper.
# x519i_fhat.sh (2026-12-23) = x519h_fhat.sh with the corrected cut library: the link multiple_polylog_library.m of the point directory goes to
# multiple_polylog_library.m (gEval of multiple_polylog_library.m is wrong when every letter is farther than 2 from 1; at the start of a counterterm line that is
# 2/3 < x0 |u| < 2 on the in-line and 2/3 < |u|/x0 < 2 on the out-line, u = -(1 + s - s23 + t)).
# x519h_fhat.sh = x519g_fhat.sh with the masters by x517e_arr.sh (segment matrices from the traces instead of restricting the symbolic
# files: hours saved for the large families; three transports as three processes) and the printout print_hats.wls.
# x519g_fhat.sh = x519f_fhat.sh with the assembly as an array (sum_unpolarized.wls: one task per family, then the sum; minutes instead of
# 3 h 20 min) and the printed result fhat_<pt>[.btag].txt (y17_show.wls).
# x519f_fhat.sh = x519e_fhat.sh with the assembly x518d_assemble.wls and the dir list coefficient_folders.txt (F93 gluon rows from F93_g1s3, F93_g2s3).
# x519e_fhat.sh = x519d_fhat.sh with the assembly x518c_assemble.wls (F149, F150, F151 counted once: only their _g1, _g2 dirs).
# x519d_fhat.sh <s> <t> <s23> [nn] [digits] [btag | none] [ctdig | none]: as x519c_fhat.sh with a 7th argument ctdig = digits of the
# counterterm (subtraction_line_more_digits.wls, subtraction_terms_more_digits.wls with env CTDIG; output ctst/<pt>.dg<ctdig>/); without it the counterterm is that of x520/x521.
# x519c_fhat.sh: as x519b_fhat.sh with x517c (symbolic matrices of y02_st4.sh when present).
# x519b_fhat.sh <s> <t> <s23> [nn = 64] [digits = 60] [btag | none] (2026-12-23, notes 245(i); = x519_fhat.sh with the boundary tag btag,
# e.g. hp100 = boundary of round1_transport_coefficients.sh; results then carry the suffix .<btag>; the base point (3, -1/2, 1/3) is allowed): F-hat_1, F-hat_2 at O(alphaS^3), all channels, at a general
# point.  Run on the login node: it only submits.  Jobs:
#   (1) per family: matrices on the segment from the base point (coefficients_at_point.sh fam) and the masters (x517_eval.wls)   [x517_arr.sh]
#   (2) per amplitude dir: K exact in d at the point (coefficients_at_point.sh dir), three dirs per task
#   (3) counterterm at the point: quadrature route of x522 (one_loop_gg_at_point, subtraction_double_poles_quark, subtraction_double_poles_gluon, subtraction_line, subtraction_terms) with s23 = <s23>
#   (4) assembly x518_assemble.wls -> hat518_<pt>.m, log logs_x01/pt3/<pt>/assemble.log (pole residuals, hats)
# nn = Chebyshev nodes per piece, digits = working precision of the transport (accuracy is measured by the node-number difference).
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; NN=${4:-64}; DG=${5:-60}; BT=${6:-none}; SX=; [ $BT = none ] || SX=.$BT; CD=${7:-none}; CX=; CL=subtraction_line.wls; CC=subtraction_terms.wls; CE=; [ $CD = none ] || { CX=.dg$CD; CL=subtraction_line_more_digits.wls; CC=subtraction_terms_more_digits.wls; CE=" CTDIG=$CD"; }
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"
NF=$(wc -l < fams_all.txt); ND=$(wc -l < coefficient_folders.txt); NK=$(( (ND+2)/3 ))
je=$($SB -J e3_$PT -c4 --mem=64G -t 12:00:00 --array=1-$NF -o $LG/job_ev${SX}_%a.log run_solve_family.sh fams_all.txt $S1 $T1 $Y1 $NN $DG $BT)
jk=$($SB -J k3_$PT -c4 --mem=128G -t 12:00:00 --array=1-$NK -o $LG/amp_%a.log --wrap "cd $D; for i in \$(seq \$(( (SLURM_ARRAY_TASK_ID-1)*3+1 )) \$(( SLURM_ARRAY_TASK_ID*3 ))); do [ \$i -le $ND ] && SLURM_ARRAY_TASK_ID=\$i bash coefficients_at_point_with_series.sh coefficient_folders.txt $S1 $T1 $Y1 '4 6 8 12'; done; true")
# counterterm (copy of x522_ctpt.sh with the third coordinate)
P=$D/pt_$PT; O=$D/ctst/$PT$CX; mkdir -p $P/logs $O/ctl $O/logs
for f in K1fc4.m K1fc_q.m born_fc.m int1fc_gg.m k1fcg splitting_kernels.m splitting_kernels_with_gluon_nlo.m multiple_polylog_library.m word_integrator.m; do
  [ $f = multiple_polylog_library.m ] && ln -sfn $D/multiple_polylog_library.m $P/$f
  [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
[ -s $P/lines.txt ] || cp $D/lines_unpolarized.txt $P/lines.txt
ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1$CE"
W="module load mathematica/15.0; $ENV; cd $P; WolframKernel -noprompt -script $D"
if [ -s $O/ctfc.m ] && [ -s $O/ct9.m ]; then j1=have; j4=have; j5=have; j6=have; j7=have; DEPC=; else
dep=""; dc=""
if [ ! -s $P/K1fc_gg_in.m ] || [ ! -s $P/K1fc_gg_out.m ]; then j1=$($SB -J ct3k -c8 --mem=32G -t 2:00:00 -o $P/logs/K1gg.log --wrap "$W/one_loop_gg_at_point.wls"); dep="-d afterok:$j1"; fi
[ -s $P/ct1x.m ] || { j4=$($SB -J ct3o -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1x.log --wrap "$W/subtraction_double_poles_quark.wls"); dc="$dc:$j4"; }
[ -s $P/ct1g.m ] || { j5=$($SB -J ct3o -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1g.log --wrap "$W/subtraction_double_poles_gluon.wls"); dc="$dc:$j5"; }
j6=$($SB -J ct3l -c8 --mem=32G -t 3:00:00 --array=1-36 $dep -o $O/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $P/lines.txt | tr '|' ' '); module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CL \$1 \"\$2\" \$3 \$4")
j7=$($SB -J ct3c -c1 --mem=16G -t 2:00:00 -d afterok:$j6$dc -o $O/logs/ct521.log --wrap "module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CC"); DEPC=:$j7; fi
jp=$($SB -J p3_$PT -c2 --mem=40G -t 01:30:00 --array=1-$NF -d afterany:$je:$jk$DEPC -o $LG/part${SX}_%a.log --wrap "module load mathematica/15.0; cd $D; export X518_ONLY=\$(sed -n \${SLURM_ARRAY_TASK_ID}p fams_all.txt); WolframKernel -noprompt -script sum_unpolarized.wls $S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt none 1 $BT")
ja=$($SB -J a3_$PT -c2 --mem=40G -t 00:50:00 -d afterany:$jp -o $LG/assemble$SX.log --wrap "module load mathematica/15.0; cd $D; export X518_MERGE=1; WolframKernel -noprompt -script sum_unpolarized.wls $S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt ctst/$PT$CX 1 $BT && WolframKernel -noprompt -script print_hats.wls hat518_$PT$SX.m 40 > fhat_$PT$SX.txt")
echo "$(date '+%F %T') point ($S1, $T1, $Y1) nn $NN digits $DG boundary $BT counterterm digits $CD: masters $je, K $jk, counterterm ${j1:-have} ${j4:-have} ${j5:-have} $j6 $j7, rows per family $jp, sum $ja -> hat518_$PT$SX.m, fhat_$PT$SX.txt" | tee -a logs_x01/x519_jobs.txt
