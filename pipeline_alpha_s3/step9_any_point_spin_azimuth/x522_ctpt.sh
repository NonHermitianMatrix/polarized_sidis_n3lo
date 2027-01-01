#!/bin/bash
# x522_ctpt.sh <s1> <t1> (2026-12-24, notes 245(i)): counterterms of all five channels at (s1, t1, 1/3) by the quadrature route.
# Steps: gg coefficients on the two lines (x471b_K1gg, 5 min), CT_1 (x471b_ct1x, x471b_ct1g, 1-2 min), 36 lines (x520_ctline, 1-2 min each),
# combination (x521_ct, seconds).  No w2G/w2Gg, no word expansion, no 300-digit evaluation.
# Output ctst/<tag>/ctfc.m (qq, qqbar) and ctst/<tag>/ct9.m (qg, gq, gg); inputs and K1fc_gg_*.m, ct1x.m, ct1g.m in pt_<tag>/.
# Run on the login node: only makes the directories and submits the jobs.
set -e
D=/path/to/workdir/detector_test/nnlo; S1=$1; T1=$2
TAG=$(echo "${S1}_${T1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_$TAG; O=$D/ctst/$TAG; mkdir -p $P/logs $O/ctl $O/logs
for f in K1fc4.m K1fc_q.m born_fc.m int1fc_gg.m k1fcg x213_kernels.m x213g_kernels.m x217_mpl2.m x221_int.m; do
  [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
[ -s $P/lines.txt ] || cp $D/pt_7o2_m2o5/lines.txt $P/lines.txt
ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,1/3' X220_SGG=1"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"
W="module load mathematica/15.0; $ENV; cd $P; WolframKernel -noprompt -script $D"
dep=""
if [ ! -s $P/K1fc_gg_in.m ] || [ ! -s $P/K1fc_gg_out.m ]; then j1=$($SB -J ct522k -c8 --mem=32G -t 2:00:00 -o $P/logs/K1gg.log --wrap "$W/x471b_K1gg.wls" 2>/dev/null); dep="-d afterok:$j1"; fi
dc=""
[ -s $P/ct1x.m ] || { j4=$($SB -J ct522o -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1x.log --wrap "$W/x471b_ct1x.wls" 2>/dev/null); dc="$dc:$j4"; }
[ -s $P/ct1g.m ] || { j5=$($SB -J ct522o -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1g.log --wrap "$W/x471b_ct1g.wls" 2>/dev/null); dc="$dc:$j5"; }
j6=$($SB -J ct520 -c8 --mem=32G -t 3:00:00 --array=1-36 $dep -o $O/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $P/lines.txt | tr '|' ' '); module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/x520_ctline.wls \$1 \"\$2\" \$3 \$4" 2>/dev/null)
j7=$($SB -J ct521 -c1 --mem=16G -t 2:00:00 -d afterok:$j6$dc -o $O/logs/ct521.log --wrap "module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/x521_ct.wls" 2>/dev/null)
echo "$O: K1gg ${j1:-have} ct1x ${j4:-have} ct1g ${j5:-have} lines $j6 combination $j7" | tee -a $D/logs_x01/x522_jobs.txt
