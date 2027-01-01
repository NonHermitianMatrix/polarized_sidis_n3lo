#!/bin/bash
# y23_ct.sh <LI|LO> <s> <t> <s23> [ctdig = 38] (2026-12-23, notes 245(i), class 4): counterterm of one linear-gluon set at a point, as the
# counterterm stage of x519h_fhat.sh.  Run on the login node: it only submits.  Needs K1fc4_<set>.m, born_fc_<set>.m (y22_k1.sh / y22b_K1),
# int1fc_<set>gg.m, k1fc_<set>gg/ (y22_k1gg.sh) and the UU gg coefficients of the point, pt_<pt>/K1fc_gg_{pt,in,out}.m (x471b_K1gg).
# Output ctst/<pt>.<set>/ct9.m ("CT9" -> {channel, projection} -> eps^-4..0), channels gq, gg (LI) or qg, gg (LO).
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; SET=$1; S1=$2; T1=$3; Y1=$4; CD=${5:-38}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_$SET; O=$D/ctst/$PT.$SET; mkdir -p $P/logs $O/ctl $O/logs
for f in x213g_kernels.m x217_mpl2.m x221_int.m y23_kernL.m K1fc4_$SET.m born_fc_$SET.m int1fc_${SET}gg.m k1fc_${SET}gg; do
  [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
for v in pt in out; do f=K1fc_gg_$v.m; [ -e $P/$f ] || ln -s $D/pt_$PT/$f $P/$f; [ -e $P/$f ] || { echo "missing UU input pt_$PT/$f"; exit 1; }; done
ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTSET=$SET X220_SGG=1 CTDIG=$CD"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; W="module load mathematica/15.0; $ENV; cd $P; WolframKernel -noprompt -script $D"
j1=$($SB -J cLk$SET -c8 --mem=32G -t 3:00:00 -o $P/logs/K1gg.log --wrap "$W/y23_K1gg.wls" 2> /dev/null)
j5=$($SB -J cL1$SET -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1L.log --wrap "$W/y23_ct1.wls" 2> /dev/null)
j6=$($SB -J cLl$SET -c8 --mem=32G -t 3:00:00 --array=1-12 -d afterok:$j1 -o $O/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/y23_lines_$SET.txt | tr '|' ' '); module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/y23_ctline.wls \$1 \"\$2\" \$3 \$4" 2> /dev/null)
j7=$($SB -J cLc$SET -c1 --mem=16G -t 2:00:00 -d afterok:$j6:$j5 -o $O/logs/ct.log --wrap "module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/y23_ct.wls" 2> /dev/null)
echo "$(date '+%F %T') set $SET point ($S1, $T1, $Y1) ctdig $CD: K1gg $j1, ct1 $j5, lines $j6, combination $j7 -> ctst/$PT.$SET/ct9.m" | tee -a logs_x01/y20/jobs.txt
