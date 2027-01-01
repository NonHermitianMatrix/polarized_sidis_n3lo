#!/bin/bash
# fhat_pol.sh <s> <t> <s23> [ctdig = 38]   every polarized block of F-hat_1, F-hat_2 at O(alphaS^3) (s23 > 0) at the point (rationals,
#                                          Q = mu = 1): transversity (qq, qqbar), one linear gluon (LI: gq, gg; LO: qg, gg), two linear
#                                          gluons (gg), helicity (five channels), T-odd (gq, qg, gg {3,4}, gg {4,3}).  Login node: it only submits.
# fhat_pol.sh show <s> <t> <s23> [digits = 20]   plain numbers (N = 3) and pole residuals of the finished blocks (small batch job per file).
# Needs the unpolarized run of the same point first: fhat.sh <s> <t> <s23> (masters of every family, hat518_<pt>.m, pt_<pt>/K1fc_gg_*.m).
# Version of 2026-12-25 (the version of 2026-12-24 is fhat_pol_v1.sh: its T-odd part used the symmetric system and is not valid).
# Per point: rows of all blocks from the saved traces (y116_recon.sh); counterterms (the scripts of y12_xx.sh, y23_ct.sh, y27_ct.sh,
# y37_ct.sh, y56c_job.sh, with the corrected cut library x217_mpl3.m); T-odd: Z of the top integral of F12 (rows on the segment from the
# base point y113_rows.sh, F12 masters at 64 points of the segment y114_seg.sh, quadrature y115_run.sh; the base value
# Kfam/F12_y1top_base.m is point independent); assemblies y11e (transversity), y90_asm.sh (LI, LO, LL, HH), y110_asm.sh (T-odd).
# Nothing symbolic is recomputed.  Output hat518{xx,xb,LLI,LLO,LL,HH,TOd}_<pt>.m; logs in logs_x01/pt3/<pt>/.
D=/path/to/workdir/detector_test/nnlo; cd $D
if [ "$1" = show ]; then PT=$(echo "${2}_${3}_${4}" | sed 's|/|o|g; s|-|m|g'); DG=${5:-20}
  for b in xx xb LLI LLO LL HH TOd; do f=hat518${b}_$PT.m; [ -s $f ] || { echo "== $b: no result yet"; continue; }; echo "== $b"
    srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script y17b_show.wls $f $DG" 2> /dev/null | tr -d '"'; done; exit 0; fi
[ $# -ge 3 ] || { sed -n 2,5p $0; exit 2; }
source $D/wkenv.sh
S1=$1; T1=$2; Y1=$3; CD=${4:-38}; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG
for f in hat518_$PT.m pt_$PT/K1fc_gg_pt.m pt_$PT/K1fc_gg_in.m pt_$PT/K1fc_gg_out.m; do
  [ -s $f ] || { echo "missing $f: run  bash fhat.sh $S1 $T1 $Y1  first and wait for it"; exit 1; }; done
[ -s Kfam/F12_y1top_base.m ] || { echo "missing Kfam/F12_y1top_base.m (base value of the F12 top integral: y112b_node.sh array, then y115_run.sh; once)"; exit 1; }
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; WK="WolframKernel -noprompt -script $D"
NF=$(wc -l < fams_all.txt); MAP=logs_x01/x269b_tmp/x419_map_all.txt
pdir() { # <point dir> <files of nnlo/ to link> : point directory with the corrected cut library under the name the scripts read
  local P=$1 f; shift; mkdir -p $P/logs; ln -sfn $D/x217_mpl3.m $P/x217_mpl2.m
  for f in "$@"; do [ -e $D/$f ] || { echo "missing input $f"; exit 1; }; [ -L $P/$f ] || [ -e $P/$f ] || ln -s $D/$f $P/$f; done; }
sub() { local j; j=$("$@" 2> /dev/null < /dev/null); [ -n "$j" ] || { echo "not submitted: ${*:1:12} ..." >&2; exit 1; }; echo $j; }
lines() { # <name> <n> <dependency> <line file> <line script> <env> <out dir> : one array task per line of the file
  sub $SB -J $1 -c8 --mem=32G -t 3:00:00 --array=1-$2 ${3:+-d afterok:$3} -o $7/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/$4 | tr '|' ' '); $ML; $6; cd $7; $WK/$5 \$1 \"\$2\" \$3 \$4"; }
# rows of all blocks at the point
jr=$(sub $SB -J kp_$PT -c4 --mem=64G -t 4:00:00 --array=1-$NF -o $LG/rows_%a.log y116_recon.sh fams_all.txt $S1 $T1 $Y1) || exit 1
# transversity (class 2)
declare -A CT
while read CH XT Y KF C1; do P=$D/pt_${PT}_$XT; O=$D/ctst/$PT.$XT; mkdir -p $O/ctl $O/logs; pdir $P $KF born_fc_xx.m x213_kernels.m x221_int.m
  E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTDIG=$CD"
  a=$(sub $SB -J ct${XT}1 -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1.log --wrap "$ML; $E; cd $P; $WK/$C1") || exit 1
  b=$(lines ct${XT}l 4 "" ${Y}_lines.txt ${Y}b_ctline.wls "$E" $O) || exit 1
  CT[$XT]=$(sub $SB -J ct${XT}c -c1 --mem=16G -t 2:00:00 -d afterok:$a:$b -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/${Y}_ct.wls") || exit 1
done <<EOT
qq xx y09 K1fc_xx.m y09_ct1xx.wls
qqbar xb y10 K1fc_xb.m y10_ct1xb.wls
EOT
# one linear gluon (class 4)
declare -A KG
for SET in LI LO; do P=$D/pt_${PT}_$SET; O=$D/ctst/$PT.$SET; mkdir -p $O/ctl $O/logs
  pdir $P x213_kernels.m x213g_kernels.m x221_int.m y23_kernL.m K1fc4_$SET.m born_fc_$SET.m int1fc_${SET}gg.m k1fc_${SET}gg
  for v in pt in out; do [ -e $P/K1fc_gg_$v.m ] || ln -s $D/pt_$PT/K1fc_gg_$v.m $P/K1fc_gg_$v.m; done
  E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTSET=$SET X220_SGG=1 CTDIG=$CD"
  KG[$SET]=$(sub $SB -J cLk$SET -c8 --mem=32G -t 3:00:00 -o $P/logs/K1gg.log --wrap "$ML; $E; cd $P; $WK/y23_K1gg.wls") || exit 1
  a=$(sub $SB -J cL1$SET -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1L.log --wrap "$ML; $E; cd $P; $WK/y23_ct1.wls") || exit 1
  b=$(lines cLl$SET 12 ${KG[$SET]} y23_lines_$SET.txt y23_ctline.wls "$E" $O) || exit 1
  CT[$SET]=$(sub $SB -J cLc$SET -c1 --mem=16G -t 2:00:00 -d afterok:$b:$a -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/y23_ct.wls") || exit 1
done
# two linear gluons (class 5)
P=$D/pt_${PT}_LL; pdir $P x213_kernels.m x213g_kernels.m x221_int.m y23_kernL.m int1fc_LLgg.m k1fc_LLgg
for v in pt in out; do [ -e $P/K1fc_gg_$v.m ] || ln -s $D/pt_$PT/K1fc_gg_$v.m $P/K1fc_gg_$v.m
  for S in LI LO; do [ -L $P/K1fc_gg_${S}_$v.m ] || ln -s $D/pt_${PT}_$S/K1fc_gg_${S}_$v.m $P/K1fc_gg_${S}_$v.m; done; done
E0="export CTDIR=$P/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"
for S in L22 L33; do mkdir -p $D/ctst/$PT.$S/ctl $D/ctst/$PT.$S/logs; done
a=$(sub $SB -J cLLk -c8 --mem=48G -t 2:00:00 -d afterok:${KG[LI]}:${KG[LO]} -o $P/logs/K1gg.log --wrap "$ML; $E0; cd $P; $WK/y27_K1gg.wls") || exit 1
b=$(sub $SB -J cLLl -c8 --mem=32G -t 3:00:00 --array=1-8 -d afterok:$a -o $P/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/y27_lines.txt | tr '|' ' '); $ML; $E0 CTSET=\$1 CTOUT=$D/ctst/$PT.\$1/; cd $D/ctst/$PT.\$1; $WK/y23_ctline.wls \$2 \"\$3\" \$4 \$5") || exit 1
CT[LL]=$(sub $SB -J cLLc -c1 --mem=16G -t 2:00:00 -d afterok:$b -o $P/logs/ct.log --wrap "$ML; for S in L22 L33; do $E0 CTSET=\$S CTOUT=$D/ctst/$PT.\$S/; cd $D/ctst/$PT.\$S; $WK/y27_ct.wls; done") || exit 1
# helicity (class 3)
P=$D/pt_${PT}_HH; O=$D/ctst/$PT.HH; mkdir -p $O/ctl $O/logs
pdir $P x213_kernels.m x213g_kernels.m x221_int.m y33_kernH.m born_fc.m K1fc4.m sigH.m born_fc_HH.m int1fc_HH4.m k1fc_HH4 int1fc_HHgg.m k1fc_HHgg int1fc_qH.m k1fc_qH
[ -L $P/K1fc_gg_pt.m ] || ln -s $D/pt_$PT/K1fc_gg_pt.m $P/K1fc_gg_pt.m
E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"; W="$ML; $E; cd $P; $WK"
a=$(sub $SB -J cHv4 -c8 --mem=48G -t 2:00:00 -o $P/logs/K1pt_HH4.log --wrap "$W/y37_K1pt.wls HH4") || exit 1
g=$(sub $SB -J cHk -c8 --mem=48G -t 2:00:00 -o $P/logs/K1gg.log --wrap "$W/y35_K1gg.wls") || exit 1
c=$(sub $SB -J cHq -c8 --mem=64G -t 2:00:00 -d afterok:$a -o $P/logs/K1pt_qH.log --wrap "$W/y37_K1pt.wls qH") || exit 1
o=$(sub $SB -J cH1 -c4 --mem=32G -t 2:00:00 -d afterok:$a:$g -o $P/logs/ct1H.log --wrap "$W/y35_ct1.wls") || exit 1
b=$(lines cHl 48 $a:$g:$c y35_lines.txt y37_ctline.wls "$E" $O) || exit 1
CT[HH]=$(sub $SB -J cHc -c1 --mem=16G -t 2:00:00 -d afterok:$b:$o -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/y35_ct.wls") || exit 1
# T-odd (class 6): counterterm and Z of the top integral of F12 at the point
CT[TO]=$(sub $SB -J ctTO -c2 --mem=32G -t 1:00:00 -o $LG/ctTO.log y56c_job.sh $S1 $T1 $Y1 $CD) || exit 1
jt=$(sub $SB -J ztr -c4 --mem=16G -t 1:00:00 -o $LG/ztop_rows.log y113_rows.sh $S1 $T1 $Y1) || exit 1
js=$(sub $SB -J zts -c4 --mem=64G -t 3:00:00 --array=1-$(wc -l < allch_e/y114_lams.txt) -o /dev/null y114_seg.sh allch_e/y114_lams.txt $S1 $T1 $Y1) || exit 1
jz=$(sub $SB -J ztz -c2 --mem=32G -t 2:00:00 -d afterok:$jt:$js -o $LG/ztop.log y115_run.sh all $S1 $T1 $Y1) || exit 1
# assemblies
asm() { # <name> <dependencies> <env or :> <script> <counterterm dir>
  sub $SB -J a$1 -c8 --mem=64G -t 3:00:00 -d afterany:$2 -o $LG/assemble_$1.log --wrap "$ML; cd $D; $3; $WK/$4 $S1 $T1 $Y1 fams_all.txt $MAP $5 1 none"; }
axx=$(asm xx $jr:${CT[xx]} "export Y11_CH=qq" y11e_assemble.wls ctst/$PT.xx) || exit 1
axb=$(asm xb $jr:${CT[xb]} "export Y11_CH=qqbar" y11e_assemble.wls ctst/$PT.xb) || exit 1
cl() { sed -n 's/.*closing job \([0-9]*\).*/\1/p'; }   # job id of the closing job from the line that y90_asm.sh and y110_asm.sh print
aLI=$(bash y90_asm.sh LI $S1 $T1 $Y1 none $jr:${CT[LI]} | cl); aLO=$(bash y90_asm.sh LO $S1 $T1 $Y1 none $jr:${CT[LO]} | cl)
[ -n "$aLI" ] && [ -n "$aLO" ] || { echo "assemblies LI, LO not submitted"; exit 1; }
aLL=$(bash y90_asm.sh LL $S1 $T1 $Y1 none $jr:${CT[LL]}:$aLI:$aLO | cl); aHH=$(bash y90_asm.sh HH $S1 $T1 $Y1 none $jr:${CT[HH]} | cl)
aTO=$(bash y110_asm.sh $S1 $T1 $Y1 none $jr:${CT[TO]}:$jz | cl)
[ -n "$aLL" ] && [ -n "$aHH" ] && [ -n "$aTO" ] || { echo "assemblies LL, HH, T-odd not all submitted"; exit 1; }
echo "$(date '+%F %T') polarized blocks at ($S1, $T1, $Y1), ctdig $CD: rows $jr; counterterms xx ${CT[xx]} xb ${CT[xb]} LI ${CT[LI]} LO ${CT[LO]} LL ${CT[LL]} HH ${CT[HH]} TO ${CT[TO]}; Z of the F12 top integral $jt $js $jz; assemblies xx $axx xb $axb LI $aLI LO $aLO LL $aLL HH $aHH TO $aTO -> hat518{xx,xb,LLI,LLO,LL,HH,TOd}_$PT.m; then: bash fhat_pol.sh show $S1 $T1 $Y1" | tee -a logs_x01/x519_jobs.txt
