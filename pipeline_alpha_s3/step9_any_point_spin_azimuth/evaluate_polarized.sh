#!/bin/bash
# evaluate_polarized.sh: The same for polarized partons: helicity, transversity, linearly polarized gluons, T-odd terms.
# evaluate_polarized.sh <s> <t> <s23> [ctdig = 38]   every polarized block of F-hat_1, F-hat_2 at O(alphaS^3) (s23 > 0) at the point (rationals,
#                                          Q = mu = 1): transversity (qq, qqbar), one linear gluon (LI: gq, gg; LO: qg, gg), two linear
#                                          gluons (gg), helicity (five channels), T-odd (gq, qg, gg {3,4}, gg {4,3}).  Login node: it only submits.
# evaluate_polarized.sh show <s> <t> <s23> [digits = 20]   plain numbers (N = 3) and pole residuals of the finished blocks (small batch job per file).
# Needs the unpolarized run of the same point first: evaluate_unpolarized.sh <s> <t> <s23> (masters of every family, hat518_<pt>.m, pt_<pt>/K1fc_gg_*.m).
# Version of 2026-12-25 (the version of 2026-12-24 is fhat_pol_v1.sh: its T-odd part used the symmetric system and is not valid).
# Per point: rows of all blocks from the saved traces (coefficients_at_point_polarized.sh); counterterms (the scripts of y12_xx.sh, linear_gluon_subtraction_terms.sh, two_linear_gluons_subtraction_terms.sh,
# y37_ct.sh, todd_run_subtraction.sh, with the corrected cut library multiple_polylog_library.m); T-odd: Z of the top integral of F12 (rows on the segment from the
# base point derivative_of_extra_function.sh, F12 masters at 64 points of the segment integrals_f12_on_path.sh, quadrature run_extra_function.sh; the base value
# Kfam/F12_y1top_base.m is point independent); assemblies y11e (transversity), run_sum_polarized.sh (LI, LO, LL, HH), run_sum_todd_at_point.sh (T-odd).
# Nothing symbolic is recomputed.  Output hat518{xx,xb,LLI,LLO,LL,HH,TOd}_<pt>.m; logs in logs_x01/pt3/<pt>/.
D=/path/to/workdir/detector_test/nnlo; cd $D
if [ "$1" = show ]; then PT=$(echo "${2}_${3}_${4}" | sed 's|/|o|g; s|-|m|g'); DG=${5:-20}
  for b in xx xb LLI LLO LL HH TOd; do f=hat518${b}_$PT.m; [ -s $f ] || { echo "== $b: no result yet"; continue; }; echo "== $b"
    srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script print_hats.wls $f $DG" 2> /dev/null | tr -d '"'; done; exit 0; fi
[ $# -ge 3 ] || { sed -n 3,6p $0; exit 2; }
source $D/wait_for_mathematica_licence.sh
S1=$1; T1=$2; Y1=$3; CD=${4:-38}; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG
for f in hat518_$PT.m pt_$PT/K1fc_gg_pt.m pt_$PT/K1fc_gg_in.m pt_$PT/K1fc_gg_out.m; do
  [ -s $f ] || { echo "missing $f: run  bash evaluate_unpolarized.sh $S1 $T1 $Y1  first and wait for it"; exit 1; }; done
[ -s Kfam/F12_y1top_base.m ] || { echo "missing Kfam/F12_y1top_base.m (base value of the F12 top integral: run_integrals_f12_at_nodes.sh array, then run_extra_function.sh; once)"; exit 1; }
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; WK="WolframKernel -noprompt -script $D"
NF=$(wc -l < fams_all.txt); MAP=logs_x01/family_lists/shared_masters.txt
pdir() { # <point dir> <files of nnlo/ to link> : point directory with the corrected cut library under the name the scripts read
  local P=$1 f; shift; mkdir -p $P/logs; ln -sfn $D/multiple_polylog_library.m $P/multiple_polylog_library.m
  for f in "$@"; do [ -e $D/$f ] || { echo "missing input $f"; exit 1; }; [ -L $P/$f ] || [ -e $P/$f ] || ln -s $D/$f $P/$f; done; }
sub() { local j; j=$("$@" 2> /dev/null < /dev/null); [ -n "$j" ] || { echo "not submitted: ${*:1:12} ..." >&2; exit 1; }; echo $j; }
lines() { # <name> <n> <dependency> <line file> <line script> <env> <out dir> : one array task per line of the file
  sub $SB -J $1 -c8 --mem=32G -t 3:00:00 --array=1-$2 ${3:+-d afterok:$3} -o $7/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/$4 | tr '|' ' '); $ML; $6; cd $7; $WK/$5 \$1 \"\$2\" \$3 \$4"; }
# rows of all blocks at the point
jr=$(sub $SB -J kp_$PT -c4 --mem=64G -t 4:00:00 --array=1-$NF -o $LG/rows_%a.log coefficients_at_point_polarized.sh fams_all.txt $S1 $T1 $Y1) || exit 1
# transversity (class 2)
declare -A CT
while read CH XT Y KF C1; do P=$D/pt_${PT}_$XT; O=$D/ctst/$PT.$XT; mkdir -p $O/ctl $O/logs; pdir $P $KF born_fc_xx.m splitting_kernels.m word_integrator.m
  E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTDIG=$CD"
  a=$(sub $SB -J ct${XT}1 -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1.log --wrap "$ML; $E; cd $P; $WK/$C1") || exit 1
  b=$(lines ct${XT}l 4 "" ${Y}_subtraction_lines.txt ${Y}_subtraction_line.wls "$E" $O) || exit 1
  CT[$XT]=$(sub $SB -J ct${XT}c -c1 --mem=16G -t 2:00:00 -d afterok:$a:$b -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/${Y}_subtraction_terms.wls") || exit 1
done <<EOT
qq xx transversity_qq K1fc_xx.m transversity_qq_subtraction_double_poles.wls
qqbar xb transversity_qqbar K1fc_xb.m transversity_qqbar_subtraction_double_poles.wls
EOT
# one linear gluon (class 4)
declare -A KG
for SET in LI LO; do P=$D/pt_${PT}_$SET; O=$D/ctst/$PT.$SET; mkdir -p $O/ctl $O/logs
  pdir $P splitting_kernels.m splitting_kernels_with_gluon_nlo.m word_integrator.m splitting_kernels_linear_gluon.m K1fc4_$SET.m born_fc_$SET.m int1fc_${SET}gg.m k1fc_${SET}gg
  for v in pt in out; do [ -e $P/K1fc_gg_$v.m ] || ln -s $D/pt_$PT/K1fc_gg_$v.m $P/K1fc_gg_$v.m; done
  E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' CTSET=$SET X220_SGG=1 CTDIG=$CD"
  KG[$SET]=$(sub $SB -J cLk$SET -c8 --mem=32G -t 3:00:00 -o $P/logs/K1gg.log --wrap "$ML; $E; cd $P; $WK/linear_gluon_one_loop_gg.wls") || exit 1
  a=$(sub $SB -J cL1$SET -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1L.log --wrap "$ML; $E; cd $P; $WK/linear_gluon_subtraction_double_poles.wls") || exit 1
  b=$(lines cLl$SET 12 ${KG[$SET]} linear_gluon_subtraction_lines_$SET.txt linear_gluon_subtraction_line.wls "$E" $O) || exit 1
  CT[$SET]=$(sub $SB -J cLc$SET -c1 --mem=16G -t 2:00:00 -d afterok:$b:$a -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/linear_gluon_subtraction_terms.wls") || exit 1
done
# two linear gluons (class 5)
P=$D/pt_${PT}_LL; pdir $P splitting_kernels.m splitting_kernels_with_gluon_nlo.m word_integrator.m splitting_kernels_linear_gluon.m int1fc_LLgg.m k1fc_LLgg
for v in pt in out; do [ -e $P/K1fc_gg_$v.m ] || ln -s $D/pt_$PT/K1fc_gg_$v.m $P/K1fc_gg_$v.m
  for S in LI LO; do [ -L $P/K1fc_gg_${S}_$v.m ] || ln -s $D/pt_${PT}_$S/K1fc_gg_${S}_$v.m $P/K1fc_gg_${S}_$v.m; done; done
E0="export CTDIR=$P/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"
for S in L22 L33; do mkdir -p $D/ctst/$PT.$S/ctl $D/ctst/$PT.$S/logs; done
a=$(sub $SB -J cLLk -c8 --mem=48G -t 2:00:00 -d afterok:${KG[LI]}:${KG[LO]} -o $P/logs/K1gg.log --wrap "$ML; $E0; cd $P; $WK/two_linear_gluons_one_loop_gg.wls") || exit 1
b=$(sub $SB -J cLLl -c8 --mem=32G -t 3:00:00 --array=1-8 -d afterok:$a -o $P/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/two_linear_gluons_subtraction_lines.txt | tr '|' ' '); $ML; $E0 CTSET=\$1 CTOUT=$D/ctst/$PT.\$1/; cd $D/ctst/$PT.\$1; $WK/linear_gluon_subtraction_line.wls \$2 \"\$3\" \$4 \$5") || exit 1
CT[LL]=$(sub $SB -J cLLc -c1 --mem=16G -t 2:00:00 -d afterok:$b -o $P/logs/ct.log --wrap "$ML; for S in L22 L33; do $E0 CTSET=\$S CTOUT=$D/ctst/$PT.\$S/; cd $D/ctst/$PT.\$S; $WK/two_linear_gluons_subtraction_terms.wls; done") || exit 1
# helicity (class 3)
P=$D/pt_${PT}_HH; O=$D/ctst/$PT.HH; mkdir -p $O/ctl $O/logs
pdir $P splitting_kernels.m splitting_kernels_with_gluon_nlo.m word_integrator.m splitting_kernels_helicity.m born_fc.m K1fc4.m helicity_signs.m born_fc_HH.m int1fc_HH4.m k1fc_HH4 int1fc_HHgg.m k1fc_HHgg int1fc_qH.m k1fc_qH
[ -L $P/K1fc_gg_pt.m ] || ln -s $D/pt_$PT/K1fc_gg_pt.m $P/K1fc_gg_pt.m
E="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"; W="$ML; $E; cd $P; $WK"
a=$(sub $SB -J cHv4 -c8 --mem=48G -t 2:00:00 -o $P/logs/K1pt_HH4.log --wrap "$W/helicity_one_loop_at_point.wls HH4") || exit 1
g=$(sub $SB -J cHk -c8 --mem=48G -t 2:00:00 -o $P/logs/K1gg.log --wrap "$W/helicity_one_loop_gg.wls") || exit 1
c=$(sub $SB -J cHq -c8 --mem=64G -t 2:00:00 -d afterok:$a -o $P/logs/K1pt_qH.log --wrap "$W/helicity_one_loop_at_point.wls qH") || exit 1
o=$(sub $SB -J cH1 -c4 --mem=32G -t 2:00:00 -d afterok:$a:$g -o $P/logs/ct1H.log --wrap "$W/helicity_subtraction_double_poles.wls") || exit 1
b=$(lines cHl 48 $a:$g:$c helicity_subtraction_lines.txt helicity_subtraction_line.wls "$E" $O) || exit 1
CT[HH]=$(sub $SB -J cHc -c1 --mem=16G -t 2:00:00 -d afterok:$b:$o -o $O/logs/ct.log --wrap "$ML; $E; cd $O; $WK/helicity_subtraction_terms.wls") || exit 1
# T-odd (class 6): counterterm and Z of the top integral of F12 at the point
CT[TO]=$(sub $SB -J ctTO -c2 --mem=32G -t 1:00:00 -o $LG/ctTO.log todd_run_subtraction.sh $S1 $T1 $Y1 $CD) || exit 1
jt=$(sub $SB -J ztr -c4 --mem=16G -t 1:00:00 -o $LG/ztop_rows.log derivative_of_extra_function.sh $S1 $T1 $Y1) || exit 1
js=$(sub $SB -J zts -c4 --mem=64G -t 3:00:00 --array=1-$(wc -l < allch_e/f12_path_points.txt) -o /dev/null integrals_f12_on_path.sh allch_e/f12_path_points.txt $S1 $T1 $Y1) || exit 1
jz=$(sub $SB -J ztz -c2 --mem=32G -t 2:00:00 -d afterok:$jt:$js -o $LG/ztop.log run_extra_function.sh all $S1 $T1 $Y1) || exit 1
# assemblies
asm() { # <name> <dependencies> <env or :> <script> <counterterm dir>
  sub $SB -J a$1 -c8 --mem=64G -t 3:00:00 -d afterany:$2 -o $LG/assemble_$1.log --wrap "$ML; cd $D; $3; $WK/$4 $S1 $T1 $Y1 fams_all.txt $MAP $5 1 none"; }
axx=$(asm xx $jr:${CT[xx]} "export Y11_CH=qq" sum_transversity_at_point.wls ctst/$PT.xx) || exit 1
axb=$(asm xb $jr:${CT[xb]} "export Y11_CH=qqbar" sum_transversity_at_point.wls ctst/$PT.xb) || exit 1
cl() { sed -n 's/.*closing job \([0-9]*\).*/\1/p'; }   # job id of the closing job from the line that run_sum_polarized.sh and run_sum_todd_at_point.sh print
aLI=$(bash run_sum_polarized.sh LI $S1 $T1 $Y1 none $jr:${CT[LI]} | cl); aLO=$(bash run_sum_polarized.sh LO $S1 $T1 $Y1 none $jr:${CT[LO]} | cl)
[ -n "$aLI" ] && [ -n "$aLO" ] || { echo "assemblies LI, LO not submitted"; exit 1; }
aLL=$(bash run_sum_polarized.sh LL $S1 $T1 $Y1 none $jr:${CT[LL]}:$aLI:$aLO | cl); aHH=$(bash run_sum_polarized.sh HH $S1 $T1 $Y1 none $jr:${CT[HH]} | cl)
aTO=$(bash run_sum_todd_at_point.sh $S1 $T1 $Y1 none $jr:${CT[TO]}:$jz | cl)
[ -n "$aLL" ] && [ -n "$aHH" ] && [ -n "$aTO" ] || { echo "assemblies LL, HH, T-odd not all submitted"; exit 1; }
echo "$(date '+%F %T') polarized blocks at ($S1, $T1, $Y1), ctdig $CD: rows $jr; counterterms xx ${CT[xx]} xb ${CT[xb]} LI ${CT[LI]} LO ${CT[LO]} LL ${CT[LL]} HH ${CT[HH]} TO ${CT[TO]}; Z of the F12 top integral $jt $js $jz; assemblies xx $axx xb $axb LI $aLI LO $aLO LL $aLL HH $aHH TO $aTO -> hat518{xx,xb,LLI,LLO,LL,HH,TOd}_$PT.m; then: bash evaluate_polarized.sh show $S1 $T1 $Y1" | tee -a logs_x01/x519_jobs.txt
