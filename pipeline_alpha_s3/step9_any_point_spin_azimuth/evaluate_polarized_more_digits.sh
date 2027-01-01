#!/bin/bash
# evaluate_polarized_more_digits.sh: The polarized results again with the integrals of a run with more digits (tag hz100).
# evaluate_polarized_more_digits.sh <s> <t> <s23> <btag> [jobs to wait for, colon list] (2026-12-26)   the polarized blocks of evaluate_polarized.sh again with the
# masters of another boundary tag: only the seven assemblies are run (transversity xx, xb; one linear gluon LI, LO; two linear gluons LL;
# helicity HH; T-odd TOd).  The rows of the blocks and the counterterms (ctst/<pt>.<block>) do not depend on the boundary and are
# reused from the run of evaluate_polarized.sh at the point.  Z of the F12 top integral is made with the tag (job_extra_function_more_digits.sh ->
# Kfam/F12_ztop_<pt>.<btag>.m) unless it exists; the file without tag is good to 1e-16 only.  2026-12-26; former: fhat_pol_tag0.sh.
# Needs: evaluate_polarized.sh done at the point; the unpolarized result with the tag (hat518_<pt>.<btag>.m and Kfam/<F>_ev517_<pt>.<btag>.m of
# every family, e.g. from evaluate_unpolarized.sh with more than 12 digits, or a sum tag of y165/y168).
# Output hat518{xx,xb,LLI,LLO,LL,HH,TOd}_<pt>.<btag>.m; logs logs_x01/pt3/<pt>/assemble_*.<btag>*.log.  Login node: it only submits.
D=/path/to/workdir/detector_test/nnlo; cd $D; source $D/wait_for_mathematica_licence.sh
[ $# -ge 4 ] || { sed -n 3,5p $0; exit 2; }
S1=$1; T1=$2; Y1=$3; BT=$4; DEP=$5; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT
for b in xx xb LLI LLO LL HH TOd; do [ -s hat518${b}_$PT.m ] || { echo "no hat518${b}_$PT.m: run  bash evaluate_polarized.sh $S1 $T1 $Y1  first"; exit 1; }
  [ -e hat518${b}_$PT.$BT.m ] && { echo "hat518${b}_$PT.$BT.m exists"; exit 1; }; done
for c in xx xb LI LO HH TO L22 L33; do [ -d ctst/$PT.$c ] || { echo "no counterterm directory ctst/$PT.$c"; exit 1; }; done
[ -n "$DEP" ] || [ -s hat518_$PT.$BT.m ] || { echo "no hat518_$PT.$BT.m"; exit 1; }
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; MAP=logs_x01/family_lists/shared_masters.txt
cl() { sed -n 's/.*closing job \([0-9]*\).*/\1/p'; }
asm() { $SB -J a$1 -c8 --mem=64G -t 3:00:00 ${DEP:+-d afterany:$DEP} -o $LG/assemble_$1.$BT.log --wrap "module load mathematica/15.0; cd $D; export Y11_CH=$2; WolframKernel -noprompt -script $D/sum_transversity_at_point.wls $S1 $T1 $Y1 fams_all.txt $MAP ctst/$PT.$1 1 $BT" 2>/dev/null; }
axx=$(asm xx qq); axb=$(asm xb qqbar)
aLI=$(bash run_sum_polarized.sh LI $S1 $T1 $Y1 $BT $DEP | cl); aLO=$(bash run_sum_polarized.sh LO $S1 $T1 $Y1 $BT $DEP | cl)
[ -n "$axx" ] && [ -n "$axb" ] && [ -n "$aLI" ] && [ -n "$aLO" ] || { echo "assemblies xx, xb, LI, LO not all submitted"; exit 1; }
aLL=$(bash run_sum_polarized.sh LL $S1 $T1 $Y1 $BT ${DEP:+$DEP:}$aLI:$aLO | cl); aHH=$(bash run_sum_polarized.sh HH $S1 $T1 $Y1 $BT $DEP | cl); jz=
[ -s Kfam/F12_ztop_$PT.$BT.m ] || { jz=$(sbatch --parsable -A YOUR_ACCOUNT -J ztop -c4 --mem=32G -t 2:00:00 ${DEP:+-d afterany:$DEP} -o $LG/ztop_job.$BT.log job_extra_function_more_digits.sh $S1 $T1 $Y1 $BT 2>/dev/null); [ -n "$jz" ] || { echo "Z job not submitted"; exit 1; }; }
aTO=$(bash run_sum_todd_more_digits.sh $S1 $T1 $Y1 $BT ${jz:-$DEP} | cl)
[ -n "$aLL" ] && [ -n "$aHH" ] && [ -n "$aTO" ] || { echo "assemblies LL, HH, T-odd not all submitted"; exit 1; }
echo "$(date '+%F %T') polarized blocks at ($S1, $T1, $Y1) with the masters of the tag $BT (assemblies only${DEP:+, after $DEP}): xx $axx xb $axb LI $aLI LO $aLO LL $aLL HH $aHH TO $aTO (Z ${jz:-exists}) -> hat518{xx,xb,LLI,LLO,LL,HH,TOd}_$PT.$BT.m" | tee -a logs_x01/x519_jobs.txt
