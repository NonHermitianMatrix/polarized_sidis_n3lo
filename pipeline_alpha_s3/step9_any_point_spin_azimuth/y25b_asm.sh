#!/bin/bash
# y25b_asm.sh = y25_asm.sh with 4 cores and a 3 h limit (8 cores / 6 h stays pending with my priority), submitted through wkenv.sh.
# y25_asm.sh <LI|LO|LL> <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-23, notes 245(i), classes 4 and 5):
# submits the assembly of a linear-gluon set at a point (y25_assemble.wls for LI, LO; y28_assemble.wls for LL = Hgg {2,2}, {3,3}).
# Needs the rows (y24_rows.sh: kf/<F>_l1, _l2 for LI/LO; kf/<F>_l3 for LL), the masters and hat518_<pt>[.btag].m of the UU run at the
# point, the counterterm (y23_ct.sh: ctst/<pt>.<set>/ct9.m; y27_ct.sh: ctst/<pt>.L22, .L33) and, for LL, hat518LLI_<pt>, hat518LLO_<pt>.
# Run on the login node: it only submits.  Output hat518L<set>_<pt>[.btag].m, log logs_x01/pt3/<pt>/assemble_L<set>[.btag].log.
D=/path/to/workdir/detector_test/nnlo; cd $D; source wkenv.sh; SET=$1; S1=$2; T1=$3; Y1=$4; BT=${5:-none}; DEP=${6:-}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
if [ $SET = LL ]; then SCR=y28_assemble.wls; CT=ctst/$PT; else SCR=y25_assemble.wls; CT=ctst/$PT.$SET; fi
j=$(sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J aL${SET} -c4 --mem=64G -t 3:00:00 ${DEP:+-d afterany:$DEP} -o $LG/assemble_L$SET$SX.log \
  --wrap "module load mathematica/15.0; cd $D; export Y25_SET=$SET; WolframKernel -noprompt -script $SCR $S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt $CT 1 $BT" 2> /dev/null)
echo "$(date '+%F %T') assembly L$SET at ($S1, $T1, $Y1) boundary $BT: $j${DEP:+ after $DEP} -> hat518L${SET}_$PT$SX.m" | tee -a logs_x01/y20/jobs.txt
