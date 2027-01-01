#!/bin/bash
# y28b_asm.sh <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-23, class 5): as "y25_asm.sh LL" with y28b_assemble.wls
# (rows kf/<F>_l4: gg_L22, and gg_L33 = gg_HS + gg_HA).  Needs hat518LLI_<pt>, hat518LLO_<pt>, ctst/<pt>.L22, ctst/<pt>.L33 (y27_ct.sh).
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; BT=${4:-none}; DEP=${5:-}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
j=$(sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J aLLL -c8 --mem=64G -t 6:00:00 ${DEP:+-d afterany:$DEP} -o $LG/assemble_LLL$SX.log \
  --wrap "module load mathematica/15.0; cd $D; export Y25_SET=LL; WolframKernel -noprompt -script y28b_assemble.wls $S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt ctst/$PT 1 $BT" 2> /dev/null)
echo "$(date '+%F %T') assembly LLL (rows l4) at ($S1, $T1, $Y1) boundary $BT: $j${DEP:+ after $DEP} -> hat518LL_$PT$SX.m" | tee -a logs_x01/y20/jobs.txt
