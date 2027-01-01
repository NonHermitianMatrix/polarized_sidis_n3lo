#!/bin/bash
# y36_asm.sh <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 3): submits the assembly of the
# helicity blocks HH of all five channels at a point (y36_assemble.wls).  Needs the rows (y24_rows.sh: kf/<F>_h1, _h2, _l4), the masters and
# hat518_<pt>[.btag].m of the UU run at the point, sigH.m and the counterterm ctst/<pt>.HH/ct9.m (y35_ct.sh).  Run on the login node after
# "source wkenv.sh": it only submits.  Output hat518HH_<pt>[.btag].m, log logs_x01/pt3/<pt>/assemble_HH[.btag].log.
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; BT=${4:-none}; DEP=${5:-}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
j=$(sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J aHH -c8 --mem=64G -t 6:00:00 ${DEP:+-d afterany:$DEP} -o $LG/assemble_HH$SX.log \
  --wrap "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script y36_assemble.wls $S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt ctst/$PT.HH 1 $BT" 2> /dev/null)
echo "$(date '+%F %T') assembly HH at ($S1, $T1, $Y1) boundary $BT: $j${DEP:+ after $DEP} -> hat518HH_$PT$SX.m" | tee -a logs_x01/y20/jobs.txt
