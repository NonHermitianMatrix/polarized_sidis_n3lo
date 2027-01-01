#!/bin/bash
# y54_asm.sh (2026-12-24) = y36_asm.sh for the T-odd blocks (y54_assemble.wls; rows kf/<F>_t1, _t2; masters incl. Kfam/<F>_ev517_<pt>.todd.m;
# counterterm ctst/<pt>.TO/ct9.m if present, else the argument none is passed).
# y36_asm.sh <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 3): submits the assembly of the
# helicity blocks HH of all five channels at a point (y54_assemble.wls).  Needs the rows (y24_rows.sh: kf/<F>_h1, _h2, _l4), the masters and
# hat518_<pt>[.btag].m of the UU run at the point, sigH.m and the counterterm ctst/<pt>.HH/ct9.m (y35_ct.sh).  Run on the login node after
# "source wkenv.sh": it only submits.  Output hat518TO_<pt>[.btag].m, log logs_x01/pt3/<pt>/assemble_TO[.btag].log.
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; BT=${4:-none}; DEP=${5:-}
CTA=none
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
[ -e ctst/$PT.TO/ct9.m ] && CTA=ctst/$PT.TO
j=$(sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -J aTO -c8 --mem=64G -t 6:00:00 ${DEP:+-d afterany:$DEP} -o $LG/assemble_TO$SX.log \
  --wrap "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script y54_assemble.wls $S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt $CTA 1 $BT" 2> /dev/null)
echo "$(date '+%F %T') assembly T-odd at ($S1, $T1, $Y1) boundary $BT: $j${DEP:+ after $DEP} -> hat518TO_$PT$SX.m" | tee -a logs_x01/y20/jobs.txt
