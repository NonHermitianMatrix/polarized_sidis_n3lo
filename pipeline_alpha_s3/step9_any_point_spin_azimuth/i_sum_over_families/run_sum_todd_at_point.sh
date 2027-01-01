#!/bin/bash
# run_sum_todd_at_point.sh: Submits the next sum.
# run_sum_todd_at_point.sh <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-24, login node) = run_sum_polarized.sh for the complete T-odd blocks
# of the T-odd blocks (sum_todd_at_point.wls): 29 array tasks of one core and a closing job.
# Log of the closing job: logs_x01/pt3/<pt>/assemble_TOd[.btag].y110.log; parts and their logs in asm_parts/TOd_<pt>_<time>/.
D=/path/to/workdir/detector_test/nnlo; cd $D; source wait_for_mathematica_licence.sh; S1=$1; T1=$2; Y1=$3; BT=${4:-none}; DEP=${5:-}; NT=29
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
W=sum_todd_at_point.wls; CT=none; { [ -e ctst/$PT.TO/ct9.m ] || [ -n "$DEP" ]; } && CT=ctst/$PT.TO;  # 2026-12-29: with dependencies the file is written later
NAME=TOd
PD=asm_parts/${NAME}_$PT${SX}_$(date +%H%M%S); mkdir -p $PD; P='-A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS'
A="$S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt $CT 1 $BT"
p=$(sbatch --parsable $P -J p$NAME -c1 --mem=24G -t 2:00:00 --array=1-$NT ${DEP:+-d afterany:$DEP} -o /dev/null job_sum_in_parts.sh part $NT $PD - $W $A 2>/dev/null); [ -n "$p" ] || { echo "$NAME: submission failed"; exit 1; }
f=$(sbatch --parsable $P -J a$NAME -c1 --mem=32G -t 1:00:00 -d afterok:$p -o $LG/assemble_$NAME$SX.y110.log job_sum_in_parts.sh final $NT $PD - $W $A 2>/dev/null)
echo "$(date '+%F %T') assembly $NAME at ($S1, $T1, $Y1) boundary $BT by families: parts $p, closing job $f${DEP:+ after $DEP}; parts in $PD" | tee -a logs_x01/y20/jobs.txt
