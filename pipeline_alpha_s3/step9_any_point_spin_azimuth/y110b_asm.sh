#!/bin/bash
# y110b_asm.sh (2026-12-26) = y110_asm.sh with y110b_assemble.wls (Z of the F12 top integral with the boundary tag when
# Kfam/F12_ztop_<pt>.<btag>.m exists; correction of its pole coefficients fitted and printed, Y110_FIT=1), the jobs named in the
# 5th argument must end well (afterok), and no start if the output exists.
# y110_asm.sh <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-24, login node) = y90_asm.sh for the complete T-odd blocks
# of the T-odd blocks (y110_assemble.wls): 29 array tasks of one core and a closing job.
# Log of the closing job: logs_x01/pt3/<pt>/assemble_TOd[.btag].y110.log; parts and their logs in asm_parts/TOd_<pt>_<time>/.
D=/path/to/workdir/detector_test/nnlo; cd $D; source wkenv.sh; S1=$1; T1=$2; Y1=$3; BT=${4:-none}; DEP=${5:-}; NT=29
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
W=y110b_assemble.wls; CT=none; [ -e ctst/$PT.TO/ct9.m ] && CT=ctst/$PT.TO; NAME=TOd
[ -e hat518${NAME}_$PT$SX.m ] && { echo "hat518${NAME}_$PT$SX.m exists"; exit 1; }
PD=asm_parts/${NAME}_$PT${SX}_$(date +%H%M%S); mkdir -p $PD; P='-A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS'
A="$S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt $CT 1 $BT"
p=$(sbatch --parsable $P -J p$NAME -c1 --mem=24G -t 2:00:00 --array=1-$NT ${DEP:+-d afterok:$DEP} --export=ALL,Y110_FIT=1 -o /dev/null y90_job.sh part $NT $PD - $W $A 2>/dev/null); [ -n "$p" ] || { echo "$NAME: submission failed"; exit 1; }
f=$(sbatch --parsable $P -J a$NAME -c1 --mem=32G -t 1:00:00 -d afterok:$p --export=ALL,Y110_FIT=1 -o $LG/assemble_$NAME$SX.y110b.log y90_job.sh final $NT $PD - $W $A 2>/dev/null)
echo "$(date '+%F %T') assembly $NAME at ($S1, $T1, $Y1) boundary $BT by families: parts $p, closing job $f${DEP:+ after $DEP}; parts in $PD" | tee -a logs_x01/y20/jobs.txt
