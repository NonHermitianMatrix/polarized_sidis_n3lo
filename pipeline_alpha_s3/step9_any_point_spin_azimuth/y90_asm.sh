#!/bin/bash
# y90_asm.sh <LI|LO|HH|LL|TO> <s> <t> <s23> [btag | none] [dependency job ids, colon separated] (2026-12-24, login node): the assemblies
# of y25b_asm.sh (LI, LO), y36_asm.sh (HH), y28b_asm.sh (LL) and y54_asm.sh (TO) with the per-family work in 29 array tasks of one core
# (y90_<..>_assemble.wls) and a closing job that reads the parts and writes the same output as before.
# Log of the closing job: logs_x01/pt3/<pt>/assemble_<name>[.btag].y90.log; parts and their logs in asm_parts/<name>_<pt>_<time>/.
D=/path/to/workdir/detector_test/nnlo; cd $D; source wkenv.sh; KIND=$1; S1=$2; T1=$3; Y1=$4; BT=${5:-none}; DEP=${6:-}; NT=29
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG; SX=; [ $BT = none ] || SX=.$BT
case $KIND in
  LI|LO) W=y90_y25_assemble.wls; SET=$KIND; CT=ctst/$PT.$KIND; NAME=L$KIND;;
  HH) W=y90_y36_assemble.wls; SET=-; CT=ctst/$PT.HH; NAME=HH;;
  LL) W=y90_y28b_assemble.wls; SET=LL; CT=ctst/$PT; NAME=LLL;;
  TO) W=y90_y54_assemble.wls; SET=-; CT=none; [ -e ctst/$PT.TO/ct9.m ] && CT=ctst/$PT.TO; NAME=TO;;
  *) echo "usage: y90_asm.sh <LI|LO|HH|LL|TO> <s> <t> <s23> [btag|none] [deps]"; exit 2;;
esac
PD=asm_parts/${NAME}_$PT${SX}_$(date +%H%M%S); mkdir -p $PD; P='-A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS'
A="$S1 $T1 $Y1 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt $CT 1 $BT"
p=$(sbatch --parsable $P -J p$NAME -c1 --mem=24G -t 2:00:00 --array=1-$NT ${DEP:+-d afterany:$DEP} -o /dev/null y90_job.sh part $NT $PD $SET $W $A 2>/dev/null); [ -n "$p" ] || { echo "$NAME: submission failed"; exit 1; }
f=$(sbatch --parsable $P -J a$NAME -c1 --mem=32G -t 1:00:00 -d afterok:$p -o $LG/assemble_$NAME$SX.y90.log y90_job.sh final $NT $PD $SET $W $A 2>/dev/null)
echo "$(date '+%F %T') assembly $NAME at ($S1, $T1, $Y1) boundary $BT by families: parts $p, closing job $f${DEP:+ after $DEP}; parts in $PD" | tee -a logs_x01/y20/jobs.txt
