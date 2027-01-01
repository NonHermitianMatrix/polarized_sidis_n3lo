#!/bin/bash
# run_structure_functions.sh: Submits the sums and the next two programs for all sets.
# run_structure_functions.sh <s> <t> <s23> <tag of the masters or none> <rows "z1:<job> z2:<job> .." or none> (2026-12-28): login node, after source wait_for_mathematica_licence.sh; submits only.  Per z set one job: assembly (sum_azimuthal_at_point.wls) after
# the row jobs of the set and its counterterm job (logs_x01/z/jobs.txt), then scale dependence and scheme term (scale_dependence_azimuthal.wls); after all of them structure functions (structure_functions.wls -> hatsf_<pt>.m).
# SETS="<set>:<row tags, comma list> .." restricts the sets.
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; TG=$4; RW=$5; G=logs_x01/z; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); mkdir -p $G/fin
ZT=$TG; [ $TG = none ] && ZT=; SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0; cd $D"
live() { squeue -j $1 -h -o %T 2> /dev/null | grep -q .; }
AL=
# rows: z1 qq, qqbar | z2 gq, qg (without qg EI) | z2b qg EI | z3 gg | z7 classes | z9 classes HH | z5 HM | z6 gg HH | z5l, z6l linear gluons | z4 transversity | z8s vector-axial loops, z8hs the set WH (z8, z8h: wrong orientation sign, not used)
for x in ${SETS:-UUz:z1,z2,z3,z7 EI:z1,z2,z2b,z3,z7 EO:z1,z2,z3,z7 UUg:z7 WU:z8s WI:z8s WO:z8s WH:z8hs HHz:z3,z5,z6,z7,z9 LIz:z2,z3,z5l,z6l LOz:z2,z3,z5l,z6l L2z:z3,z6l L3z:z6l XXz:z4}; do
  s=${x%%:*}; r=${x##*:}; dep=; ct=none; mu="export ZTAG=$ZT; WolframKernel -noprompt -script scale_dependence_azimuthal.wls $S1 $T1 $Y1 $s; [ -s hatzmu_${s}_$PT.m ]"
  if [ "$RW" != none ]; then for q in ${r//,/ }; do i=$(echo " $RW " | sed -n "s/.* $q:\([0-9]*\) .*/\1/p"); [ -n "$i" ] && live $i && dep="$dep${dep:+,}afterok:$i"; done; fi
  case $s in W?) mu=true;; *) ct=ctst/$PT.$s; c=$(grep "counterterm $s at ($S1, $T1, $Y1)" $G/jobs.txt | tail -1 | sed 's/.*combination \([0-9]*\).*/\1/'); [ -n "$c" ] && live $c && dep="$dep${dep:+,}afterok:$c";; esac
  j=$($SB -J za_$s -c${ACPU:-8} --mem=40G -t 1:00:00 ${dep:+-d $dep} -o $G/fin/asm_${s}_$PT.log --wrap "$ML; export ZSET=$s ZROWS=$r; WolframKernel -noprompt -script sum_azimuthal_at_point.wls $S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt $ct 1 $TG; [ -s hatz_${s}_$PT${ZT:+.$ZT}.m ] || exit 1; $mu" 2> /dev/null)
  echo "$(date '+%F %T') assembly and scales $s ($r): $j after ${dep:-nothing}" | tee -a $G/jobs.txt; AL=$AL:$j
done
f=$($SB -J z_sfall -c1 --mem=16G -t 1:00:00 -d afterany$AL -o $G/fin/sfall_%j.log --wrap "$ML; export ZTAG=$ZT; WolframKernel -noprompt -script structure_functions.wls $S1 $T1 $Y1; [ -s hatsf_$PT.m ]" 2> /dev/null)
echo "$(date '+%F %T') structure functions $f -> hatsf_$PT.m" | tee -a $G/jobs.txt
