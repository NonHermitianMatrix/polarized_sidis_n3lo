#!/bin/bash
# submit the closed-form simplification (n10) for every real piece of a channel that has no simplified file yet
# usage: run_step4_all_pieces.sh <channel> [sector]
cd /path/to/workdir/detector_test/nlo2
k=0
for f in real_e/$1_${2:-*}_F*.m; do
  b=$(basename $f .m); [ -f real_s/$b.m ] && continue
  rest=${b#$1_}; sec=${rest%%_F*}; ht=${rest#*_F}; h=${ht%%_*}; tg=${ht#*_}
  if [[ $tg == *_* ]]; then j=${tg%_*}; i=${tg#*_}; else j=$tg; i=$tg; fi
  k=$((k+1)); if [ $((k%2)) -eq 0 ]; then acc="-A YOUR_ACCOUNT"; else acc="-A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; fi; acc="$acc ${N10OPT:--c 4 --mem=24G -t 1:00:00}"
  sbatch $acc -J n10$1 run_step4_closed_form_v1.sh $1 $sec $h $j $i 2>&1 | grep -c "Submitted batch" > /dev/null && echo "$1 $sec F$h $j $i"
done
