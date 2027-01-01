#!/bin/bash
# subtraction_terms_extra_points.sh: the same for the four extra points
# subtraction_terms_extra_points.sh = the four extra nodes of subtraction_terms_on_line.sh [only the k-th node] (2026-12-31): counterterms (block of run_unpolarized_chain.sh, 12 digits) and assembly at the 16 nodes of the line of submit_line.sh.
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; source wait_for_mathematica_licence.sh; S1=61/20; BT=hz100; SX=.hz100; CX=; CL=subtraction_line.wls; CC=subtraction_terms.wls; CE=
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; NF=113; K=0
while read T1 Y1 je jk; do K=$((K+1)); [ -z "$1" ] || [ "$1" = $K ] || continue
  cd $D; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); LG=logs_x01/pt3/$PT; mkdir -p $LG
  # counterterm (copy of x522_ctpt.sh with the third coordinate)
  P=$D/pt_$PT; O=$D/ctst/$PT$CX; mkdir -p $P/logs $O/ctl $O/logs
  for f in K1fc4.m K1fc_q.m born_fc.m int1fc_gg.m k1fcg splitting_kernels.m splitting_kernels_with_gluon_nlo.m multiple_polylog_library.m word_integrator.m; do
    [ $f = multiple_polylog_library.m ] && ln -sfn $D/multiple_polylog_library.m $P/$f
    [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
  [ -s $P/lines.txt ] || cp $D/pt_7o2_m2o5/lines.txt $P/lines.txt
  ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1$CE"
  W="module load mathematica/15.0; $ENV; cd $P; WolframKernel -noprompt -script $D"
  if [ -s $O/ctfc.m ] && [ -s $O/ct9.m ]; then j1=have; j4=have; j5=have; j6=have; j7=have; DEPC=; else
  dep=""; dc=""
  if [ ! -s $P/K1fc_gg_in.m ] || [ ! -s $P/K1fc_gg_out.m ]; then j1=$($SB -J ct3k -c8 --mem=32G -t 2:00:00 -o $P/logs/K1gg.log --wrap "$W/one_loop_gg_at_point.wls"); dep="-d afterok:$j1"; fi
  [ -s $P/ct1x.m ] || { j4=$($SB -J ct3o -c1 --mem=16G -t 2:00:00 -o $P/logs/ct1x.log --wrap "$W/subtraction_double_poles_quark.wls"); dc="$dc:$j4"; }
  [ -s $P/ct1g.m ] || { j5=$($SB -J ct3o -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1g.log --wrap "$W/subtraction_double_poles_gluon.wls"); dc="$dc:$j5"; }
  j6=$($SB -J ct3l -c8 --mem=32G -t 3:00:00 --array=1-36 $dep -o $O/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $P/lines.txt | tr '|' ' '); module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CL \$1 \"\$2\" \$3 \$4")
  j7=$($SB -J ct3c -c1 --mem=16G -t 2:00:00 -d afterok:$j6$dc -o $O/logs/ct521.log --wrap "module load mathematica/15.0; $ENV; cd $O; WolframKernel -noprompt -script $D/$CC"); DEPC=:$j7; fi
  cd $D
  jp=$($SB -J cl3p -c2 --mem=40G -t 01:30:00 --array=1-$NF -d afterany:$je:$jk$DEPC -o $LG/part${SX}_%a.log --wrap "module load mathematica/15.0; cd $D; export X518_ONLY=\$(sed -n \${SLURM_ARRAY_TASK_ID}p fams_all.txt); WolframKernel -noprompt -script assemble_on_line.wls $S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt none 1 $BT")
  ja=$($SB -J cl3s -c2 --mem=40G -t 00:50:00 -d afterany:$jp -o $LG/assemble$SX.log --wrap "module load mathematica/15.0; cd $D; export X518_MERGE=1; WolframKernel -noprompt -script assemble_on_line.wls $S1 $T1 $Y1 fams_all.txt logs_x01/family_lists/shared_masters.txt ctst/$PT$CX 1 $BT && WolframKernel -noprompt -script print_hats.wls hat518_$PT$SX.m 40 > fhat_$PT$SX.txt")
  echo "node $K ($S1, $T1, $Y1): counterterm ${j7}, rows per family $jp, sum $ja" | tee -a cl3/jobs2.txt
done <<'PTS'
-297/850 8/17 6822349 6822350
-389/1450 16/29 6822349 6822351
-1127/4850 57/97 6822349 6822362
-651/3050 37/61 6822349 6822363
PTS
