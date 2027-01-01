#!/bin/bash
# y185_run.sh (2026-12-27): whole chain for q -> q', q -> qbar' at O(alphaS^3) at the points of $PTS; login node, submits only.  Rows are
# made by y184_k.sh, masters are those of the UU runs, counterterm = 4 new lines per projection plus the stored lines in_g_u_gq, out_u_g_qg.
set -e; D=/path/to/workdir/detector_test/nnlo; cd $D; source wkenv.sh
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; L=logs_x01/y185; mkdir -p $L; M="module load mathematica/15.0; cd $D"
PTS=("3 -1/2 1/3" "61/20 -13/25 3/10" "61/20 -13/25 317/200" "61/20 -13/25 158599/100000")
j0=$($SB -J qo_tag -c1 --mem=24G -t 1:00:00 -o $L/tag.log --wrap "$M; WolframKernel -noprompt -script y180_tag2.wls")
m1=$($SB -J qo_map -c1 --mem=10G -t 3:00:00 --array=1-80 -d afterok:$j0 -o $L/map_%a.log map84b.sh raw_qp_UU 4000 80)
m2=$($SB -J qo_mapb -c1 --mem=10G -t 3:00:00 --array=1-40 -d afterok:$j0 -o $L/mapb_%a.log map84b.sh raw_qpb_UU 1504 40)
f1=$($SB -J qo_fs -c1 --mem=16G -t 2:00:00 --array=1-16 -d afterok:$m1:$m2 -o $L/fs_%a.log --wrap "$M; WolframKernel -noprompt -script y180_famsum.wls qo UU part \$SLURM_ARRAY_TASK_ID 16")
f2=$($SB -J qo_mg -c1 --mem=16G -t 2:00:00 --array=1-8 -d afterok:$f1 -o $L/mg_%a.log --wrap "$M; WolframKernel -noprompt -script y180_famsum.wls qo UU merge \$SLURM_ARRAY_TASK_ID 16 8")
k1=$($SB -J qo_k -c4 --mem=64G -t 8:00:00 --array=1-113 -d afterok:$f2 -o $L/k_%a.log y184_k.sh "${PTS[@]}")
o1=$($SB -J qo_1l -c8 --mem=32G -t 2:00:00 -o $L/oneloop.log --wrap "$M; WolframKernel -noprompt -script y181_map1.wls && WolframKernel -noprompt -script y181_K1.wls")
echo "$(date '+%F %T') q->q' chain: tag $j0 maps $m1 $m2 sums $f1 $f2 rows $k1 one loop $o1" | tee -a $L/jobs.txt
for P in "${PTS[@]}"; do set -- $P; PT=$(echo "$1_$2_$3" | sed 's|/|o|g; s|-|m|g'); A=$D/pt_$PT; O=$D/ctst/$PT
  for f in K1fc_qo.m x213g_kernels.m x213_kernels.m x221_int.m; do [ -e $A/$f ] || ln -s $D/$f $A/$f || true; done
  E="module load mathematica/15.0; export CTDIR=$A/ CTOUT=$O/ CTPT='$1,$2,$3'; cd $O"
  c1=$($SB -J qo_c1 -c4 --mem=32G -t 2:00:00 -o $L/ct1_$PT.log --wrap "$E; WolframKernel -noprompt -script $D/y182_ct1.wls")
  c2=$($SB -J qo_cl -c8 --mem=32G -t 3:00:00 --array=0-11 -d afterok:$o1 -o $L/ctl_${PT}_%a.log --export=ALL,CTDIR=$A/,CTOUT=$O/ --wrap "export CTPT='$1,$2,$3'; bash $D/y182_lines.sh")
  c3=$($SB -J qo_ct -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/ct_$PT.log --wrap "$E; WolframKernel -noprompt -script $D/y182_ct.wls")
  a1=$($SB -J qo_as -c8 --mem=64G -t 2:00:00 -d afterany:$k1:$c3 -o $L/as_$PT.log --wrap "$M; WolframKernel -noprompt -script y183_assemble.wls $1 $2 $3 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt ctst/$PT 1 none")
  echo "  $PT: ct $c1 $c2 $c3 assembly $a1" | tee -a $L/jobs.txt; done
