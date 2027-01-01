#!/bin/bash
# y189_run.sh (2026-12-27): whole chain for the helicity block of q -> q', q -> qbar' at (61/20, -13/25, 3/10); login node, submits only.
# Raw diagrams: the type pp subset (links as raw_qp_UU, raw_qpb_UU) of raw_qq_HH, raw_qqbar_HH; masters and the lines in_g_u_gq, out_u_g_qg stored.
set -e; D=/path/to/workdir/detector_test/nnlo; cd $D; source wkenv.sh
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; L=logs_x01/y189; mkdir -p $L; M="module load mathematica/15.0; cd $D"
for c in "qp qq" "qpb qqbar"; do set -- $c; mkdir -p raw_$1_HH; for f in $(ls raw_$1_UU); do [ -e raw_$1_HH/$f ] || ln -s $D/raw_$2_HH/$f raw_$1_HH/$f; done; echo "raw_$1_HH: $(ls raw_$1_HH | wc -l)"; done
PT=61o20_m13o25_3o10; A=$D/pt_${PT}_HH; O=$D/ctst/$PT.HHqo; mkdir -p $O/ctl
for f in in_g_u_gq out_u_g_qg; do for p in G PP; do [ -s ctst/$PT.HH/ctl/${f}_$p.m ]; [ -e $O/ctl/${f}_$p.m ] || ln -s $D/ctst/$PT.HH/ctl/${f}_$p.m $O/ctl/${f}_$p.m; done; done
m1=$($SB -J qh_map -c1 --mem=16G -t 6:00:00 --array=1-80 -o $L/map_%a.log map84b.sh raw_qp_HH 4000 80)
m2=$($SB -J qh_mapb -c1 --mem=16G -t 6:00:00 --array=1-40 -o $L/mapb_%a.log map84b.sh raw_qpb_HH 1504 40)
f1=$($SB -J qh_fs -c1 --mem=24G -t 3:00:00 --array=1-16 -d afterok:$m1:$m2 -o $L/fs_%a.log --wrap "$M; WolframKernel -noprompt -script y188_famsum.wls qoh HH part \$SLURM_ARRAY_TASK_ID 16")
f2=$($SB -J qh_mg -c1 --mem=24G -t 3:00:00 --array=1-8 -d afterok:$f1 -o $L/mg_%a.log --wrap "$M; WolframKernel -noprompt -script y188_famsum.wls qoh HH merge \$SLURM_ARRAY_TASK_ID 16 8")
k1=$($SB -J qh_k -c4 --mem=100G -t 10:00:00 --array=1-113 -d afterok:$f2 -o $L/k_%a.log y188_k.sh "61/20 -13/25 3/10")
E="module load mathematica/15.0; export CTDIR=$A/ CTOUT=$O/ CTPT='61/20,-13/25,3/10' X220_SGG=1 CTDIG=38"
o1=$($SB -J qh_1l -c8 --mem=48G -t 4:00:00 -o $L/oneloop.log --wrap "$M; WolframKernel -noprompt -script y188_mapq.wls qoH qq_HH qqbar_HH qq_UU qqbar_UU && ln -sfn $D/k1fc_qH k1fc_qoH && ln -sfn $D/k1fc_qoH $A/k1fc_qoH && ln -sfn $D/int1fc_qoH.m $A/int1fc_qoH.m && { $E; WolframKernel -noprompt -script y188_K1pt.wls qoH; }")
c1=$($SB -J qh_c1 -c4 --mem=32G -t 2:00:00 -o $L/ct1.log --wrap "$E; cd $O; WolframKernel -noprompt -script $D/y188_ct1.wls")
c2=$($SB -J qh_cl -c8 --mem=32G -t 3:00:00 --array=0-15 -d afterok:$o1 -o $L/ctl_%a.log --wrap "$E; bash $D/y188_lines.sh")
c3=$($SB -J qh_ct -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/ct.log --wrap "$E; cd $O; WolframKernel -noprompt -script $D/y188_ct.wls")
a1=$($SB -J qh_as -c8 --mem=64G -t 2:00:00 -d afterany:$k1:$c3 -o $L/as.log --wrap "$M; WolframKernel -noprompt -script y188_assemble.wls 61/20 -13/25 3/10 fams_all.txt logs_x01/x269b_tmp/x419_map_all.txt ctst/$PT.HHqo 1 none")
echo "$(date '+%F %T') helicity q->q': maps $m1 $m2 sums $f1 $f2 rows $k1 one loop $o1 ct $c1 $c2 $c3 assembly $a1" | tee -a $L/jobs.txt
