#!/bin/bash
# rerun_family_F41_gluon_larger_seeds.sh (2026-12-19, notes 245(i)): F41 gg at the point with the production IBP export, except the seed lines of sectors 487 and
# 471 raised from (r 8, s 5) to (r 8, s 7): the four seed-boundary pseudo-masters of x445 (numerator power 6 in these sectors) need s >= 6.
# Kira export kf/F41_p6 (production took 184 s), Ratracer at s23 = 1/3 (x423_gpt base _p6, tag _g2q), x246c with tags _g1,_g2q (must give
# no coefficients on other masters), then the four placement files gch_F41 (F1, F13, F28, F44) set aside.
cd /path/to/workdir/detector_test/nnlo; D=kf/F41_p6
rm -rf $D; mkdir -p $D; cp -r kf/F41/config kf/F41/job.yaml kf/F41/targets $D/; [ -f kf/F41/preferred ] && cp kf/F41/preferred $D/
sed -i 's/\(sectors: \[487\], r: 8, s: \)5/\17/; s/\(sectors: \[471\], r: 8, s: \)5/\17/' $D/job.yaml; grep "sectors: \[487\]\|sectors: \[471\]" $D/job.yaml
bash run_kira_export_ibp_system.sh $D; head -1 $D/done.txt; grep -q "^exit 0" $D/done.txt || { echo "F41_p6: Kira failed"; exit 1; }
cp -n Kfam_g/F41_sl.m Kfam_g/F41_sl.m.pre_g2q
bash run_gluon_reduction_at_point.sh F41 g2 _p6 _g2q || { echo "F41: x423 failed"; cp Kfam_g/F41_sl.m.pre_g2q Kfam_g/F41_sl.m; exit 1; }
L=logs_x01/family_lists/gluon_transport_F41.txt; [ -e $L ] || echo "F41|_slnb|F41_slnb_tr200.m.v240|240|" > $L
SLURM_ARRAY_TASK_ID=1 bash run_gluon_transport.sh $L _g1,_g2q > logs_x01/gom/gom_F41_g2q.log 2>&1; rc=$?
tr -d '"' < logs_x01/family_lists/x246_gK_F41.out | cut -c1-400
[ $rc = 0 ] || { echo "F41: x246c exit $rc"; tail -3 logs_x01/gom/gom_F41_g2q.log; cp Kfam_g/F41_sl.m.pre_g2q Kfam_g/F41_sl.m; exit 2; }
grep -a "structures" logs_x01/gom/gom_F41_g2q.log | tail -1 | cut -c1-300
for B in F1 F13 F28 F44; do f=Kfam/${B}_slnb_tr200.m.gch_F41; [ -e $f ] && mv $f Kfam/${B}_slnb_tr200.m.oldgchF41; done
ls Kfam | grep -c "gch_F41"
