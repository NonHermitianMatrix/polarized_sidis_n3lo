#!/bin/bash
# rerun_gluon_transport_F93.sh (2026-12-19, notes 245(h)): F93 gluon omega after the r 10, s 6 reseeds (x424b: Kfam_g/F93_g1s3_sl.m, F93_g2s3_sl.m):
# x246_gK on both tags (pseudo-master gone; the other non-production masters must be cut-free), then x200gch as in gluon_transport_F93.txt.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
[ -s Kfam_g/F93_g1s3_sl.m ] && [ -s Kfam_g/F93_g2s3_sl.m ] || { echo "F93: reseed files missing"; exit 2; }
cp Kfam_g/F93_sl.m Kfam_g/F93_sl.m.pre_s3
WolframKernel -noprompt -script gluon_amplitude_coefficients.wls F93 _g1s3,_g2s3 | tee logs_x01/family_lists/x246_gK_F93_s3.out
tr -d '"' < logs_x01/family_lists/x246_gK_F93_s3.out | grep -q 'keys with coefficients on other masters 0;' || { echo "F93: masters outside the production list"; exit 4; }
WolframKernel -noprompt -script transport_gluon_channels.wls F93 _sl '{1/3}' 96 240 40 from=F93_sl_tr200.m kfile=Kfam_g/F93_sl.m tag=gch g264 > logs_x01/gom/f93_gch_s3.log 2>&1; echo "F93 gch exit $?"
grep -a "omega\|FAIL" logs_x01/gom/f93_gch_s3.log | tail -2 | cut -c1-300
