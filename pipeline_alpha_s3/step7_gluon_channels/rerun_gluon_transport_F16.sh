#!/bin/bash
# rerun_gluon_transport_F16.sh (2026-12-19, notes 245(h)): F16 gluon omega files (.gch, .gch_F150, .gch_F151) were written 04:18-04:46 from the pre-J2-fix
# F16 transport (v240 rewritten 05:15 by x414): rerun with the same arguments as x246c / x421.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
for K in "Kfam_g/F16_sl.m gch" "Kfam_g/F16_fromF150_sl.m gch_F150" "Kfam_g/F16_fromF151_sl.m gch_F151"; do set -- $K
  WolframKernel -noprompt -script transport_gluon_channels.wls F16 _slnb '{1/3}' 96 240 40 from=F16_slnb_tr200.m.v240 kfile=$1 tag=$2 > logs_x01/gom/f16_$2.log 2>&1; echo "F16 $2 exit $?"
done
