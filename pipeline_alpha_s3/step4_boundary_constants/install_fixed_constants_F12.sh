#!/bin/bash
# install_fixed_constants_F12.sh (2026-12-19, notes 244(ba)): F12 after the J2 fix: install _sl_c166r as _sl_c166q (old kept .pre_j2fix), carry to _slnb,
# G1 anatomy (x370h, default constants file), then 240-digit transport tag=v240.
R=/u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0; cd $R || exit 1
F=F12
for f in Kfam/${F}_sl_c166q.m Kfam/${F}_slnb_c166q.m Kfam/${F}_slnb_tr200.m.v240; do [ -e $f ] && cp -p $f $f.pre_j2fix; done
cp -p Kfam/${F}_sl_c166r.m Kfam/${F}_sl_c166q.m || exit 1
WolframKernel -noprompt -script carry_constants_to_numerator_basis.wls $F || exit 2
X370_KFILE=Kfam_g/F12_G1sK_sl.m X370_ODIR=logs_x01/x418_G1 WolframKernel -noprompt -script boundary_constants_per_master_anatomy.wls F12 5 gen pick=_slnb > logs_x01/x418_G1.out 2>&1
echo x418 anatomy done
WolframKernel -noprompt -script transport_quark_channels_v1.wls $F _slnb '{1/3}' 96 240 40 tag=v240 || exit 3
echo x418 done
